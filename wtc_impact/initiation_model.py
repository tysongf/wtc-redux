"""Full 110-storey WTC 1 & WTC 2 pre-initiation structural model and Part B Gate 1 (`20 C` survival) runner.

Constructs `build_initiation_tower()` directly from `wtc12/data.py` schedules and `wtc7.xfe`, incorporating
three clean pre-initiation physical refinements while leaving `wtc12/` and `wtc7/xfe/kernel.c` untouched:
  1. `compact_boxes=True` (consistent with `NCSTAR 1-6C §6.3` pre-initiation global stability models);
  2. True `52-in.` spandrel depth (`b = t_spandrel`, `h = 52.0 in.`) paired with Timoshenko+panel shear-equivalent
     modulus `SP_*` (`k_shear = 0.2703`) so both elastic Vierendeel stiffness and full `52-in.` plastic strength `Mp`
     are 100 % physical without premature spandrel hinging;
  3. Concrete slab diaphragm & strap-anchor lateral bracing (`2.0 in^2`, `TR50` steel, breakable at `104–126 kip`
     exterior seats inside `breakable_band`) across all perimeter columns on intact floors (`Fl 9..110`), automatically
     severed inside `destroyed_floors` by `apply_diagonal_impact_map()`.
"""
from __future__ import annotations

import copy
import json
import math
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc_impact.thermal_creep import build_thermal_histories, creep_strain_increment

from wtc7.xfe import (
    EP_GRID,
    JointSet,
    Material,
    Model,
    RHO_STEEL,
    T_GRID,
    box_beam_section,
    rect_beam_section,
    w_beam_section,
)
from wtc12.data import (
    AREA_CORE_FT2,
    AREA_OUTER_FT2,
    ECRL_HALF,
    STEEL_GRADES,
    TOWER_CONNECTIONS,
    build_column_plan,
    build_tower_elevations,
    core_column_spec,
    nist_bolt_temp_factor,
    nist_temp_factors,
    perimeter_column_spec,
)
from wtc12.tower_model import (
    G_IN_S2,
    TowerAssembly,
    _nearest_col,
    load_tower_checkpoint,
    make_wtc12_steel,
    save_tower_checkpoint,
)

OUT_DIR = ROOT / "results" / "impact_init"

PHI_SPANDREL = 12.0 * 2.6 * (52.0**2 / 12.0) / ((5.0 / 6.0) * (26.0**2))
K_SHEAR_SPANDREL = ((40.0 / 26.0) ** 3) / (1.0 + PHI_SPANDREL)  # ~0.27027


def _make_spandrel_material(grade_key: str, fy_scale: float = 1.0) -> Material:
    """True 52-in. spandrel steel with `E_eff = K_SHEAR_SPANDREL * E(T)` and exact `Fy(T)` & steel density."""
    g = STEEL_GRADES[grade_key]
    fy0 = g["fy_rt"] * fy_scale
    fu0 = g["fu_rt"] * fy_scale
    e_rat, fy_rat = nist_temp_factors(T_GRID)
    Ev = (29700.0 * K_SHEAR_SPANDREL) * e_rat
    dT = np.maximum(T_GRID - 20.0, 0.0)
    eth = (1.20e-5 + 0.40e-8 * dT) * dT
    base_ep = fy0 + (fu0 - fy0) * (1.0 - np.exp(-EP_GRID / 0.035))
    sy = fy_rat[:, None] * base_ep[None, :]
    return Material(f"SP_{grade_key}", Ev, eth, sy, 0.30, RHO_STEEL, 0)


def build_initiation_tower(
    tower: int = 1,
    n_sub: int = 2,
    fl_range: tuple[int, int] = (1, 111),
    breakable_band: tuple[int, int] | None = None,
    ll_fraction: float = 0.25,
    dt_min: float | None = 2.6e-4,
    midspan_trusses: bool = False,
    fy_mode: str = "measured",
) -> TowerAssembly:
    """Assemble the 110-storey, 283-column pre-initiation WTC 1 or WTC 2 structural model."""
    fl_min, fl_max = fl_range
    elevs = build_tower_elevations(tower)
    cols = build_column_plan(tower)
    col_ids = list(cols.keys())

    m = Model(contact_alpha=0.08, contact_zeta=0.18)
    for gk in STEEL_GRADES:
        fy_sc = (STEEL_GRADES[gk]["fy_nom"] / STEEL_GRADES[gk]["fy_rt"]) if fy_mode == "nominal" else 1.0
        m.add_material(make_wtc12_steel(gk, fy_scale=fy_sc))
        if gk.startswith("P"):
            m.add_material(_make_spandrel_material(gk, fy_scale=fy_sc))

    sec_cache: dict[tuple, str] = {}

    def get_box_sec(B: float, D: float, tf: float, tw_out: float, tw_in: float, grade: str) -> str:
        key = ("box", round(B, 4), round(D, 4), round(tf, 4), round(tw_out, 4), round(tw_in, 4), grade)
        if key not in sec_cache:
            sname = f"box_{B:g}x{D:g}_{tf:g}_{tw_out:g}_{tw_in:g}_{grade}_c"
            fy_ref = STEEL_GRADES[grade]["fy_nom" if fy_mode == "nominal" else "fy_rt"]
            m.add_beam_section(box_beam_section(
                sname, B, D, tf, tw_out, tw_in, E_ref=29700.0,
                fy_ref=fy_ref, compact=True,
            ))
            sec_cache[key] = sname
        return sec_cache[key]

    def get_w_sec(shape_name: str) -> str:
        key = ("w", shape_name)
        if key not in sec_cache:
            m.add_beam_section(w_beam_section(shape_name, shape_name))
            sec_cache[key] = shape_name
        return sec_cache[key]

    def get_rect_sec(tag: str, b: float, h: float) -> str:
        key = ("rect", tag, round(b, 4), round(h, 4))
        if key not in sec_cache:
            sname = f"{tag}_{b:g}x{h:g}"
            m.add_beam_section(rect_beam_section(sname, b, h))
            sec_cache[key] = sname
        return sec_cache[key]

    # 1. Column & subdivision nodes:
    xyz_list: list[list[float]] = []
    col_nodes: dict[tuple[str, int], int] = {}
    sub_nodes: dict[tuple[str, int, int], int] = {}
    node_levels_s, node_ids_s, node_levels_m, node_ids_m = [], [], [], []

    for fl in range(fl_min, fl_max + 1):
        z_fl = elevs[fl]["z_in"]
        for cid in col_ids:
            ci = cols[cid]
            nid = len(xyz_list)
            xyz_list.append([ci["x"], ci["y"], z_fl])
            col_nodes[(cid, fl)] = nid
            if fl > fl_min:
                node_ids_s.append(nid); node_levels_s.append(fl)
            if fl < fl_max:
                node_ids_m.append(nid); node_levels_m.append(fl)

    for fl_low in range(fl_min, fl_max):
        if n_sub > 1:
            z0, z1 = elevs[fl_low]["z_in"], elevs[fl_low + 1]["z_in"]
            for sub_k in range(1, n_sub):
                zk = z0 + (z1 - z0) * (sub_k / n_sub)
                for cid in col_ids:
                    ci = cols[cid]
                    nid = len(xyz_list)
                    xyz_list.append([ci["x"], ci["y"], zk])
                    sub_nodes[(cid, fl_low, sub_k)] = nid

    # Staggered column splices in breakable_band:
    sp_na, sp_nb, sp_kind, sp_e1, sp_e2 = [], [], [], [], []
    sp_kt, sp_kc, sp_kv, sp_ncap, sp_vcap, sp_wlat = [], [], [], [], [], []
    splice_top_override: dict[tuple[str, int], int] = {}
    if breakable_band is not None:
        b_lo, b_hi = breakable_band
        for fl in range(max(fl_min + 1, b_lo), min(fl_max, b_hi + 1)):
            if fl in (7, 41, 75, 108):
                continue
            z_fl = elevs[fl]["z_in"]
            for cid in col_ids:
                ci = cols[cid]
                if ci["zone"] == "perimeter":
                    if (fl - 9) % 3 != ci["splice_phase"] or fl < 9:
                        continue
                    ps = perimeter_column_spec(ci["col_index"], fl)
                    tcap, vcap = ps["splice_tcap_kip"], ps["splice_vcap_kip"]
                else:
                    if (fl - 9) % 3 != (ci["station"] % 3) or fl < 9:
                        continue
                    tcap, vcap = 320.0, 220.0
                nid_bot = col_nodes[(cid, fl)]
                nid_top = len(xyz_list)
                xyz_list.append([ci["x"], ci["y"], z_fl])
                splice_top_override[(cid, fl)] = nid_top
                sp_na.append(nid_top); sp_nb.append(nid_bot); sp_kind.append(3)
                sp_e1.append([0.0, 0.0, 1.0]); sp_e2.append([1.0, 0.0, 0.0])
                sp_kt.append(6000.0); sp_kc.append(25000.0); sp_kv.append(6000.0)
                sp_ncap.append(tcap); sp_vcap.append(vcap); sp_wlat.append(6.5)

    # 72 primary composite floor truss lines + 164 horizontal concrete-slab diaphragm / strap-anchor ties
    # for all remaining perimeter columns (even columns & corners) -> all 236 perimeter columns braced on intact floors!
    core_perim_list = [(cid, cols[cid]["x"], cols[cid]["y"]) for cid in col_ids if cols[cid]["zone"] == "core" and cols[cid]["is_core_perimeter"]]
    truss_plan: list[tuple[str, str, bool]] = []
    truss_by_face: dict[int, list[int]] = {1: [], 2: [], 3: [], 4: []}
    truss_perim_set: set[str] = set()
    for ser in (1, 2, 3, 4):
        is_long = ser in (1, 3)
        idxs = [7] + (list(range(11, 50, 2)) if is_long else list(range(19, 42, 2))) + [53]
        for idx in idxs:
            pcid = f"{ser}{idx:02d}"
            ccid = _nearest_col((cols[pcid]["x"], cols[pcid]["y"]), core_perim_list)
            truss_by_face[ser].append(len(truss_plan))
            truss_plan.append((pcid, ccid, is_long))
            truss_perim_set.add(pcid)

    diaph_plan: list[tuple[str, str, bool]] = []
    for ser in (1, 2, 3, 4):
        is_long = ser in (1, 3)
        for idx in range(1, 60):
            pcid = f"{ser}{idx:02d}"
            if pcid not in truss_perim_set:
                ccid = _nearest_col((cols[pcid]["x"], cols[pcid]["y"]), core_perim_list)
                diaph_plan.append((pcid, ccid, is_long))

    st_na, st_nb, st_kind, st_e1, st_e2 = [], [], [], [], []
    st_kt, st_kc, st_kv, st_gap, st_wax, st_wlat, st_ncap, st_vcap = [], [], [], [], [], [], [], []
    truss_end_nodes: dict[tuple[int, int], tuple[int, int]] = {}
    truss_mid_nodes: dict[tuple[int, int], int] = {}

    if breakable_band is not None:
        b_lo, b_hi = breakable_band
        for fl in range(max(fl_min + 1, b_lo), min(fl_max + 1, b_hi + 1)):
            if elevs[fl]["dl_outer_psf"] <= 0.0:
                continue
            z_fl = elevs[fl]["z_in"]
            is_wf = elevs[fl]["framing"] == "wf_beam"
            for li, (pcid, ccid, is_long) in enumerate(truss_plan):
                xp, yp = cols[pcid]["x"], cols[pcid]["y"]
                xc, yc = cols[ccid]["x"], cols[ccid]["y"]
                L_tr = math.hypot(xc - xp, yc - yp)
                ux, uy = (xc - xp) / L_tr, (yc - yp) / L_tr
                n_ext = len(xyz_list); xyz_list.append([xp, yp, z_fl])
                n_int = len(xyz_list); xyz_list.append([xc, yc, z_fl])
                truss_end_nodes[(fl, li)] = (n_ext, n_int)
                node_ids_s.extend([n_ext, n_int]); node_levels_s.extend([fl, fl])
                if midspan_trusses and not is_wf:
                    n_mid = len(xyz_list)
                    xyz_list.append([0.5 * (xp + xc), 0.5 * (yp + yc), z_fl])
                    truss_mid_nodes[(fl, li)] = n_mid
                    node_ids_s.append(n_mid); node_levels_s.append(fl)
                    node_ids_m.append(n_mid); node_levels_m.append(fl)
                mer_conn = dict(TOWER_CONNECTIONS["MER_WF_CONN"], kind=1, ncap=600.0, vcap=600.0, walk_ax=4.0, walk_lat=4.0)
                c_ext = mer_conn if is_wf else TOWER_CONNECTIONS["TRUSS_EXT_LONG" if is_long else "TRUSS_EXT_SHORT"]
                c_int = mer_conn if is_wf else TOWER_CONNECTIONS["TRUSS_CORE_SEAT"]
                for nd_beam, nd_col, d_vec, cspec in (
                    (n_ext, col_nodes[(pcid, fl)], [ux, uy, 0.0], c_ext),
                    (n_int, col_nodes[(ccid, fl)], [-ux, -uy, 0.0], c_int),
                ):
                    st_na.append(nd_beam); st_nb.append(nd_col); st_kind.append(cspec["kind"])
                    st_e1.append(d_vec); st_e2.append([-d_vec[1], d_vec[0], 0.0])
                    st_kt.append(cspec["kt"]); st_kc.append(cspec["kc"]); st_kv.append(cspec["kv"])
                    st_gap.append(cspec["gap_c"]); st_wax.append(cspec["walk_ax"]); st_wlat.append(cspec["walk_lat"])
                    st_ncap.append(cspec["ncap"]); st_vcap.append(cspec["vcap"])

    m.add_nodes(np.asarray(xyz_list, float))

    # 2. 283 continuous columns:
    col_elems: dict[tuple[str, int], list[int]] = {}
    col_batches: dict[tuple[str, str, tuple[float, float, float]], list[tuple[str, int, int, int]]] = {}
    for fl_low in range(fl_min, fl_max):
        for cid in col_ids:
            ci = cols[cid]
            if ci["zone"] == "perimeter":
                ps = perimeter_column_spec(ci["col_index"], fl_low)
                sname = get_box_sec(ps["B"], ps["D"], ps["tf"], ps["tw_out"], ps["tw_in"], ps["grade"])
                gname = ps["grade"]
                up_v = {"east": (1.0, 0.0, 0.0), "west": (-1.0, 0.0, 0.0),
                        "north": (0.0, 1.0, 0.0), "south": (0.0, -1.0, 0.0)}[ci["face"]]
            else:
                cs = core_column_spec(cid, fl_low, ci)
                gname = cs["grade"]
                sname = get_box_sec(cs["B"], cs["D"], cs["tf"], cs["tw_out"], cs["tw_in"], gname) if cs["kind"] == "box" else get_w_sec(cs["shape"])
                up_v = (1.0, 0.0, 0.0) if tower == 1 else (0.0, 1.0, 0.0)
            n_bot = splice_top_override.get((cid, fl_low), col_nodes[(cid, fl_low)])
            n_top = col_nodes[(cid, fl_low + 1)]
            chain = [n_bot] + [sub_nodes[(cid, fl_low, k)] for k in range(1, n_sub)] + [n_top]
            for s_i in range(n_sub):
                col_batches.setdefault((sname, gname, up_v), []).append((cid, fl_low, chain[s_i], chain[s_i + 1]))

    for (sname, gname, up_v), items in col_batches.items():
        eids = m.add_beams(np.array([[it[2], it[3]] for it in items], np.int32), sname, gname, part="columns", up=up_v)
        for (cid, fl_low, _, _), eid in zip(items, eids):
            col_elems.setdefault((cid, fl_low), []).append(int(eid))

    # 3. True 52-in. Perimeter Spandrel Belts (`b = t_spandrel, h = 52.0 in.` + `SP_{grade}` modulus):
    perim_ring_ids = [f"{s}{i:02d}" for s in (1, 2, 3, 4) for i in range(1, 60)]
    spandrel_elems: dict[int, np.ndarray] = {}
    for fl in range(fl_min + 1, fl_max + 1):
        ps_rep = perimeter_column_spec(30, min(fl, 110))
        sp_sec = get_rect_sec("spand52", ps_rep["t_spandrel"], 52.0)
        sp_grade = f"SP_{ps_rep['grade'] if fl < 107 else 'P50'}"
        n_ring = len(perim_ring_ids)
        conn_sp = np.array([
            [col_nodes[(perim_ring_ids[i], fl)], col_nodes[(perim_ring_ids[(i + 1) % n_ring], fl)]]
            for i in range(n_ring)
        ], np.int32)
        spandrel_elems[fl] = m.add_beams(conn_sp, sp_sec, sp_grade, part="spandrels")

    # 4. Core Grid Beams + Outer Composite Floor Trusses + Intact-Floor Slab Diaphragm Ties:
    core_grid_pairs: list[tuple[str, str]] = []
    for row_id in (500, 600, 700, 800, 900, 1000):
        n_st = 7 if row_id == 800 else 8
        for k in range(1, n_st):
            core_grid_pairs.append((f"{row_id + k}", f"{row_id + k + 1}"))
    row_order = [500, 600, 700, 800, 900, 1000]
    for r_i in range(len(row_order) - 1):
        rA, rB = row_order[r_i], row_order[r_i + 1]
        nA = 7 if rA == 800 else 8
        for k in range(1, nA + 1):
            cA = f"{rA + k}"
            cB_cands = [(f"{rB + m_k}", cols[f"{rB + m_k}"]["x"], cols[f"{rB + m_k}"]["y"])
                        for m_k in range(1, (8 if rB == 800 else 9))]
            core_grid_pairs.append((cA, _nearest_col((cols[cA]["x"], cols[cA]["y"]), cB_cands)))

    core_beam_sec = get_w_sec("W18X60")
    core_mer_sec = get_w_sec("W27X114")
    truss_long_sec = get_box_sec(8.0, 29.0, 0.25, 0.35, 0.35, "TR50")
    truss_short_sec = get_box_sec(7.0, 26.0, 0.22, 0.30, 0.30, "TR50")
    mer_floor_sec = get_w_sec("W24X94")
    diaph_tie_sec = get_rect_sec("diaph_tie", 2.0, 1.0)  # A = 2.0 in^2 -> Fy_ax = 110.7 kip strap anchor capacity
    slab_edge_sec = get_rect_sec("slab_edge", 1.5, 1.0)
    slab_diag_sec = get_rect_sec("slab_diag", 1.0, 1.0)

    floor_elems: dict[int, np.ndarray] = {}
    extra_nodal_nodes: list[int] = []
    extra_nodal_masses: list[float] = []

    for fl in range(fl_min + 1, fl_max + 1):
        finfo = elevs[fl]
        is_mer_or_wf = finfo["framing"] == "wf_beam"
        c_sec = core_mer_sec if finfo["group"] == "mer" else core_beam_sec
        conn_c = np.array([[col_nodes[(a, fl)], col_nodes[(b, fl)]] for a, b in core_grid_pairs], np.int32)
        e_core = m.add_beams(conn_c, c_sec, "C42", part="core_beams")
        fl_eids = [e_core]

        w_core_kip = AREA_CORE_FT2 * (finfo["dl_core_psf"] + ll_fraction * finfo["ll_core_psf"]) / 1000.0 + finfo["extra_core_kip"]
        m_per_core = (w_core_kip / G_IN_S2) / 47.0
        for cid in col_ids:
            if cols[cid]["zone"] == "core":
                extra_nodal_nodes.append(col_nodes[(cid, fl)])
                extra_nodal_masses.append(m_per_core)

        if finfo["dl_outer_psf"] > 0.0:
            conn_long, conn_short = [], []
            tr_mass_nodes: list[int] = []
            for li, (pcid, ccid, is_long) in enumerate(truss_plan):
                nA, nB = truss_end_nodes.get((fl, li), (col_nodes[(pcid, fl)], col_nodes[(ccid, fl)]))
                tgt_list = conn_long if is_long else conn_short
                if (fl, li) in truss_mid_nodes:
                    nM = truss_mid_nodes[(fl, li)]
                    tgt_list.append([nA, nM])
                    tgt_list.append([nM, nB])
                    tr_mass_nodes.extend([nA, nM, nM, nB])
                else:
                    tr_mass_nodes.extend([nA, nB])
                    tgt_list.append([nA, nB])
            e_l = m.add_beams(np.array(conn_long, np.int32), mer_floor_sec if is_mer_or_wf else truss_long_sec, "TR50", part="floor_trusses")
            e_s = m.add_beams(np.array(conn_short, np.int32), mer_floor_sec if is_mer_or_wf else truss_short_sec, "TR50", part="floor_trusses")
            fl_eids.extend([e_l, e_s])

            if (fl, 0) in truss_end_nodes:
                conn_edge: list[list[int]] = []
                conn_diag: list[list[int]] = []
                for ser in (1, 2, 3, 4):
                    face_lis = truss_by_face[ser]
                    for k in range(len(face_lis) - 1):
                        e0, i0 = truss_end_nodes[(fl, face_lis[k])]
                        e1, i1 = truss_end_nodes[(fl, face_lis[k + 1])]
                        conn_edge.append([e0, e1])
                        if math.hypot(xyz_list[i1][0] - xyz_list[i0][0], xyz_list[i1][1] - xyz_list[i0][1]) >= 40.0:
                            conn_edge.append([i0, i1])
                        conn_diag.append([e0, i1])
                        conn_diag.append([i0, e1])
                    li_last = truss_by_face[ser][-1]
                    li_next = truss_by_face[(ser % 4) + 1][0]
                    conn_edge.append([truss_end_nodes[(fl, li_last)][0], truss_end_nodes[(fl, li_next)][0]])
                e_se = m.add_beams(np.array(conn_edge, np.int32), slab_edge_sec, "TR50", part="floor_slab_bridging")
                e_sd = m.add_beams(np.array(conn_diag, np.int32), slab_diag_sec, "TR50", part="floor_slab_diag")
                fl_eids.extend([e_se, e_sd])

            # Intact-floor concrete-slab & strap-anchor diaphragm ties directly between column nodes (Fl 9..111):
            if fl >= 9:
                conn_diaph = [[col_nodes[(pcid, fl)], col_nodes[(ccid, fl)]] for pcid, ccid, _ in diaph_plan]
                e_d = m.add_beams(np.array(conn_diaph, np.int32), diaph_tie_sec, "TR50", part="floor_diaphragm")
                fl_eids.append(e_d)

            w_out_kip = AREA_OUTER_FT2 * (finfo["dl_outer_psf"] + ll_fraction * finfo["ll_outer_psf"]) / 1000.0
            m_per_end = (w_out_kip / G_IN_S2) / len(tr_mass_nodes)
            extra_nodal_nodes.extend(tr_mass_nodes)
            extra_nodal_masses.extend([m_per_end] * len(tr_mass_nodes))

        if fl >= 9:
            w_clad_kip = (4.0 * 207.17 * (finfo["dh_below_in"] / 12.0) * 15.0) / 1000.0
            m_clad = (w_clad_kip / G_IN_S2) / 236.0
            for cid in perim_ring_ids:
                extra_nodal_nodes.append(col_nodes[(cid, fl)])
                extra_nodal_masses.append(m_clad)

        floor_elems[fl] = np.concatenate(fl_eids)

    # 5. Floors 107..110 Outrigger Hat Truss:
    hat_list = []
    if fl_min <= 107 and fl_max >= 110:
        hat_long_sec = get_box_sec(18.0, 30.0, 1.0, 1.0, 1.0, "TR50")
        hat_short_sec = get_box_sec(18.0, 26.0, 0.875, 0.875, 0.875, "TR50")
        hat_core_diag = get_w_sec("W14X211")
        for ser in (1, 2, 3, 4):
            hsec = hat_long_sec if ser in (1, 3) else hat_short_sec
            for idx in (16, 25, 35, 44):
                pcid = f"{ser}{idx:02d}"
                ccid = _nearest_col((cols[pcid]["x"], cols[pcid]["y"]), core_perim_list)
                pairs_hat = [
                    [col_nodes[(ccid, 110)], col_nodes[(pcid, 108)]],
                    [col_nodes[(ccid, 108)], col_nodes[(pcid, 108)]],
                    [col_nodes[(ccid, 110)], col_nodes[(pcid, 110)]],
                    [col_nodes[(ccid, 107)], col_nodes[(pcid, 108)]],
                ]
                hat_list.append(m.add_beams(np.array(pairs_hat, np.int32), hsec, "TR50", part="hat_truss"))
        core_braces = []
        for fl_h in (107, 108, 109):
            for a, b in core_grid_pairs[::2]:
                core_braces.append([col_nodes[(a, fl_h)], col_nodes[(b, fl_h + 1)]])
        hat_list.append(m.add_beams(np.array(core_braces, np.int32), hat_core_diag, "TR50", part="hat_truss"))
    hat_elems = np.concatenate(hat_list) if hat_list else np.zeros(0, np.int32)

    # 6. Base fixity, masses, finalize, joints, contact, gravity pattern:
    base_nodes = [col_nodes[(cid, fl_min)] for cid in col_ids]
    m.fix(base_nodes, (0, 1, 2, 3, 4, 5))
    if extra_nodal_nodes:
        m.add_mass(np.asarray(extra_nodal_nodes, np.int32), np.asarray(extra_nodal_masses, float))

    m.finalize(dt_safety=0.85, dt_min=dt_min)

    seat_js = None
    if st_na:
        seat_js = JointSet(
            names=[f"seat_{i}" for i in range(len(st_na))],
            na=st_na, nb=st_nb, kind=st_kind, e10=st_e1, e20=st_e2,
            kt=st_kt, kc=st_kc, kv=st_kv, ncap20=st_ncap, vcap20=st_vcap,
            x0=m.x0, gap_c=st_gap, walk_ax=st_wax, walk_lat=st_wlat,
            factor_fn=nist_bolt_temp_factor,
        )
        m.add_joint_set(seat_js, adjust_dt=True)

    splice_js = None
    if sp_na:
        splice_js = JointSet(
            names=[f"splice_{i}" for i in range(len(sp_na))],
            na=sp_na, nb=sp_nb, kind=sp_kind, e10=sp_e1, e20=sp_e2,
            kt=sp_kt, kc=sp_kc, kv=sp_kv, ncap20=sp_ncap, vcap20=sp_vcap,
            x0=m.x0, walk_lat=sp_wlat, kr=80000.0, mpcap20=4500.0,
            factor_fn=nist_bolt_temp_factor,
        )
        m.add_joint_set(splice_js, adjust_dt=True)

    lim = ECRL_HALF + 24.0
    z_base = elevs[fl_min]["z_in"]
    tc = m.add_tower_contact(
        name="tower_multistorey_crush",
        snode=np.asarray(node_ids_s, np.int32),
        slevel=np.asarray(node_levels_s, np.int32),
        mnode=np.asarray(node_ids_m, np.int32),
        mlevel=np.asarray(node_levels_m, np.int32),
        xlim=(-lim, +lim), ylim=(-lim, +lim),
        zmin_grid=z_base - 288.0, dz_cell=144.0,
        r_cap=55.0, clr=6.5, z_ground=z_base, use_ground=True,
        mu=0.30, ktf=0.25, gmax=48.0,
    )

    f_grav = np.zeros((m.nn, 3), float)
    f_grav[:, 2] = -G_IN_S2 * m.mass_phys
    m.set_load_pattern(f_grav)

    top_fl = min(110, fl_max)
    roof_corners = [col_nodes[(c, fl_max)] for c in ("101", "201", "301", "401")]
    fl110_nds = [col_nodes[(c, top_fl)] for c in ("101", "130", "201", "230", "301", "330", "401", "430", "501", "1008")]
    elem_mid_z = 0.5 * (m.x0[m.bconn[:, 0], 2] + m.x0[m.bconn[:, 1], 2])

    ta = TowerAssembly(
        tower=tower, model=m, elevs=elevs, cols=cols, fl_min=fl_min, fl_max=fl_max, n_sub=n_sub,
        col_nodes=col_nodes, col_elems=col_elems, spandrel_elems=spandrel_elems,
        floor_elems=floor_elems, hat_elems=hat_elems, seat_joints=seat_js, splice_joints=splice_js,
        tower_contact=tc, f_gravity=f_grav, roof_corner_nodes=roof_corners, fl110_nodes=fl110_nds,
        elem_mid_z=elem_mid_z,
    )
    ta.truss_mid_nodes = truss_mid_nodes
    return ta


def ensure_settled_initiation_tower(tower: int, threads: int = 2) -> tuple[TowerAssembly, dict]:
    """Build or load the settled pre-initiation 110-storey WTC `tower` checkpoint."""
    brk_band = (89, 101) if tower == 1 else (74, 86)
    ta = build_initiation_tower(tower=tower, n_sub=2, fl_range=(1, 111), breakable_band=brk_band)
    m = ta.model
    m.lib.set_threads(threads)
    ckpt = OUT_DIR / f"wtc{tower}_init_settled.npz"
    if ckpt.exists():
        load_tower_checkpoint(ta, ckpt)
        return ta, dict(loaded=True)

    t0 = time.perf_counter()
    m.damping = 9.0
    m.run(1.50, lam=lambda t: 0.5 * (1.0 - math.cos(math.pi * min(1.0, t / 0.55))))
    m.damping = 3.5
    m.run(2.20, lam=lambda _t: 1.0)
    ke_ie = float(m.kinout[0] / max(m.energy[0], 1e-9))
    max_vz = float(np.max(np.abs(m.v[ta.fl110_nodes, 2])))
    sp_f = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints else 0
    st_f = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints else 0
    err = float(m.energy_summary()["rel_error"])

    ie0 = float(m.energy[0] + m.energy[1])
    j0 = (ta.seat_joints.internal_work() if ta.seat_joints else 0.0) + (ta.splice_joints.internal_work() if ta.splice_joints else 0.0)
    added_frac = float(m.added_mass) / max(float(m.mass_phys.sum()), 1e-12)
    assert added_frac < 0.05, f"Unexpected added_mass_frac={added_frac*100:.2f}% (> 5%)"
    m.v.fill(0.0); m.w.fill(0.0)
    m.energy[:] = [ie0, 0.0, float(m.energy[2]), 0.0]
    m.kinout[:] = [0.0, 0.0, ie0 + j0]
    m.w_ext = ie0 + j0
    m.ke0 = 0.0; m.t = 0.0; m.cycle = 0; m._prepared = False
    save_tower_checkpoint(ta, ckpt)
    return ta, dict(
        loaded=False, wall_s=round(time.perf_counter() - t0, 1),
        dt_ms=round(m.dt * 1000.0, 4), added_mass_pct=round(added_frac * 100.0, 4),
        ke_ie_pct=round(100.0 * ke_ie, 5), max_vz_ips=round(max_vz, 4),
        detached=sp_f + st_f, err_pct=round(100.0 * err, 5),
    )


def apply_diagonal_impact_map(
    ta: TowerAssembly,
    impact_map: dict,
    include_heavy: bool = True,
    bfac_target: float = 1.0,
    defer_state: dict | None = None,
) -> tuple[np.ndarray, dict]:
    """Identify and prepare `bfac` removal of ONLY the floor-by-floor diagonal impact columns and destroyed floor bays."""
    m = ta.model
    removed: list[int] = []
    targets = {"Severed", "Heavy"} if include_heavy else {"Severed"}
    n_perim_segs = 0
    n_core_segs = 0

    sev_segs: set[tuple[str, int]] = set()
    for cid, fl_dict in impact_map["perim_damage"].items():
        for fl_str, lvl in fl_dict.items():
            if lvl not in targets:
                continue
            fl_low = int(fl_str)
            if ta.fl_min <= fl_low < ta.fl_max:
                sev_segs.add((cid, fl_low))
                for eid in ta.col_elems.get((cid, fl_low), ()):
                    m.bfac[eid] = bfac_target
                    removed.append(int(eid))
                n_perim_segs += 1

    for cid, fl_dict in impact_map["core_damage"].items():
        for fl_str, lvl in fl_dict.items():
            if lvl not in targets:
                continue
            fl_low = int(fl_str)
            if ta.fl_min <= fl_low < ta.fl_max:
                sev_segs.add((cid, fl_low))
                for eid in ta.col_elems.get((cid, fl_low), ()):
                    m.bfac[eid] = bfac_target
                    removed.append(int(eid))
                n_core_segs += 1

    n_floor_elems = 0
    rad = 72.0
    rad2 = rad * rad
    for fl_str, bbox in impact_map["destroyed_floors"].items():
        fl = int(fl_str)
        if fl not in ta.floor_elems:
            continue
        feids = ta.floor_elems[fl]
        cells = np.asarray(bbox.get("cells", []), float)
        if len(cells):
            xa = m.x0[m.bconn[feids, 0], :2]
            xb = m.x0[m.bconn[feids, 1], :2]
            hit = np.zeros(len(feids), dtype=bool)
            for s in (0.25, 0.50, 0.75):
                pts = (1.0 - s) * xa + s * xb
                d2 = ((pts[:, None, 0] - cells[None, :, 0]) ** 2 + (pts[:, None, 1] - cells[None, :, 1]) ** 2).min(axis=1)
                hit |= (d2 <= rad2)
        else:
            mid_xy = 0.5 * (m.x0[m.bconn[feids, 0], :2] + m.x0[m.bconn[feids, 1], :2])
            hit = (
                (mid_xy[:, 0] >= bbox["x_min"] - 24.0) & (mid_xy[:, 0] <= bbox["x_max"] + 24.0) &
                (mid_xy[:, 1] >= bbox["y_min"] - 24.0) & (mid_xy[:, 1] <= bbox["y_max"] + 24.0)
            )
        for eid in feids[hit]:
            m.bfac[int(eid)] = bfac_target
            removed.append(int(eid))
        n_floor_elems += int(hit.sum())

    n_spandrels = 0
    sev_at_fl: dict[int, set[str]] = {}
    for cid, fl_dict in impact_map["perim_damage"].items():
        for fl_str, lvl in fl_dict.items():
            if lvl in targets:
                fl = int(fl_str)
                sev_at_fl.setdefault(fl, set()).add(cid)
                sev_at_fl.setdefault(fl + 1, set()).add(cid)
    node_to_cid = {nid: cid for (cid, _fl), nid in ta.col_nodes.items()}
    for fl, speids in ta.spandrel_elems.items():
        scids = sev_at_fl.get(fl, set())
        if not scids:
            continue
        for eid in speids:
            n0, n1 = int(m.bconn[eid, 0]), int(m.bconn[eid, 1])
            if (node_to_cid.get(n0, "") in scids) and (node_to_cid.get(n1, "") in scids):
                m.bfac[int(eid)] = bfac_target
                removed.append(int(eid))
                n_spandrels += 1

    blown_out_nodes: set[int] = {
        nid for (cid, fl), nid in ta.col_nodes.items()
        if (cid, fl - 1) in sev_segs and (cid, fl) in sev_segs
    }
    blown_truss_nodes: set[int] = set()
    if ta.seat_joints is not None and blown_out_nodes:
        st_j = ta.seat_joints
        for i in range(len(st_j.na)):
            if int(st_j.nb[i]) in blown_out_nodes:
                blown_truss_nodes.add(int(st_j.na[i]))
    dead_nodes = blown_out_nodes | blown_truss_nodes
    if dead_nodes:
        hit_dead = np.isin(m.bconn[:, 0], list(dead_nodes)) | np.isin(m.bconn[:, 1], list(dead_nodes))
        for eid in np.nonzero(hit_dead)[0]:
            m.bfac[int(eid)] = bfac_target
            removed.append(int(eid))

    truss_eids = {int(e) for arr in m.beam_parts.get("floor_trusses", []) for e in arr}
    removed_set = set(int(e) for e in removed)
    while True:
        alive_beam = np.ones(m.nb, dtype=bool)
        if removed_set:
            alive_beam[list(removed_set)] = False
        connected_now = np.zeros(m.nn, dtype=bool)
        alive_bc = m.bconn[alive_beam]
        if len(alive_bc):
            connected_now[alive_bc[:, 0]] = True
            connected_now[alive_bc[:, 1]] = True

        dead_truss_nodes: set[int] = set()
        for eid in removed_set:
            if eid in truss_eids:
                dead_truss_nodes.add(int(m.bconn[eid, 0]))
                dead_truss_nodes.add(int(m.bconn[eid, 1]))
        if ta.seat_joints is not None:
            st_j = ta.seat_joints
            for i in range(len(st_j.na)):
                nb_i = int(st_j.nb[i])
                if nb_i >= 0 and not connected_now[nb_i]:
                    dead_truss_nodes.add(int(st_j.na[i]))

        if not dead_truss_nodes:
            break
        dead_arr = np.fromiter(dead_truss_nodes, dtype=np.int32)
        hit_more = alive_beam & (np.isin(m.bconn[:, 0], dead_arr) | np.isin(m.bconn[:, 1], dead_arr))
        new_eids = [int(e) for e in np.nonzero(hit_more)[0]]
        if not new_eids:
            break
        for eid in new_eids:
            m.bfac[eid] = bfac_target
            removed_set.add(eid)

    rem_arr = np.asarray(sorted(removed_set), dtype=np.int32)

    # Identify strictly degree-0 orphaned cavity nodes (zero surviving beams connected) and detach phantom joints/gravity:
    alive_beam = np.ones(m.nb, dtype=bool)
    if len(rem_arr):
        alive_beam[rem_arr] = False
    connected = np.zeros(m.nn, dtype=bool)
    alive_bconn = m.bconn[alive_beam]
    if len(alive_bconn):
        connected[alive_bconn[:, 0]] = True
        connected[alive_bconn[:, 1]] = True
    orphan_mask = ~connected
    orphans = np.nonzero(orphan_mask)[0].astype(np.int32)
    orphan_mass_kip = float(m.mass_phys[orphans].sum() * G_IN_S2) if len(orphans) else 0.0
    tot_mass_kip = max(float(m.mass_phys.sum() * G_IN_S2), 1e-9)
    jmasks = [
        orphan_mask[js.na] | np.where(js.nb >= 0, orphan_mask[np.maximum(js.nb, 0)], False)
        for js in m.joint_sets
    ]
    if defer_state is not None:
        defer_state["orphans"] = orphans
        defer_state["fpat0"] = m.fpat[orphans].copy() if len(orphans) else np.zeros((0, 6), float)
        defer_state["jmasks"] = jmasks
    elif len(orphans):
        m.fpat[orphans, :] = 0.0
        m.v[orphans, :] = 0.0
        m.w[orphans, :] = 0.0
        for js, jmask in zip(m.joint_sets, jmasks):
            js.state[jmask] = 2

    info = dict(
        n_perim_segs=n_perim_segs,
        n_core_segs=n_core_segs,
        n_floor_elems=n_floor_elems,
        n_spandrels=n_spandrels,
        n_orphan_nodes=int(len(orphans)),
        orphan_mass_kip=round(orphan_mass_kip, 1),
        orphan_mass_pct=round(100.0 * orphan_mass_kip / tot_mass_kip, 3),
        total_removed_elems=int(len(rem_arr)),
    )
    return rem_arr, info


def run_post_impact_20c(
    tower: int,
    level: str,
    impact_map: dict,
    t_end: float = 6.0,
    threads: int = 1,
    save_ckpt: bool = False,
) -> dict:
    """Run Part B Gate 1 (`20 C` diagonal-gash survival) from settled pre-initiation checkpoint."""
    t_wall0 = time.perf_counter()
    ta, _sinfo = ensure_settled_initiation_tower(tower, threads=threads)
    m = ta.model

    z110_0 = float(m.x[ta.fl110_nodes, 2].mean())
    fl_obs = 99 if tower == 1 else 83
    z_obs0 = np.array([m.x[ta.col_nodes[(c, fl_obs)], 2] for c in ("130", "230", "330", "430")])

    defer_state: dict = {}
    rem_arr, rem_info = apply_diagonal_impact_map(
        ta, impact_map, include_heavy=True, bfac_target=1.0, defer_state=defer_state,
    )
    orphans = defer_state["orphans"]
    fpat0_orph = defer_state["fpat0"]
    jmasks = defer_state["jmasks"]
    detached_orph = False
    t_ramp = float(impact_map["trajectory"]["impact_dur_s"])

    f1_hz = 0.090
    m.damping = 2.0 * 0.030 * (2.0 * math.pi * f1_hz)
    m._prepare()

    max_err = 0.0
    trace = []
    next_log = 0.50
    while m.t < t_end - 1e-9:
        dt_step = min(m.dt, t_end - m.t)
        tn = m.t + dt_step
        if tn < t_ramp:
            frac = 0.5 * (1.0 + math.cos(math.pi * tn / t_ramp))
            m.bfac[rem_arr] = frac
            if len(orphans):
                m.fpat[orphans, :] = frac * fpat0_orph
        else:
            m.bfac[rem_arr] = 0.0
            if not detached_orph:
                if len(orphans):
                    m.fpat[orphans, :] = 0.0
                    m.v[orphans, :] = 0.0
                    m.w[orphans, :] = 0.0
                for js, jmask in zip(m.joint_sets, jmasks):
                    js.state[jmask] = 2
                detached_orph = True
        if m.t >= 3.0:
            m.damping = 2.0 * 0.005 * (2.0 * math.pi * f1_hz)
        m.step(1.0)
        if m.t >= next_log - 1e-9 or abs(m.t - t_end) < 1e-9:
            z110 = float(m.x[ta.fl110_nodes, 2].mean())
            vz110 = float(m.v[ta.fl110_nodes, 2].mean())
            drop_ft = (z110_0 - z110) / 12.0
            es = m.energy_summary()
            max_err = max(max_err, float(es["rel_error"]))
            ke_ie = float(m.kinout[0] / max(m.energy[0], 1e-9))
            sp_fail = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints else 0
            st_fail = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints else 0
            trace.append(dict(
                t=round(float(m.t), 3),
                drop_in=round(drop_ft * 12.0, 3),
                vz_ips=round(vz110, 3),
                ke_ie_pct=round(100.0 * ke_ie, 4),
                err_pct=round(100.0 * float(es["rel_error"]), 4),
                sp_fail=sp_fail,
                st_fail=st_fail,
            ))
            next_log += 0.50

    z110_end = float(m.x[ta.fl110_nodes, 2].mean())
    vz110_end = float(m.v[ta.fl110_nodes, 2].mean())
    drop_end_ft = (z110_0 - z110_end) / 12.0
    ke_ie_end = float(m.kinout[0] / max(m.energy[0], 1e-9))
    sp_fail_end = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints else 0
    st_fail_end = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints else 0

    rc = ta.roof_corner_nodes
    dx0 = m.x0[rc] - m.x0[rc].mean(axis=0)
    dz = (m.x[rc, 2] - m.x0[rc, 2])
    sx = float((dx0[:, 0] * dz).sum() / max((dx0[:, 0] ** 2).sum(), 1.0))
    sy = float((dx0[:, 1] * dz).sum() / max((dx0[:, 1] ** 2).sum(), 1.0))
    tilt_e = math.degrees(math.atan(-sx))
    tilt_s = math.degrees(math.atan(+sy))

    z_obs_end = np.array([m.x[ta.col_nodes[(c, fl_obs)], 2] for c in ("130", "230", "330", "430")])
    face_drop_in = {c: round(float(z_obs0[i] - z_obs_end[i]), 3) for i, c in enumerate(("130", "230", "330", "430"))}

    fl_check = 95 if tower == 1 else 80
    max_perim_dcr = 0.0
    max_core_dcr = 0.0
    for cid, ci in ta.cols.items():
        e0 = ta.col_elems[(cid, fl_check)][0]
        if m.bfac[e0] < 0.5:
            continue
        N = -float(m.bdiag[e0, 0])
        sec = m.beam_sections[int(m.bsec[e0])]
        fy = float(m.m_sy[int(m.bmat[e0]), 0, 0])
        dcr = N / max(float(sec.A) * fy, 1e-9)
        if ci["zone"] == "perimeter":
            max_perim_dcr = max(max_perim_dcr, dcr)
        else:
            max_core_dcr = max(max_core_dcr, dcr)

    if drop_end_ft >= 12.0 or abs(vz110_end) >= 24.0:
        outcome = "IMMEDIATE_IMPACT_COLLAPSE"
    elif drop_end_ft < 10.0 and ke_ie_end < 0.02 and abs(vz110_end) < 6.0:
        outcome = "STANDS"
    else:
        outcome = "LOCAL_FAILURE_ARREST"

    if save_ckpt and outcome == "STANDS":
        ckpt_out = OUT_DIR / f"wtc{tower}_{level}_post_impact.npz"
        save_tower_checkpoint(ta, ckpt_out)

    return dict(
        run_id=f"W{tower}_diag_20C_{level}",
        tower=tower,
        level=level,
        compact_boxes=True,
        true_spandrel_52in=True,
        intact_diaphragm_bracing=True,
        t_ramp_s=t_ramp,
        t_end_s=float(m.t),
        wall_time_s=round(time.perf_counter() - t_wall0, 2),
        outcome=outcome,
        drop_ft=round(drop_end_ft, 4),
        drop_in=round(drop_end_ft * 12.0, 3),
        vz_end_ips=round(vz110_end, 3),
        tilt_east_deg=round(tilt_e, 4),
        tilt_south_deg=round(tilt_s, 4),
        ke_over_ie_pct=round(100.0 * ke_ie_end, 4),
        max_energy_err_pct=round(100.0 * max_err, 4),
        splice_failures=sp_fail_end,
        seat_failures=st_fail_end,
        max_perim_dcr=round(max_perim_dcr, 3),
        max_core_dcr=round(max_core_dcr, 3),
        face_drop_in_obs_fl=face_drop_in,
        removed=rem_info,
        trace=trace,
    )


def _fire_zone_id(tower: int, x: float, y: float) -> int:
    """Spatial fire zone `0..3` matching `thermal_creep.fire_gas_temp`."""
    if tower == 1:
        if abs(x) <= 830.0 and abs(y) <= 530.0:
            return 1  # Core
        if y >= 400.0:
            return 0  # North
        if y <= -400.0:
            return 2  # South
        return 3      # East / West
    if abs(x) <= 530.0 and abs(y) <= 830.0:
        return 1      # Core
    if x >= 350.0:
        return 2      # East / SE
    if y <= -650.0:
        return 0      # South entry
    return 3          # North / West


def assign_fire_thermal_groups(
    ta: TowerAssembly,
    tower: int,
    impact_map: dict,
    sfrm_mode: str = "stripped",
) -> dict:
    """Assign `btg` and joint `tgroup` (`0..32`, strictly `< 64`) for fire zone floors."""
    assert sfrm_mode in ("intact", "stripped", "all_bare")
    m = ta.model
    elevs = ta.elevs
    fl_lo, fl_hi = (92, 99) if tower == 1 else (77, 84)
    z_lo = elevs[fl_lo]["z_in"] - 12.0
    z_hi = elevs[fl_hi]["z_in"] + 12.0

    # Pre-index beam component roles:
    is_floor = np.zeros(m.nb, dtype=bool)
    for pname in ("floor_trusses", "floor_slab_bridging", "floor_slab_diag", "floor_diaphragm"):
        for arr in m.beam_parts.get(pname, ()):
            is_floor[arr] = True
    is_core_beam = np.zeros(m.nb, dtype=bool)
    for arr in m.beam_parts.get("core_beams", ()):
        is_core_beam[arr] = True
    is_spandrel = np.zeros(m.nb, dtype=bool)
    for arr in m.beam_parts.get("spandrels", ()):
        is_spandrel[arr] = True

    perim_col_eids = np.zeros(m.nb, dtype=bool)
    core_col_cid: dict[int, str] = {}
    for (cid, _fl), eids in ta.col_elems.items():
        if ta.cols[cid]["zone"] == "perimeter":
            for e in eids:
                perim_col_eids[e] = True
        else:
            for e in eids:
                core_col_cid[int(e)] = cid

    xa = m.x0[m.bconn[:, 0], :2]
    xb = m.x0[m.bconn[:, 1], :2]
    mid_xy = 0.5 * (xa + xb)
    mid_z = ta.elem_mid_z
    in_band = (mid_z >= z_lo) & (mid_z <= z_hi)

    # Debris/SFRM stripping check from Part A impact swath `cells` (+-1 floor vertically, 260 in. laterally):
    sfrm_core_set = set(impact_map.get("sfrm_stripped_core_cols", []))
    floor_cell_list = [
        (elevs[int(fl_str)]["z_in"], np.asarray(bbox.get("cells", []), float))
        for fl_str, bbox in impact_map.get("destroyed_floors", {}).items()
        if len(bbox.get("cells", []))
    ]
    near_debris = np.zeros(m.nb, dtype=bool)
    if sfrm_mode == "stripped" and floor_cell_list:
        rad_s = 260.0
        rad_s2 = rad_s * rad_s
        band_idx = np.nonzero(in_band)[0]
        pts_list = [0.25 * xa[band_idx] + 0.75 * xb[band_idx], mid_xy[band_idx], 0.75 * xa[band_idx] + 0.25 * xb[band_idx]]
        zb = mid_z[band_idx]
        hit_b = np.zeros(len(band_idx), dtype=bool)
        for zf, cells in floor_cell_list:
            z_ok = np.abs(zb - zf) <= 220.0
            if not np.any(z_ok):
                continue
            sub_i = np.nonzero(z_ok)[0]
            for pts in pts_list:
                p_sub = pts[sub_i]
                d2 = ((p_sub[:, None, 0] - cells[None, :, 0]) ** 2 + (p_sub[:, None, 1] - cells[None, :, 1]) ** 2).min(axis=1)
                hit_b[sub_i[d2 <= rad_s2]] = True
        near_debris[band_idx[hit_b]] = True

    btg = np.zeros(m.nb, dtype=np.int32)
    counts = dict(stripped_truss=0, intact_truss=0, stripped_core_col=0, intact_core_col=0)
    for eid in np.nonzero(in_band)[0]:
        eid_i = int(eid)
        if eid_i in core_col_cid:
            z_id = _fire_zone_id(tower, float(mid_xy[eid_i, 0]), float(mid_xy[eid_i, 1]))
            cid = core_col_cid[eid_i]
            stripped = (sfrm_mode == "all_bare") or (sfrm_mode == "stripped" and cid in sfrm_core_set)
            c_id = 4 if stripped else 5
            counts["stripped_core_col" if stripped else "intact_core_col"] += 1
        elif perim_col_eids[eid_i] or is_spandrel[eid_i]:
            z_id = _fire_zone_id(tower, float(mid_xy[eid_i, 0]), float(mid_xy[eid_i, 1]))
            stripped = (sfrm_mode == "all_bare") or (sfrm_mode == "stripped" and bool(near_debris[eid_i]))
            c_id = 2 if stripped else 3
        elif is_core_beam[eid_i]:
            z_id = 1
            stripped = (sfrm_mode == "all_bare") or (sfrm_mode == "stripped" and bool(near_debris[eid_i]))
            c_id = 6 if stripped else 7
        elif is_floor[eid_i]:
            z_id = _fire_zone_id(tower, float(mid_xy[eid_i, 0]), float(mid_xy[eid_i, 1]))
            stripped = (sfrm_mode == "all_bare") or (sfrm_mode == "stripped" and bool(near_debris[eid_i]))
            c_id = 0 if stripped else 1
            counts["stripped_truss" if stripped else "intact_truss"] += 1
        else:
            continue
        btg[eid_i] = 1 + 8 * z_id + c_id

    assert int(btg.max()) <= 32, f"btg overflow: {btg.max()}"
    m.btg[:] = btg

    # Joint thermal groups: seats inherit connected floor-truss group if in band, splices inherit column group:
    truss_eids_arr = np.concatenate(m.beam_parts.get("floor_trusses", [np.zeros(0, np.int32)]))
    node_truss_tg: dict[int, int] = {}
    for eid in truss_eids_arr:
        tg_e = int(btg[int(eid)])
        if tg_e > 0:
            node_truss_tg[int(m.bconn[eid, 0])] = tg_e
            node_truss_tg[int(m.bconn[eid, 1])] = tg_e

    if ta.seat_joints is not None:
        js = ta.seat_joints
        jtg = np.zeros(len(js.na), dtype=np.int32)
        for i in range(len(js.na)):
            tg_a = node_truss_tg.get(int(js.na[i]), 0)
            if tg_a > 0:
                jtg[i] = tg_a
            else:
                nb_i = int(js.nb[i])
                if nb_i >= 0:
                    zn = float(m.x0[nb_i, 2])
                    if z_lo <= zn <= z_hi:
                        zid = _fire_zone_id(tower, float(m.x0[nb_i, 0]), float(m.x0[nb_i, 1]))
                        cid_j = 0 if sfrm_mode == "all_bare" else 1
                        jtg[i] = 1 + 8 * zid + cid_j
        js.tgroup[:] = jtg

    if ta.splice_joints is not None:
        js = ta.splice_joints
        jtg = np.zeros(len(js.na), dtype=np.int32)
        for i in range(len(js.na)):
            nb_i = int(js.nb[i])
            if nb_i >= 0 and z_lo <= float(m.x0[nb_i, 2]) <= z_hi:
                zid = _fire_zone_id(tower, float(m.x0[nb_i, 0]), float(m.x0[nb_i, 1]))
                cid_j = 2 if sfrm_mode == "all_bare" else 3
                jtg[i] = 1 + 8 * zid + cid_j
        js.tgroup[:] = jtg

    return counts


def _rezero_orphan_gravity(ta: TowerAssembly) -> None:
    """Re-zero gravity `fpat` on nodes whose attached beams all have `bfac <= 0.5` after checkpoint load."""
    m = ta.model
    alive = m.bfac > 0.5
    connected = np.zeros(m.nn, dtype=bool)
    ab = m.bconn[alive]
    if len(ab):
        connected[ab[:, 0]] = True
        connected[ab[:, 1]] = True
    orph = ~connected
    if np.any(orph):
        m.fpat[orph, :] = 0.0
        m.v[orph, :] = 0.0
        m.w[orph, :] = 0.0


def _run_ramp_from_settled(ta: TowerAssembly, impact_map: dict, t_ramp_end: float = 2.0) -> None:
    """Apply diagonal impact map from settled state over physical transit time and damp out to `t_ramp_end`."""
    m = ta.model
    defer_state: dict = {}
    rem_arr, _ = apply_diagonal_impact_map(ta, impact_map, include_heavy=True, bfac_target=1.0, defer_state=defer_state)
    orphans = defer_state["orphans"]
    fpat0_orph = defer_state["fpat0"]
    jmasks = defer_state["jmasks"]
    t_ramp = float(impact_map["trajectory"]["impact_dur_s"])
    detached = False

    m.damping = 2.0 * 0.045 * (2.0 * math.pi * 0.090)
    m._prepare()
    while m.t < t_ramp_end - 1e-9:
        dt_step = min(m.dt, t_ramp_end - m.t)
        tn = m.t + dt_step
        if tn < t_ramp:
            frac = 0.5 * (1.0 + math.cos(math.pi * tn / t_ramp))
            m.bfac[rem_arr] = frac
            if len(orphans):
                m.fpat[orphans, :] = frac * fpat0_orph
        else:
            m.bfac[rem_arr] = 0.0
            if not detached:
                if len(orphans):
                    m.fpat[orphans, :] = 0.0
                    m.v[orphans, :] = 0.0
                    m.w[orphans, :] = 0.0
                for js, jmask in zip(m.joint_sets, jmasks):
                    js.state[jmask] = 2
                detached = True
        m.step(1.0)


def ensure_g2_checkpoints(tower: int, fy_mode: str = "measured", threads: int = 2) -> tuple[TowerAssembly, Path, Path]:
    """Build or verify `midspan_trusses=True` settled and Baseline `20 C` post-impact checkpoints."""
    brk_band = (89, 101) if tower == 1 else (74, 86)
    ta = build_initiation_tower(
        tower=tower, n_sub=2, fl_range=(1, 111), breakable_band=brk_band,
        midspan_trusses=True, fy_mode=fy_mode,
    )
    m = ta.model
    m.lib.set_threads(threads)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    settled_p = OUT_DIR / f"wtc{tower}_g2_{fy_mode}_settled.npz"
    post_p = OUT_DIR / f"wtc{tower}_g2_{fy_mode}_post_impact.npz"

    if settled_p.exists():
        load_tower_checkpoint(ta, settled_p)
    else:
        m.damping = 9.0
        m.run(1.50, lam=lambda t: 0.5 * (1.0 - math.cos(math.pi * min(1.0, t / 0.55))))
        m.damping = 3.5
        m.run(2.20, lam=lambda _t: 1.0)
        added_frac = float(m.added_mass) / max(float(m.mass_phys.sum()), 1e-12)
        assert added_frac < 0.05, f"G2 added_mass_pct={100*added_frac:.2f}% (> 5%)"
        assert (ta.seat_joints.state == 2).sum() == 0
        assert (ta.splice_joints.state == 2).sum() == 0
        m.v.fill(0.0); m.w.fill(0.0)
        save_tower_checkpoint(ta, settled_p)
        load_tower_checkpoint(ta, settled_p)

    if not post_p.exists():
        maps = json.loads((OUT_DIR / "impact_maps.json").read_text())
        imap = maps[f"WTC{tower}_Baseline"]
        z110_0 = float(m.x[ta.fl110_nodes, 2].mean())
        _run_ramp_from_settled(ta, imap, t_ramp_end=2.5)
        drop_in = abs(z110_0 - float(m.x[ta.fl110_nodes, 2].mean()))
        ke_ie = float(m.kinout[0] / max(m.energy[0], 1e-9))
        err = float(m.energy_summary()["rel_error"])
        assert drop_in < 2.0 and ke_ie < 0.015 and err < 0.01, (
            f"WTC{tower} g2 20C sanity failed: drop={drop_in:.2f}in ke/ie={100*ke_ie:.3f}% err={100*err:.3f}%"
        )
        m.v.fill(0.0); m.w.fill(0.0)
        save_tower_checkpoint(ta, post_p)
    return ta, settled_p, post_p


def _apply_creep_substep(
    m: Model,
    T_groups: np.ndarray,
    t_fire_sec: float,
    dt_fire_sec: float,
    active_mask: np.ndarray,
    truss_mask: np.ndarray,
    sec_A: np.ndarray,
    sec_Ix: np.ndarray,
    sec_zmax: np.ndarray,
    fy_rt: np.ndarray,
) -> float:
    """Apply smooth sub-stepped `NCSTAR 1-6C Eqs. 7-9` thermal creep with exact trapezoidal work accounting."""
    alive = active_mask & (m.bfac > 0.5) & (m.b_plastic < 2)
    T_el = T_groups[m.btg]
    hot = alive & (T_el > 350.0)
    idx = np.nonzero(hot)[0]
    if not len(idx):
        m.step(1.0)
        return 0.0

    sig_ax = m.bdiag[idx, 0] / np.maximum(sec_A[idx], 1e-6)
    deps_ax = creep_strain_increment(sig_ax, T_el[idx], fy_rt[idx], t_fire_sec, dt_fire_sec, max_d_eps=0.0004)
    N_pre = m.bdiag[idx, 0].copy()
    m.bq[idx, 0] += deps_ax

    t_hot = hot & truss_mask
    t_idx = np.nonzero(t_hot)[0]
    if len(t_idx):
        zm = np.maximum(sec_zmax[t_idx], 0.5)
        Ix_v = np.maximum(sec_Ix[t_idx], 1e-3)
        M2A_pre = m.bdiag[t_idx, 1].copy()
        M2B_pre = m.bdiag[t_idx, 2].copy()
        de_A = creep_strain_increment(M2A_pre * zm / Ix_v, T_el[t_idx], fy_rt[t_idx], t_fire_sec, dt_fire_sec, max_d_eps=0.0004)
        de_B = creep_strain_increment(M2B_pre * zm / Ix_v, T_el[t_idx], fy_rt[t_idx], t_fire_sec, dt_fire_sec, max_d_eps=0.0004)
        dth_A = np.clip((de_A / zm) * (m.bL0[t_idx] / 3.0), -0.0010, 0.0010)
        dth_B = np.clip((de_B / zm) * (m.bL0[t_idx] / 3.0), -0.0010, 0.0010)
        m.bq[t_idx, 1] += dth_A
        m.bq[t_idx, 2] += dth_B

    m.step(1.0)

    alive_post = m.b_plastic[idx] < 2
    N_post = np.where(alive_post, m.bdiag[idx, 0], N_pre)
    m.energy[3] -= float(np.sum(np.where(alive_post, 0.5 * (N_pre + N_post) * m.bL0[idx] * deps_ax, 0.0)))
    if len(t_idx):
        t_alive = m.b_plastic[t_idx] < 2
        M2A_post = np.where(t_alive, m.bdiag[t_idx, 1], M2A_pre)
        M2B_post = np.where(t_alive, m.bdiag[t_idx, 2], M2B_pre)
        m.energy[3] -= float(np.sum(np.where(
            t_alive,
            0.5 * (M2A_pre + M2A_post) * dth_A + 0.5 * (M2B_pre + M2B_post) * dth_B,
            0.0,
        )))
    return float(np.max(np.abs(deps_ax)))


def run_fire_initiation(
    run_id: str,
    tower: int,
    impact_level: str = "Baseline",
    sfrm_mode: str = "stripped",
    T_gas_peak: float = 1000.0,
    creep_on: bool = True,
    fy_mode: str = "measured",
    core_intact: bool = False,
    threads: int = 2,
) -> dict:
    """Run Part B Gate 2 coupled heating + thermal expansion + E(T)/Fy(T) + creep + collapse initiation."""
    t_wall0 = time.perf_counter()
    ta, settled_p, post_p = ensure_g2_checkpoints(tower, fy_mode=fy_mode, threads=threads)
    m = ta.model
    m.lib.set_threads(threads)
    maps = json.loads((OUT_DIR / "impact_maps.json").read_text())

    if impact_level == "None":
        imap = copy.deepcopy(maps[f"WTC{tower}_Baseline"])
        load_tower_checkpoint(ta, settled_p)
    elif impact_level == "Baseline" and not core_intact:
        imap = copy.deepcopy(maps[f"WTC{tower}_Baseline"])
        load_tower_checkpoint(ta, post_p)
        _rezero_orphan_gravity(ta)
    else:
        imap = copy.deepcopy(maps[f"WTC{tower}_{impact_level}"])
        if core_intact:
            imap["core_damage"] = {}
        load_tower_checkpoint(ta, settled_p)
        _run_ramp_from_settled(ta, imap, t_ramp_end=2.0)
        # Re-baseline clock & settled-plus-impact energy for heating phase:
        m.v.fill(0.0); m.w.fill(0.0)
        ie0 = float(m.energy[0] + m.energy[1])
        j0 = (ta.seat_joints.internal_work() if ta.seat_joints else 0.0) + (ta.splice_joints.internal_work() if ta.splice_joints else 0.0)
        m.energy[:] = [ie0, 0.0, float(m.energy[2]), 0.0]
        m.kinout[:] = [0.0, 0.0, ie0 + j0]
        m.w_ext = ie0 + j0
        m.ke0 = 0.0; m.t = 0.0; m.cycle = 0; m._prepared = False

    # Baseline roofline & bowing monitoring nodes right before heating:
    z110_0 = float(m.x[ta.fl110_nodes, 2].mean())
    fl_fire_lo, fl_fire_hi = (94, 98) if tower == 1 else (78, 83)
    bow_nodes = [
        ta.col_nodes[(f"3{k:02d}", fl)]
        for k in range(5, 56, 5) for fl in range(fl_fire_lo, fl_fire_hi + 1)
    ]
    bow_x0 = m.x[bow_nodes, 1].copy() if tower == 1 else m.x[bow_nodes, 0].copy()

    fire_mid_pairs: list[tuple[int, int, int]] = []
    for (fl, li), n_mid in getattr(ta, "truss_mid_nodes", {}).items():
        if fl_fire_lo - 1 <= fl <= fl_fire_hi + 1:
            eids_m = [e for arr in m.beam_parts.get("floor_trusses", []) for e in arr if m.bconn[e, 0] == n_mid or m.bconn[e, 1] == n_mid]
            if len(eids_m) == 2 and m.bfac[eids_m[0]] > 0.5 and m.bfac[eids_m[1]] > 0.5:
                n0 = int(m.bconn[eids_m[0], 0] if m.bconn[eids_m[0], 1] == n_mid else m.bconn[eids_m[0], 1])
                n1 = int(m.bconn[eids_m[1], 0] if m.bconn[eids_m[1], 1] == n_mid else m.bconn[eids_m[1], 1])
                fire_mid_pairs.append((n_mid, n0, n1))

    sp0_f = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints else 0
    st0_f = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints else 0
    sfrm_counts = assign_fire_thermal_groups(ta, tower, imap, sfrm_mode=sfrm_mode)

    t_end_min = 105.0 if tower == 1 else 60.0
    n_macro = 45
    t_heat_s = 4.5
    dt_macro_s = t_heat_s / n_macro
    dt_fire_sec = (t_end_min * 60.0) / n_macro
    _t_min_arr, T_hist = build_thermal_histories(tower, t_end_min, T_gas_peak=T_gas_peak, n_points=n_macro + 1)

    # Precompute element property vectors for fast creep updates:
    sec_A = np.array([s.A for s in m.beam_sections], float)[m.bsec]
    sec_Ix = np.array([s.Ix for s in m.beam_sections], float)[m.bsec]
    sec_zmax = np.array([s.zmax for s in m.beam_sections], float)[m.bsec]
    fy_rt = m.m_sy[m.bmat, 0, 0].astype(float)
    active_mask = m.btg > 0
    truss_mask = np.zeros(m.nb, dtype=bool)
    for arr in m.beam_parts.get("floor_trusses", ()):
        truss_mask[arr] = True

    f1_hz = 0.090
    m.damping = 2.0 * 0.025 * (2.0 * math.pi * f1_hz)
    m._prepare()
    m.Tprev[:] = 20.0
    m.Tnow[:] = 20.0

    rc = ta.roof_corner_nodes
    max_err = 0.0
    max_sag_in = 0.0
    max_bow_in = 0.0
    t_init_min = None
    collapsed = False
    trace: list[dict] = []

    def _metrics(t_fire_m: float) -> tuple[float, float, float, float, float, float, float, int, int]:
        nonlocal max_err, max_sag_in, max_bow_in, t_init_min, collapsed
        z110 = float(m.x[ta.fl110_nodes, 2].mean())
        drop_ft = (z110_0 - z110) / 12.0
        vz = float(m.v[ta.fl110_nodes, 2].mean())
        ke_ie = float(m.kinout[0] / max(m.energy[0], 1e-9))
        err = float(m.energy_summary()["rel_error"])
        max_err = max(max_err, err)

        dx0 = m.x0[rc] - m.x0[rc].mean(axis=0)
        dz = m.x[rc, 2] - m.x0[rc, 2]
        sx = float((dx0[:, 0] * dz).sum() / max((dx0[:, 0] ** 2).sum(), 1.0))
        sy = float((dx0[:, 1] * dz).sum() / max((dx0[:, 1] ** 2).sum(), 1.0))
        te = math.degrees(math.atan(-sx))
        ts = math.degrees(math.atan(+sy))

        if tower == 1:
            bow = float(np.max(m.x[bow_nodes, 1] - bow_x0))
        else:
            bow = float(np.max(bow_x0 - m.x[bow_nodes, 0]))
        max_bow_in = max(max_bow_in, bow)

        if fire_mid_pairs:
            sag = max(0.5 * (float(m.x[n0, 2]) + float(m.x[n1, 2])) - float(m.x[nm, 2]) for nm, n0, n1 in fire_mid_pairs)
            max_sag_in = max(max_sag_in, sag)

        sp_f = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints else 0
        st_f = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints else 0
        if (drop_ft >= 12.0 and vz <= -24.0) or (max(abs(te), abs(ts)) >= 8.0 and drop_ft >= 6.0):
            collapsed = True
            if t_init_min is None:
                t_init_min = round(float(t_fire_m), 2)
        return drop_ft, vz, te, ts, ke_ie, err, bow, sp_f, st_f

    steps_per_macro = max(1, int(round(dt_macro_s / m.dt)))
    n_creep_sub = max(1, (steps_per_macro + 19) // 20)
    dt_sub_fire = dt_fire_sec / n_creep_sub

    for k in range(n_macro):
        t0_m = m.t
        t1_m = (k + 1) * dt_macro_s
        T0, T1 = T_hist[k], T_hist[k + 1]
        sub_c = 0
        while m.t < t1_m - 1e-9:
            u = min(1.0, max(0.0, (m.t + m.dt - t0_m) / max(dt_macro_s, 1e-9)))
            T_cur = T0 + u * (T1 - T0)
            m.Tnow[:] = T_cur[:len(m.Tnow)]
            if creep_on and (sub_c % 20 == 0) and float(T_cur.max()) > 350.0:
                t_fire_cur_s = (k + u) * dt_fire_sec
                _apply_creep_substep(
                    m, T_cur, t_fire_cur_s, dt_sub_fire,
                    active_mask, truss_mask, sec_A, sec_Ix, sec_zmax, fy_rt,
                )
            else:
                m.step(1.0)
            m.Tprev[:] = m.Tnow
            sub_c += 1
        t_fire_m = (k + 1) * (t_end_min / n_macro)
        drop_ft, vz, te, ts, ke_ie, err, bow, sp_f, st_f = _metrics(t_fire_m)
        if drop_ft >= 2.0 or abs(vz) >= 12.0:
            m.damping = 2.0 * 0.005 * (2.0 * math.pi * f1_hz)
        if (k + 1) % 3 == 0 or collapsed:
            trace.append(dict(
                t_fire_min=round(t_fire_m, 2), drop_ft=round(drop_ft, 3), vz_ips=round(vz, 2),
                tilt_e=round(te, 2), tilt_s=round(ts, 2), bow_in=round(bow, 2),
                ke_ie_pct=round(100.0 * ke_ie, 3), err_pct=round(100.0 * err, 3),
                sp_fail=sp_f, st_fail=st_f,
            ))
        if collapsed:
            break

    # Dynamic run-out if active descent was underway at end of heating without full 12-ft drop yet:
    drop_ft, vz, te, ts, ke_ie, err, bow, sp_f, st_f = _metrics(t_end_min)
    if not collapsed and (drop_ft >= 1.5 or abs(vz) >= 6.0 or ke_ie >= 0.02):
        m.damping = 2.0 * 0.005 * (2.0 * math.pi * f1_hz)
        t_ro_end = m.t + 2.5
        while m.t < t_ro_end - 1e-9 and not collapsed:
            t_next = min(t_ro_end, m.t + 0.25)
            while m.t < t_next - 1e-9:
                m.Tnow[:] = T_hist[-1, :len(m.Tnow)]
                m.step(1.0)
                m.Tprev[:] = m.Tnow
            drop_ft, vz, te, ts, ke_ie, err, bow, sp_f, st_f = _metrics(t_end_min)
            trace.append(dict(
                t_fire_min=round(t_end_min, 2), t_runout_s=round(m.t - t_heat_s, 2),
                drop_ft=round(drop_ft, 3), vz_ips=round(vz, 2),
                tilt_e=round(te, 2), tilt_s=round(ts, 2), bow_in=round(bow, 2),
                ke_ie_pct=round(100.0 * ke_ie, 3), err_pct=round(100.0 * err, 3),
                sp_fail=sp_f, st_fail=st_f,
            ))

    if collapsed:
        outcome = "INITIATED_COLLAPSE"
    elif drop_ft < 10.0 and ke_ie < 0.02 and abs(vz) < 6.0 and st_f <= st0_f + 4 and sp_f <= sp0_f + 2:
        outcome = "STANDS"
    else:
        outcome = "LOCAL_FAILURE_ARREST"

    # Extract peak temperatures per component class across assigned thermal groups:
    used_tg = set(np.unique(m.btg).tolist())
    max_T_truss = max([float(T_hist[:, g].max()) for g in used_tg if g > 0 and (g - 1) % 8 in (0, 1)], default=20.0)
    max_T_perim = max([float(T_hist[:, g].max()) for g in used_tg if g > 0 and (g - 1) % 8 in (2, 3)], default=20.0)
    max_T_core = max([float(T_hist[:, g].max()) for g in used_tg if g > 0 and (g - 1) % 8 in (4, 5)], default=20.0)

    res = dict(
        run_id=run_id,
        tower=tower,
        impact_level=impact_level,
        sfrm_mode=sfrm_mode,
        T_gas_peak_c=T_gas_peak,
        creep_on=creep_on,
        fy_mode=fy_mode,
        core_intact=core_intact,
        outcome=outcome,
        t_init_min=t_init_min,
        drop_ft=round(drop_ft, 3),
        vz_end_ips=round(vz, 2),
        tilt_east_deg=round(te, 3),
        tilt_south_deg=round(ts, 3),
        max_truss_sag_in=round(max_sag_in, 2),
        max_wall_bow_in=round(max_bow_in, 2),
        max_T_truss_c=round(max_T_truss, 1),
        max_T_perim_c=round(max_T_perim, 1),
        max_T_core_c=round(max_T_core, 1),
        seat_failures=st_f,
        splice_failures=sp_f,
        ke_over_ie_pct=round(100.0 * ke_ie, 3),
        max_energy_err_pct=round(100.0 * max_err, 3),
        wall_time_s=round(time.perf_counter() - t_wall0, 2),
        sfrm_counts=sfrm_counts,
        trace=trace,
    )
    runs_dir = OUT_DIR / "runs"
    runs_dir.mkdir(parents=True, exist_ok=True)
    (runs_dir / f"{run_id}.json").write_text(json.dumps(res, indent=2) + "\n")
    return res
