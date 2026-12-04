"""Full 110-storey, 283-column 3D explicit structural model builder for WTC 1 & WTC 2 (`docs/wtc12_plan.md` Step 5).

Assembles in `wtc7.xfe`:
  - All 283 continuous columns (`236` welded `14-in.` perimeter boxes `101..459` + `47` core box/W14 columns `501..1008`,
    with WTC 2's exact 90-deg CCW rotation relative to WTC 1), `n_sub` elements per storey across `fl_range` (default `1..111`);
  - All 12 NIST supplied steel grades (`36` to `100 ksi`) with `NCSTAR 1-3D` temperature-dependent `E(T)` and `Fy(T)`;
  - Thin-walled box local plate crippling (`AISC E7 Q`) + Wierzbicki-Abramowicz post-buckling folding (`s_fold`, `compact`);
  - `52-in.` perimeter spandrel belts at every floor (`236` perimeter bays including 4 beveled corners);
  - Explicit Floors 107-110 Outrigger Hat Truss (`16` heavy box outriggers `A..P` + core bracing);
  - Core structural grid beams + `64` paired `6'-8"` outer composite floor truss lines per floor, with optional
    coupled 6-DOF breakable exterior & core seats (`TRUSS_EXT_LONG`, `TRUSS_EXT_SHORT`, `TRUSS_CORE_SEAT`) and
    staggered 3-col x 3-storey bolted column splices in `breakable_band`;
  - Multi-storey 3D `TowerContact` with natural geometric `207'-2" x 207'-2"` footprint overboard debris shedding;
  - Aircraft impact damage cases (`W1_caseA`, `W1_nist`, `W2_caseC`, `W2_nist`), ambient gap triggers (`G1`-`G4`),
    `1,000 Hz` & `30 fps` `Floor 110` "missing jolt" roofline audit, crush-up/crush-down partition, and 4-class outcome classifier.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc7.xfe import (
    EP_GRID,
    JointSet,
    Material,
    Model,
    RHO_STEEL,
    T_GRID,
    TowerContact,
    box_beam_section,
    rect_beam_section,
    w_beam_section,
)
from wtc12.data import (
    AREA_CORE_FT2,
    AREA_OUTER_FT2,
    ECRL_HALF,
    IMPACT_DAMAGE_CASES,
    STEEL_GRADES,
    TOWER_CONNECTIONS,
    build_column_plan,
    build_tower_elevations,
    core_column_spec,
    nist_bolt_temp_factor,
    nist_temp_factors,
    perimeter_column_spec,
)

G_IN_S2 = 386.1


def make_wtc12_steel(grade_key: str, fy_scale: float = 1.0) -> Material:
    """Build temperature-dependent J2/uniaxial `Material` from `NCSTAR 1-6C Table 3-1` & `1-3D Table 6-2`.
    Perimeter column grades (`P*`) include the `1.22x` rigid spandrel-panel-zone elastic stiffness factor
    documented in `NCSTAR 1-2A §3.2.6` (p. 40) while keeping yield/ultimate strengths and density physical."""
    g = STEEL_GRADES[grade_key]
    fy0 = g["fy_rt"] * fy_scale
    fu0 = g["fu_rt"] * fy_scale
    e_rat, fy_rat = nist_temp_factors(T_GRID)
    e_mult = 1.22 if grade_key.startswith("P") else 1.0
    Ev = (29700.0 * e_mult) * e_rat
    # Thermal expansion of structural steel from 20 C (NCSTAR 1-3D Eq. 4-2):
    dT = np.maximum(T_GRID - 20.0, 0.0)
    eth = (1.20e-5 + 0.40e-8 * dT) * dT
    base_ep = fy0 + (fu0 - fy0) * (1.0 - np.exp(-EP_GRID / 0.035))
    sy = fy_rat[:, None] * base_ep[None, :]
    return Material(grade_key, Ev, eth, sy, 0.30, RHO_STEEL, 0)


@dataclass
class TowerAssembly:
    tower: int
    model: Model
    elevs: dict[int, dict]
    cols: dict[str, dict]
    fl_min: int
    fl_max: int
    n_sub: int
    # Node & element lookup tables:
    col_nodes: dict[tuple[str, int], int]                  # (col_id, fl) -> node_id at floor elevation
    col_elems: dict[tuple[str, int], list[int]]            # (col_id, fl_low) -> beam element ids in [fl_low, fl_low+1]
    spandrel_elems: dict[int, np.ndarray]                  # fl -> beam element ids
    floor_elems: dict[int, np.ndarray]                     # fl -> truss + core beam element ids
    hat_elems: np.ndarray
    seat_joints: JointSet | None
    splice_joints: JointSet | None
    tower_contact: TowerContact
    f_gravity: np.ndarray                                  # (nn, 3) physical gravity force vector (-Z kip)
    roof_corner_nodes: list[int]
    fl110_nodes: list[int]
    elem_mid_z: np.ndarray                                 # (nb,) initial mid-height z for crush-up vs crush-down audit


def _nearest_col(target_xy: tuple[float, float], candidates: list[tuple[str, float, float]]) -> str:
    tx, ty = target_xy
    return min(candidates, key=lambda c: (c[1] - tx) ** 2 + (c[2] - ty) ** 2)[0]


def build_tower_model(
    tower: int = 1,
    n_sub: int = 2,
    fl_range: tuple[int, int] = (1, 111),
    breakable_band: tuple[int, int] | None = None,
    crush_refine_band: tuple[int, int] | None = None,
    ll_fraction: float = 0.25,
    s_fold: float = 1.0,
    compact_boxes: bool = False,
    fy_scale: float = 1.0,
    seat_cap_scale: float = 1.0,
    splice_cap_scale: float = 1.0,
    footprint_margin_in: float = 24.0,
    dt_min: float | None = 2.6e-4,
) -> TowerAssembly:
    """Assemble the 3D WTC 1 (`tower=1`) or WTC 2 (`tower=2`) explicit structural model."""
    fl_min, fl_max = fl_range
    assert 1 <= fl_min < fl_max <= 111 and n_sub >= 1
    elevs = build_tower_elevations(tower)
    cols = build_column_plan(tower)
    col_ids = list(cols.keys())   # 283 columns (236 perimeter + 47 core)

    m = Model(contact_alpha=0.08, contact_zeta=0.18)
    for gk in STEEL_GRADES:
        m.add_material(make_wtc12_steel(gk, fy_scale=fy_scale))

    sec_cache: dict[tuple, str] = {}

    def get_box_sec(B: float, D: float, tf: float, tw_out: float, tw_in: float, grade: str, force_compact: bool = False) -> str:
        key = ("box", round(B, 4), round(D, 4), round(tf, 4), round(tw_out, 4), round(tw_in, 4),
               grade, bool(compact_boxes or force_compact))
        if key not in sec_cache:
            sname = f"box_{B:g}x{D:g}_{tf:g}_{tw_out:g}_{tw_in:g}_{grade}{'_c' if key[-1] else ''}"
            fy_ref = STEEL_GRADES[grade]["fy_rt"] * fy_scale
            m.add_beam_section(box_beam_section(
                sname, B, D, tf, tw_out, tw_in, E_ref=29700.0, fy_ref=fy_ref,
                s_fold=s_fold, compact=bool(compact_boxes or force_compact),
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
        key = ("rect", round(b, 4), round(h, 4))
        if key not in sec_cache:
            sname = f"{tag}_{b:g}x{h:g}"
            m.add_beam_section(rect_beam_section(sname, b, h))
            sec_cache[key] = sname
        return sec_cache[key]

    # ------------------------------------------------------------------
    # 1. Create all column nodes across [fl_min .. fl_max] with `n_sub` subdivisions/storey
    # ------------------------------------------------------------------
    xyz_list: list[list[float]] = []
    col_nodes: dict[tuple[str, int], int] = {}
    sub_nodes: dict[tuple[str, int, int], int] = {}   # (cid, fl_low, sub_idx 0..n_sub)
    node_levels_s: list[int] = []
    node_ids_s: list[int] = []
    node_levels_m: list[int] = []
    node_ids_m: list[int] = []

    for fl in range(fl_min, fl_max + 1):
        z_fl = elevs[fl]["z_in"]
        for cid in col_ids:
            ci = cols[cid]
            nid = len(xyz_list)
            xyz_list.append([ci["x"], ci["y"], z_fl])
            col_nodes[(cid, fl)] = nid
            if fl > fl_min:
                node_ids_s.append(nid)
                node_levels_s.append(fl)
            if fl < fl_max:
                node_ids_m.append(nid)
                node_levels_m.append(fl)

    # Intermediate column subdivision nodes (k = 1 .. n_sub_fl - 1, supporting 4 el/storey in `crush_refine_band`!):
    def _nsub_for_storey(fl_low: int) -> int:
        if crush_refine_band is not None and crush_refine_band[0] <= fl_low < crush_refine_band[1]:
            return max(2 * n_sub, 4)
        return n_sub

    for fl_low in range(fl_min, fl_max):
        ns_fl = _nsub_for_storey(fl_low)
        if ns_fl > 1:
            z0 = elevs[fl_low]["z_in"]
            z1 = elevs[fl_low + 1]["z_in"]
            for sub_k in range(1, ns_fl):
                zk = z0 + (z1 - z0) * (sub_k / ns_fl)
                for cid in col_ids:
                    ci = cols[cid]
                    nid = len(xyz_list)
                    xyz_list.append([ci["x"], ci["y"], zk])
                    sub_nodes[(cid, fl_low, sub_k)] = nid

    # Optional breakable-band splice upper nodes & seated truss end nodes:
    sp_na, sp_nb, sp_kind, sp_e1, sp_e2 = [], [], [], [], []
    sp_kt, sp_kc, sp_kv, sp_ncap, sp_vcap, sp_wlat = [], [], [], [], [], []

    # Staggered 3-col x 3-storey splices inside `breakable_band` (except welded MERs 7, 41, 75, 108):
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
                    tcap = ps["splice_tcap_kip"] * splice_cap_scale
                    vcap = ps["splice_vcap_kip"] * splice_cap_scale
                else:
                    if (fl - 9) % 3 != (ci["station"] % 3) or fl < 9:
                        continue
                    tcap = 320.0 * splice_cap_scale
                    vcap = 220.0 * splice_cap_scale
                nid_bot = col_nodes[(cid, fl)]
                nid_top = len(xyz_list)
                xyz_list.append([ci["x"], ci["y"], z_fl])
                splice_top_override[(cid, fl)] = nid_top
                sp_na.append(nid_top)
                sp_nb.append(nid_bot)
                sp_kind.append(3)
                sp_e1.append([0.0, 0.0, 1.0])
                sp_e2.append([1.0, 0.0, 0.0])
                sp_kt.append(6000.0)
                sp_kc.append(25000.0)
                sp_kv.append(6000.0)
                sp_ncap.append(tcap)
                sp_vcap.append(vcap)
                sp_wlat.append(6.5)

    # Pre-plan outer floor truss lines (connecting odd perimeter columns to nearest outer core column):
    core_perim_list = [(cid, cols[cid]["x"], cols[cid]["y"]) for cid in col_ids if cols[cid]["zone"] == "core" and cols[cid]["is_core_perimeter"]]
    # Long-span series: 1 & 3 (North/South in WTC 1; West/East in WTC 2), idx = 11, 13, ..., 49 (20 lines x 2 = 40)
    # Short-span series: 2 & 4 (East/West in WTC 1; North/South in WTC 2), idx = 19, 21, ..., 41 (12 lines x 2 = 24)
    # Plus 8 corner two-way lines (idx = 7, 53 on all 4 faces): total = 72 symmetric truss lines/floor!
    truss_plan: list[tuple[str, str, bool]] = []   # (perim_cid, core_cid, is_long_span)
    for ser in (1, 2, 3, 4):
        is_long = ser in (1, 3)
        idxs = list(range(11, 50, 2)) if is_long else list(range(19, 42, 2))
        idxs = [7] + idxs + [53]
        for idx in idxs:
            pcid = f"{ser}{idx:02d}"
            ccid = _nearest_col((cols[pcid]["x"], cols[pcid]["y"]), core_perim_list)
            truss_plan.append((pcid, ccid, is_long))

    # Seated truss end nodes inside `breakable_band`:
    st_na, st_nb, st_kind, st_e1, st_e2 = [], [], [], [], []
    st_kt, st_kc, st_kv, st_gap, st_wax, st_wlat, st_ncap, st_vcap = [], [], [], [], [], [], [], []
    truss_end_nodes: dict[tuple[int, int], tuple[int, int]] = {}   # (fl, line_idx) -> (n_ext, n_int)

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
                dx, dy = xc - xp, yc - yp
                L_tr = math.hypot(dx, dy)
                ux, uy = dx / L_tr, dy / L_tr
                n_ext = len(xyz_list)
                xyz_list.append([xp, yp, z_fl])
                n_int = len(xyz_list)
                xyz_list.append([xc, yc, z_fl])
                truss_end_nodes[(fl, li)] = (n_ext, n_int)
                node_ids_s.extend([n_ext, n_int])
                node_levels_s.extend([fl, fl])

                c_ext = TOWER_CONNECTIONS["MER_WF_CONN" if is_wf else ("TRUSS_EXT_LONG" if is_long else "TRUSS_EXT_SHORT")]
                c_int = TOWER_CONNECTIONS["MER_WF_CONN" if is_wf else "TRUSS_CORE_SEAT"]
                # Exterior joint (pulling away from perimeter wall = +u along ux, uy; e2 = [-uy, ux, 0] -> e3 = +Z!):
                for nd_beam, nd_col, d_vec, cspec in (
                    (n_ext, col_nodes[(pcid, fl)], [ux, uy, 0.0], c_ext),
                    (n_int, col_nodes[(ccid, fl)], [-ux, -uy, 0.0], c_int),
                ):
                    e2_v = [-d_vec[1], d_vec[0], 0.0]
                    st_na.append(nd_beam)
                    st_nb.append(nd_col)
                    st_kind.append(cspec["kind"])
                    st_e1.append(d_vec)
                    st_e2.append(e2_v)
                    st_kt.append(cspec["kt"])
                    st_kc.append(cspec["kc"])
                    st_kv.append(cspec["kv"])
                    st_gap.append(cspec["gap_c"])
                    st_wax.append(cspec["walk_ax"])
                    st_wlat.append(cspec["walk_lat"])
                    st_ncap.append(cspec["ncap"] * seat_cap_scale)
                    st_vcap.append(cspec["vcap"] * seat_cap_scale)

    m.add_nodes(np.asarray(xyz_list, float))

    # ------------------------------------------------------------------
    # 2. Add 283 x (fl_max - fl_min) x n_sub Column Elements (grouped by (sec, grade) for fast vector assembly)
    # ------------------------------------------------------------------
    col_elems: dict[tuple[str, int], list[int]] = {}
    col_batches: dict[tuple[str, str, tuple[float, float, float]], list[tuple[str, int, int, int]]] = {}

    for fl_low in range(fl_min, fl_max):
        for cid in col_ids:
            ci = cols[cid]
            if ci["zone"] == "perimeter":
                ps = perimeter_column_spec(ci["col_index"], fl_low)
                sname = get_box_sec(ps["B"], ps["D"], ps["tf"], ps["tw_out"], ps["tw_in"], ps["grade"])
                gname = ps["grade"]
                # Orient strong axis e3 outward normal to wall face:
                face = ci["face"]
                up_v = {"east": (1.0, 0.0, 0.0), "west": (-1.0, 0.0, 0.0),
                        "north": (0.0, 1.0, 0.0), "south": (0.0, -1.0, 0.0)}[face]
            else:
                cs = core_column_spec(cid, fl_low, ci)
                gname = cs["grade"]
                if cs["kind"] == "box":
                    sname = get_box_sec(cs["B"], cs["D"], cs["tf"], cs["tw_out"], cs["tw_in"], gname)
                else:
                    sname = get_w_sec(cs["shape"])
                up_v = (1.0, 0.0, 0.0) if tower == 1 else (0.0, 1.0, 0.0)

            ns_fl = _nsub_for_storey(fl_low)
            n_bot = splice_top_override.get((cid, fl_low), col_nodes[(cid, fl_low)])
            n_top = col_nodes[(cid, fl_low + 1)]
            chain = [n_bot] + [sub_nodes[(cid, fl_low, k)] for k in range(1, ns_fl)] + [n_top]
            for s_i in range(ns_fl):
                col_batches.setdefault((sname, gname, up_v), []).append((cid, fl_low, chain[s_i], chain[s_i + 1]))

    for (sname, gname, up_v), items in col_batches.items():
        conn_arr = np.array([[it[2], it[3]] for it in items], np.int32)
        eids = m.add_beams(conn_arr, sname, gname, part="columns", up=up_v)
        for (cid, fl_low, _, _), eid in zip(items, eids):
            col_elems.setdefault((cid, fl_low), []).append(int(eid))

    # ------------------------------------------------------------------
    # 3. Add 52-in. Perimeter Spandrel Belts at Every Floor (`fl_min+1 .. fl_max`)
    #    Uses Timoshenko shear-equivalent depth `h_eff = 52 / sqrt(1 + Phi)` (`Phi = 12 E I / (kappa G A L_clear^2)`)
    #    with `b_eff = A / h_eff` so mass & axial belt area are 100 % exact while Vierendeel shear stiffness is physical.
    # ------------------------------------------------------------------
    perim_ring_ids = [f"{s}{i:02d}" for s in (1, 2, 3, 4) for i in range(1, 60)]
    spandrel_elems: dict[int, np.ndarray] = {}
    # Timoshenko shear factor (1 + Phi) combined with rigid 14-in. column panel-zone factor (40 / 26)^3 = 3.64
    # (`NCSTAR 1-2A §3.2.6` & `NCSTAR 1-6C §4.1` MPC184 rigid panel offset):
    phi_spand = 12.0 * 2.6 * (52.0**2 / 12.0) / ((5.0 / 6.0) * (26.0**2))
    rigid_panel_gain = (40.0 / 26.0) ** 3
    h_spand_eff = 52.0 * math.sqrt(rigid_panel_gain / (1.0 + phi_spand))
    for fl in range(fl_min + 1, fl_max + 1):
        ps_rep = perimeter_column_spec(30, min(fl, 110))
        b_spand_eff = (ps_rep["t_spandrel"] * 52.0) / h_spand_eff
        sp_sec = get_rect_sec("spandrel", b_spand_eff, h_spand_eff)
        sp_grade = ps_rep["grade"] if fl < 107 else "P50"
        n_ring = len(perim_ring_ids)
        conn_sp = np.array([
            [col_nodes[(perim_ring_ids[i], fl)], col_nodes[(perim_ring_ids[(i + 1) % n_ring], fl)]]
            for i in range(n_ring)
        ], np.int32)
        spandrel_elems[fl] = m.add_beams(conn_sp, sp_sec, sp_grade, part="spandrels")

    # ------------------------------------------------------------------
    # 4. Add Core Structural Grid Beams + Outer Composite Floor Trusses (`fl_min+1 .. fl_max`)
    # ------------------------------------------------------------------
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
            cB = _nearest_col((cols[cA]["x"], cols[cA]["y"]), cB_cands)
            core_grid_pairs.append((cA, cB))

    core_beam_sec = get_w_sec("W18X60")
    core_mer_sec = get_w_sec("W27X114")
    # Equivalent composite paired 29-in. Laclede truss + 6'-8" lightweight concrete slab section:
    # Steel chord area ~ 11.2 in^2, composite transformed Ix ~ 3,450 in^4 (long) / 2,400 in^4 (short):
    truss_long_sec = get_box_sec(8.0, 29.0, 0.25, 0.35, 0.35, "TR50", force_compact=True)
    truss_short_sec = get_box_sec(7.0, 26.0, 0.22, 0.30, 0.30, "TR50", force_compact=True)
    mer_floor_sec = get_w_sec("W24X94")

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

        # Tributary non-structural core slab + SDL + ll_fraction * LL + antenna mass distributed to the 47 core nodes:
        w_core_kip = AREA_CORE_FT2 * (finfo["dl_core_psf"] + ll_fraction * finfo["ll_core_psf"]) / 1000.0 + finfo["extra_core_kip"]
        m_per_core = (w_core_kip / G_IN_S2) / 47.0
        for cid in col_ids:
            if cols[cid]["zone"] == "core":
                extra_nodal_nodes.append(col_nodes[(cid, fl)])
                extra_nodal_masses.append(m_per_core)

        # Outer floor trusses + tributary outer floor slab + SDL + ll_fraction * LL + curtain wall cladding:
        if finfo["dl_outer_psf"] > 0.0:
            conn_long, conn_short = [], []
            tr_mass_nodes: list[int] = []
            for li, (pcid, ccid, is_long) in enumerate(truss_plan):
                if (fl, li) in truss_end_nodes:
                    nA, nB = truss_end_nodes[(fl, li)]
                else:
                    nA, nB = col_nodes[(pcid, fl)], col_nodes[(ccid, fl)]
                tr_mass_nodes.extend([nA, nB])
                if is_long:
                    conn_long.append([nA, nB])
                else:
                    conn_short.append([nA, nB])
            e_l = m.add_beams(np.array(conn_long, np.int32), mer_floor_sec if is_mer_or_wf else truss_long_sec, "TR50", part="floor_trusses")
            e_s = m.add_beams(np.array(conn_short, np.int32), mer_floor_sec if is_mer_or_wf else truss_short_sec, "TR50", part="floor_trusses")
            fl_eids.extend([e_l, e_s])

            w_out_kip = AREA_OUTER_FT2 * (finfo["dl_outer_psf"] + ll_fraction * finfo["ll_outer_psf"]) / 1000.0
            m_per_end = (w_out_kip / G_IN_S2) / len(tr_mass_nodes)
            extra_nodal_nodes.extend(tr_mass_nodes)
            extra_nodal_masses.extend([m_per_end] * len(tr_mass_nodes))

        # Curtain wall cladding (~15 psf around 828 ft perimeter) on perimeter column nodes:
        if fl >= 9:
            w_clad_kip = (4.0 * 207.17 * (finfo["dh_below_in"] / 12.0) * 15.0) / 1000.0
            m_clad = (w_clad_kip / G_IN_S2) / 236.0
            for cid in perim_ring_ids:
                extra_nodal_nodes.append(col_nodes[(cid, fl)])
                extra_nodal_masses.append(m_clad)

        floor_elems[fl] = np.concatenate(fl_eids)

    # ------------------------------------------------------------------
    # 5. Add Explicit Outrigger Hat Truss (`Floors 107..110`, 16 Outriggers `A..P` + Core Bracing)
    # ------------------------------------------------------------------
    hat_list = []
    if fl_min <= 107 and fl_max >= 110:
        hat_long_sec = get_box_sec(18.0, 30.0, 1.0, 1.0, 1.0, "TR50", force_compact=True)
        hat_short_sec = get_box_sec(18.0, 26.0, 0.875, 0.875, 0.875, "TR50", force_compact=True)
        hat_core_diag = get_w_sec("W14X211")
        # 4 outriggers per perimeter face (16 total = A..P) from core top (Fl 110) down to perimeter Fl 108,
        # plus lower chords at Fl 108 and upper chords at Fl 110:
        for ser in (1, 2, 3, 4):
            is_long = ser in (1, 3)
            hsec = hat_long_sec if is_long else hat_short_sec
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
        # Diagonal K/X bracing in core across Fl 107-110:
        core_braces = []
        for fl_h in (107, 108, 109):
            for a, b in core_grid_pairs[::2]:
                core_braces.append([col_nodes[(a, fl_h)], col_nodes[(b, fl_h + 1)]])
        hat_list.append(m.add_beams(np.array(core_braces, np.int32), hat_core_diag, "TR50", part="hat_truss"))
    hat_elems = np.concatenate(hat_list) if hat_list else np.zeros(0, np.int32)

    # ------------------------------------------------------------------
    # 6. Base Fixity, Non-Structural Masses, Finalize, Breakable Joints & Multi-Storey TowerContact
    # ------------------------------------------------------------------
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

    lim = ECRL_HALF + footprint_margin_in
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
    roof_fl = fl_max
    roof_corners = [col_nodes[(c, roof_fl)] for c in ("101", "201", "301", "401")]
    fl110_nds = [col_nodes[(c, top_fl)] for c in ("101", "130", "201", "230", "301", "330", "401", "430", "501", "1008")]
    elem_mid_z = 0.5 * (m.x0[m.bconn[:, 0], 2] + m.x0[m.bconn[:, 1], 2])

    return TowerAssembly(
        tower=tower, model=m, elevs=elevs, cols=cols, fl_min=fl_min, fl_max=fl_max, n_sub=n_sub,
        col_nodes=col_nodes, col_elems=col_elems, spandrel_elems=spandrel_elems,
        floor_elems=floor_elems, hat_elems=hat_elems, seat_joints=seat_js, splice_joints=splice_js,
        tower_contact=tc, f_gravity=f_grav, roof_corner_nodes=roof_corners, fl110_nodes=fl110_nds,
        elem_mid_z=elem_mid_z,
    )


def save_tower_checkpoint(ta: TowerAssembly, path: Path) -> None:
    """Save settled 3D tower mechanical state to compressed `.npz` so runs start at settled equilibrium."""
    m = ta.model
    kw = dict(
        x=m.x, Rnode=m.Rnode, v=m.v, w=m.w,
        b_plastic=m.b_plastic, bel=m.bel, bq=m.bq, bsig=m.bsig, bepsp=m.bepsp, bm1=m.bm1, bdiag=m.bdiag,
        bfac=m.bfac, bfac_prev=m.bfac_prev, energy=m.energy, kinout=m.kinout, w_ext=np.array([m.w_ext]),
    )
    if ta.seat_joints is not None:
        kw["seat_state"] = ta.seat_joints.state
        kw["seat_jq"] = ta.seat_joints.jq
        kw["seat_fsv"] = ta.seat_joints.fsv
    if ta.splice_joints is not None:
        kw["splice_state"] = ta.splice_joints.state
        kw["splice_jq"] = ta.splice_joints.jq
        kw["splice_fsv"] = ta.splice_joints.fsv
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **kw)


def load_tower_checkpoint(ta: TowerAssembly, path: Path) -> None:
    """Restore settled 3D tower state from `.npz` and reset clock `t = 0.0` for dynamic trigger start."""
    m = ta.model
    d = np.load(path)
    m.x[:] = d["x"]
    m.Rnode[:] = d["Rnode"]
    m.v.fill(0.0)
    m.w.fill(0.0)
    m.b_plastic[:] = d["b_plastic"]
    m.bel[:] = d["bel"]
    m.bq[:] = d["bq"]
    m.bsig[:] = d["bsig"]
    m.bepsp[:] = d["bepsp"]
    m.bm1[:] = d["bm1"]
    m.bdiag[:] = d["bdiag"]
    m.bfac[:] = d["bfac"]
    m.bfac_prev[:] = d["bfac_prev"]
    # Keep settled elastic strain energy as baseline w_ext = IE_settled so post-trigger energy ledger starts exact:
    ie0 = float(d["energy"][0] + d["energy"][1])
    j0 = 0.0
    if ta.seat_joints is not None and "seat_state" in d:
        ta.seat_joints.state[:] = d["seat_state"]
        ta.seat_joints.jq[:] = d["seat_jq"]
        ta.seat_joints.fsv[:] = d["seat_fsv"]
        j0 += ta.seat_joints.internal_work()
    if ta.splice_joints is not None and "splice_state" in d:
        ta.splice_joints.state[:] = d["splice_state"]
        ta.splice_joints.jq[:] = d["splice_jq"]
        ta.splice_joints.fsv[:] = d["splice_fsv"]
        j0 += ta.splice_joints.internal_work()
    m.energy[:] = [ie0, 0.0, float(d["energy"][2]), 0.0]
    m.kinout[:] = [0.0, 0.0, ie0 + j0]
    m.w_ext = ie0 + j0
    m.ke0 = 0.0
    m.t = 0.0
    m.cycle = 0
    m._prepared = False


def apply_impact_damage(ta: TowerAssembly, case_name: str, bfac_target: float = 0.0) -> list[int]:
    """Apply an `NCSTAR 1-2B` / `1-6` aircraft impact column severance map (`W1_caseA`, `W1_nist`, `W2_caseC`, `W2_nist`)."""
    spec = IMPACT_DAMAGE_CASES[case_name]
    if spec["tower"] != ta.tower:
        raise ValueError(f"Damage case {case_name} is for WTC {spec['tower']}, got WTC {ta.tower}")
    removed: list[int] = []
    f0, f1 = spec["perim_fl_range"]
    for cid in spec["severed_perim"]:
        for fl_low in range(max(f0, ta.fl_min), min(f1, ta.fl_max)):
            for eid in ta.col_elems.get((cid, fl_low), ()):
                ta.model.bfac[eid] = bfac_target
                removed.append(eid)
    for cid, (c0, c1) in spec["severed_core"].items():
        for fl_low in range(max(c0, ta.fl_min), min(c1, ta.fl_max)):
            for eid in ta.col_elems.get((cid, fl_low), ()):
                ta.model.bfac[eid] = bfac_target
                removed.append(eid)
    return removed


def apply_column_gap(ta: TowerAssembly, col_ids: list[str], fl_range: tuple[int, int], bfac_target: float = 0.0) -> list[int]:
    """Sever an arbitrary set of columns across `[fl_range[0], fl_range[1])` for `G1`-`G4` ambient survival/collapse sweeps."""
    removed: list[int] = []
    for cid in col_ids:
        for fl_low in range(max(fl_range[0], ta.fl_min), min(fl_range[1], ta.fl_max)):
            for eid in ta.col_elems.get((cid, fl_low), ()):
                ta.model.bfac[eid] = bfac_target
                removed.append(eid)
    return removed


def floor_axial_reaction(ta: TowerAssembly, fl_low: int) -> dict[str, float]:
    """Return total, perimeter, and core compressive force (kip) in storey `[fl_low, fl_low+1]` after step()."""
    p_perim = 0.0
    p_core = 0.0
    for cid, ci in ta.cols.items():
        eids = ta.col_elems.get((cid, fl_low))
        if not eids:
            continue
        # bdiag[:, 0] is axial tension Nax (+ = tension, - = compression):
        n_comp = float(-ta.model.bdiag[eids[0], 0])
        if ci["zone"] == "perimeter":
            p_perim += n_comp
        else:
            p_core += n_comp
    tot = p_perim + p_core
    return dict(
        total_kip=round(tot, 1),
        perim_kip=round(p_perim, 1),
        core_kip=round(p_core, 1),
        perim_pct=round(100.0 * p_perim / max(abs(tot), 1e-9), 2),
        core_pct=round(100.0 * p_core / max(abs(tot), 1e-9), 2),
    )


@dataclass
class JoltAndPropagationAudit:
    """1,000 Hz raw & 30 fps camera-sampled roofline kinematics, tilt, crush-up/down, and 4-class outcome classifier."""
    z_init_plane: float
    t_1khz: list[float] = field(default_factory=list)
    z110_in: list[float] = field(default_factory=list)
    vz110_in_s: list[float] = field(default_factory=list)
    tilt_east_deg: list[float] = field(default_factory=list)
    tilt_south_deg: list[float] = field(default_factory=list)
    shed_mass_frac: list[float] = field(default_factory=list)
    contact_fz_kip: list[float] = field(default_factory=list)
    _last_sample_t: float = -1.0

    def record(self, ta: TowerAssembly) -> None:
        m = ta.model
        if self._last_sample_t >= 0.0 and (m.t - self._last_sample_t) < 0.999e-3:
            return
        self._last_sample_t = m.t
        nds = ta.fl110_nodes
        self.t_1khz.append(float(m.t))
        self.z110_in.append(float(m.x[nds, 2].mean()))
        self.vz110_in_s.append(float(m.v[nds, 2].mean()))

        # Rigid-body least-squares tilt angles of top roof corners:
        rc = ta.roof_corner_nodes
        dx0 = m.x0[rc] - m.x0[rc].mean(axis=0)
        dz = (m.x[rc, 2] - m.x0[rc, 2])
        # East tilt (+X drops -> dz/dx < 0 -> theta_east = atan(-slope_x)):
        sx = float((dx0[:, 0] * dz).sum() / max((dx0[:, 0] ** 2).sum(), 1.0))
        sy = float((dx0[:, 1] * dz).sum() / max((dx0[:, 1] ** 2).sum(), 1.0))
        self.tilt_east_deg.append(math.degrees(math.atan(-sx)))
        self.tilt_south_deg.append(math.degrees(math.atan(+sy)))

        tot_m = max(float(m.mass_phys.sum()), 1e-12)
        self.shed_mass_frac.append(float(ta.tower_contact.out[6]) / tot_m)
        self.contact_fz_kip.append(float(ta.tower_contact.out[2]))

    def summary(self, ta: TowerAssembly) -> dict:
        t = np.asarray(self.t_1khz, float)
        z = np.asarray(self.z110_in, float)
        vz = np.asarray(self.vz110_in_s, float)
        if len(t) < 4:
            return dict(outcome="INCOMPLETE")

        # 1,000 Hz raw acceleration (g, positive downward):
        az_raw_g = -np.gradient(vz, t) / G_IN_S2
        # 30 fps camera-sampled central second difference of z(t):
        dt_cam = 1.0 / 30.0
        t_cam = np.arange(t[0], t[-1] + 1e-9, dt_cam)
        if len(t_cam) >= 3:
            z_cam = np.interp(t_cam, t, z)
            az_30fps_g = -np.gradient(np.gradient(z_cam, dt_cam), dt_cam) / G_IN_S2
            min_net_30fps_g = float(az_30fps_g.min())     # < 0 means net upward deceleration ("jolt"!)
            mean_30fps_g = float(az_30fps_g.mean())
        else:
            min_net_30fps_g = float(az_raw_g.min())
            mean_30fps_g = float(az_raw_g.mean())

        drop_ft = float((z[0] - z[-1]) / 12.0)
        total_h_ft = float((ta.elevs[ta.fl_max]["z_in"] - ta.elevs[ta.fl_min]["z_in"]) / 12.0)
        max_tilt = float(max(np.max(np.abs(self.tilt_east_deg)), np.max(np.abs(self.tilt_south_deg))))
        shed_frac = float(self.shed_mass_frac[-1])
        ke_over_ie = float(ta.model.kinout[0] / max(ta.model.energy[0], 1e-9))

        # Crush-up vs crush-down element plastic strain proxy above/below `z_init_plane`:
        above = ta.elem_mid_z >= self.z_init_plane
        ep_max = ta.model.bdiag[:, 5]
        w_up = float(ep_max[above].sum())
        w_down = float(ep_max[~above].sum())

        # Pre-registered 4-class outcome classification (docs/wtc12_preregistration.md §2.1):
        if drop_ft >= 0.85 * total_h_ft:
            outcome = "TOTAL"
        elif max_tilt >= 35.0 and shed_frac >= 0.15:
            outcome = "TOPPLE_SHED"
        elif abs(float(vz[-1])) < 6.0 and ke_over_ie < 0.02 and drop_ft < 0.50 * total_h_ft:
            outcome = "ARRESTED_CRUSH"
        else:
            outcome = "INCOMPLETE"

        return dict(
            outcome=outcome,
            drop_ft=round(drop_ft, 2),
            max_tilt_deg=round(max_tilt, 2),
            shed_mass_fraction=round(shed_frac, 4),
            min_raw_1khz_downward_accel_g=round(float(az_raw_g.min()), 3),
            min_camera_30fps_downward_accel_g=round(min_net_30fps_g, 3),
            mean_camera_30fps_downward_accel_g=round(mean_30fps_g, 3),
            jolt_visible_at_30fps=bool(min_net_30fps_g < -0.10),   # upward decel > 0.1 g visible on 30 fps camera
            crush_up_over_down_ratio=round(w_up / max(w_down, 1e-9), 3),
            energy_rel_error=round(float(ta.model.energy_summary()["rel_error"]), 6),
        )

