"""Steps 6 & 7: Pre-registered WTC 1 & WTC 2 3D propagation, pilot verification, ambient gap threshold,
and sensitivity matrix runner (`docs/wtc12_preregistration.md` §§ 2-7).

Executes with parallel single-thread workers (`OMP_NUM_THREADS=1` per worker for near-linear 4-core scaling)
starting from settled 110-storey `.npz` checkpoints (`wtc1_settled.npz`, `wtc2_settled.npz`, or settling on-the-fly
when `ll_fraction` or `crush_refine_band` changes mesh/mass):
  - Pilot & verification checks: `W1_nist`, `W2_nist`, `W1_nist_repeat` (exact repeatability),
    `W1_nist_mesh4` & `W2_nist_mesh4` (`4 el/storey` crush-zone mesh refinement across `+/- 10` storeys);
  - Primary impact+fire cases: `W1_nist` (Case B), `W1_caseA` (Case A), `W2_nist` (Case D), `W2_caseC` (Case C);
  - Ambient `20 C` storey-gap & partial-section sweeps: `W1_gap1..4`, `W2_gap1..4`, plus `50%` & `75%` asymmetric cuts;
  - One-at-a-time parameter sweeps `P1`-`P8` on `W1_nist` and `W2_nist` (plus `W1_gap1` on `P2`) and combined
    arrest-favouring / collapse-favouring bounds.

Writes per-run JSON diagnostics to `results/wtc12/runs/<run_id>.json`, compact 3D viewer keyframes to
`reports/forensic/viewer/wtc12_data/<run_id>.json`, and aggregate tables/verdicts to
`results/wtc12/matrix_summary.{json,md}`.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc12.data import ECRL_HALF, IMPACT_DAMAGE_CASES
from wtc12.tower_model import (
    G_IN_S2,
    TowerAssembly,
    apply_column_gap,
    apply_impact_damage,
    build_tower_model,
    floor_axial_reaction,
    load_tower_checkpoint,
)

OUT_DIR = ROOT / "results" / "wtc12"
RUNS_DIR = OUT_DIR / "runs"
VIEWER_DIR = ROOT / "reports" / "forensic" / "viewer" / "wtc12_data"


def _settle_in_place(ta: TowerAssembly) -> None:
    m = ta.model
    m.damping = 9.0
    m.run(1.50, lam=lambda t: 0.5 * (1.0 - math.cos(math.pi * min(1.0, t / 0.55))))
    m.damping = 3.5
    m.run(2.20, lam=lambda _t: 1.0)
    # Reset clock while keeping settled strain energy ledger exact:
    ie0 = float(m.energy[0] + m.energy[1])
    j0 = (ta.seat_joints.internal_work() if ta.seat_joints else 0.0) + (ta.splice_joints.internal_work() if ta.splice_joints else 0.0)
    m.v.fill(0.0)
    m.w.fill(0.0)
    m.energy[:] = [ie0, 0.0, float(m.energy[2]), 0.0]
    m.kinout[:] = [0.0, 0.0, ie0 + j0]
    m.w_ext = ie0 + j0
    m.ke0 = 0.0
    m.t = 0.0
    m.cycle = 0
    m._prepared = False


def _configure_fire_and_pullin(ta: TowerAssembly, case_name: str, T_fire: float) -> np.ndarray:
    """Assign `tgroup = 1` (`T_fire`) to fire-zone columns, trusses & seats, detach pulled-in fire-zone seats,
    and return an optional transient inward pull-in perturbation vector `f_pull` (`(nn, 3)` kip) over `0..0.15 s`."""
    spec = IMPACT_DAMAGE_CASES[case_name]
    f_lo, f_hi = spec["fire_floors"]
    rel_face = spec["fire_release_face"]   # "south" on WTC 1, "east" on WTC 2
    m = ta.model
    # Zero thermal expansion so T_fire models pre-collapse E(T) & Fy(T) degradation without 50 ms thermal jacking:
    m.m_eth.fill(0.0)

    # Tag columns & floor trusses in [f_lo, f_hi] as tgroup = 1 (fire zone):
    for (cid, fl_low), eids in ta.col_elems.items():
        if f_lo <= fl_low <= f_hi:
            ci = ta.cols[cid]
            # In WTC 1 (102 min), fire spread across South, East, West & Core of Fl 93-98;
            # In WTC 2 (56 min), fire concentrated in East, South, NE & SE/East Core of Fl 78-83:
            in_fire = True
            if ta.tower == 2 and ci["zone"] == "perimeter" and ci["face"] == "west":
                in_fire = False
            if ta.tower == 2 and ci["zone"] == "core" and ci["x"] < -250.0:
                in_fire = False
            if in_fire:
                for eid in eids:
                    m.btg[eid] = 1

    for fl in range(f_lo, f_hi + 1):
        if fl in ta.floor_elems:
            m.btg[ta.floor_elems[fl]] = 1

    # Tag seats in fire zone as tgroup = 1, and detach pulled-in exterior/core seats on `rel_face` (`NCSTAR 1-6v2` Ch. 8):
    f_pull = np.zeros((m.nn, 3), float)
    z_lo = ta.elevs[f_lo]["z_in"] - 10.0
    z_hi = ta.elevs[f_hi]["z_in"] + 10.0

    if ta.seat_joints is not None:
        js = ta.seat_joints
        z_j = m.x0[js.nb, 2]
        x_j = m.x0[js.nb, 0]
        y_j = m.x0[js.nb, 1]
        in_band = (z_j >= z_lo) & (z_j <= z_hi)
        js.tgroup[in_band] = 1
        if T_fire >= 450.0:
            if rel_face == "south":
                pulled = in_band & (y_j < -200.0)
            else:
                pulled = in_band & (x_j > +200.0)
            js.state[pulled] = 2   # Walked-off / sheared truss seats at collapse initiation (`NCSTAR 1-6v2` Figs. 8-20, 8-35)

    if ta.splice_joints is not None:
        sp = ta.splice_joints
        z_sp = m.x0[sp.nb, 2]
        sp.tgroup[(z_sp >= z_lo) & (z_sp <= z_hi)] = 1

    # Apply NIST's inward sagging-floor pull-in force (~15 kip/col inward on bowed wall `Cols x05..x55`) if T_fire >= 450 C:
    if T_fire >= 450.0:
        for cid, ci in ta.cols.items():
            if ci["zone"] == "perimeter" and ci["face"] == rel_face and 5 <= ci["col_index"] <= 55:
                for fl in range(f_lo + 1, f_hi):
                    nd = ta.col_nodes[(cid, fl)]
                    if rel_face == "south":
                        f_pull[nd, 1] = +18.0   # inward (+Y North) on bowed South wall of WTC 1
                    elif rel_face == "east":
                        f_pull[nd, 0] = -18.0   # inward (-X West) on bowed East wall of WTC 2
    return f_pull


def _impose_initial_upper_tilt(ta: TowerAssembly, fl_piv: int, deg_east: float, deg_south: float) -> np.ndarray:
    """Impose an initial rigid-body rotation `(deg_east, deg_south)` on nodes above `fl_piv` (`P8` sweep),
    rotating nodal triads `Rnode` orthogonally and cleanly detaching straddling elements/joints so zero
    artificial step-0 strain energy is injected."""
    if abs(deg_east) < 1e-6 and abs(deg_south) < 1e-6:
        return np.zeros(0, np.int32)
    m = ta.model
    z_piv = ta.elevs[fl_piv]["z_in"]
    in_above = m.x0[:, 2] > (z_piv + 1.0)
    above = np.nonzero(in_above)[0]
    rx = math.radians(deg_south)    # rotation about +X tilts top toward -Y (South)
    ry = math.radians(deg_east)     # rotation about +Y tilts top toward +X (East)
    cx, sx = math.cos(rx), math.sin(rx)
    cy, sy = math.cos(ry), math.sin(ry)
    Rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]], float)
    Ry = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]], float)
    R = Ry @ Rx
    piv = np.array([0.0, 0.0, z_piv], float)
    m.x[above] = piv + (m.x[above] - piv) @ R.T
    Rn = m.Rnode.reshape(m.nn, 3, 3)
    Rn[above] = np.einsum("ij,njk->nik", R, Rn[above])
    m.Rnode[:] = Rn.reshape(m.nn, 9)

    strad = np.nonzero(in_above[m.bconn[:, 0]] != in_above[m.bconn[:, 1]])[0].astype(np.int32)
    if len(strad):
        m.bfac[strad] = 0.0
        m.bfac_prev[strad] = 0.0
    for js in m.joint_sets:
        a_up = in_above[js.na]
        b_up = np.where(js.nb >= 0, in_above[np.maximum(js.nb, 0)], False)
        js.state[a_up != b_up] = 2
    return strad


def execute_single_run(spec: dict) -> dict:
    """Run one pre-registered WTC 1 or WTC 2 scenario to completion (`<= 25 s`) and save full audit & viewer frames."""
    run_id = spec["id"]
    out_json = RUNS_DIR / f"{run_id}.json"
    if spec.get("resume", True) and out_json.exists():
        return json.loads(out_json.read_text())

    t_wall0 = time.perf_counter()
    tw = int(spec["tower"])
    n_threads = int(spec.get("threads", 1))

    brk_band = (89, 101) if tw == 1 else (74, 86)
    ll_frac = float(spec.get("ll_fraction", 0.25))
    refine_band = spec.get("crush_refine_band", None)
    if refine_band is not None:
        refine_band = tuple(refine_band)

    ta = build_tower_model(
        tower=tw,
        n_sub=2,
        fl_range=(1, 111),
        breakable_band=brk_band,
        crush_refine_band=refine_band,
        ll_fraction=ll_frac,
        s_fold=float(spec.get("s_fold", 1.0)),
        compact_boxes=bool(spec.get("compact_boxes", False)),
        seat_cap_scale=float(spec.get("seat_cap_scale", 1.0)),
        splice_cap_scale=float(spec.get("splice_cap_scale", 1.0)),
        footprint_margin_in=float(spec.get("footprint_margin_in", 24.0)),
        dt_min=2.6e-4 if refine_band is None else 1.7e-4,
    )
    m = ta.model
    m.lib.set_threads(n_threads)

    ckpt_path = OUT_DIR / f"wtc{tw}_settled.npz"
    if ckpt_path.exists() and abs(ll_frac - 0.25) < 1e-9 and refine_band is None:
        load_tower_checkpoint(ta, ckpt_path)
    else:
        _settle_in_place(ta)

    f_base = 93 if tw == 1 else 77
    f_top_init = 98 if tw == 1 else 83
    z_fbase = ta.elevs[f_base]["z_in"]
    z_ftop = ta.elevs[f_top_init]["z_in"]

    # Record pre-trigger static column gravity immediately below `f_base` (`f_base - 1`):
    p_static_below = floor_axial_reaction(ta, f_base - 1)["total_kip"]
    z110_settled = float(m.x[ta.fl110_nodes, 2].mean())

    # Configure trigger (`impact_case` vs `gap`):
    trig_kind = spec["trigger"]
    t_ramp = 0.05
    removed_eids: list[int] = []
    f_pull = np.zeros((m.nn, 3), float)
    T_fire = float(spec.get("T_fire", 20.0))

    if trig_kind in IMPACT_DAMAGE_CASES:
        # Remove impact-severed columns + destroyed impact-zone floor trusses:
        removed_eids = apply_impact_damage(ta, trig_kind, bfac_target=1.0)   # ramped 1 -> 0 over t_ramp below!
        dspec = IMPACT_DAMAGE_CASES[trig_kind]
        ff0, ff1 = dspec["perim_fl_range"]
        # Destroyed floor bays in direct aircraft debris path (North half in WTC 1; South/SE half in WTC 2):
        for fl_d in range(ff0, ff1):
            if fl_d in ta.floor_elems:
                feids = ta.floor_elems[fl_d]
                mid_xy = 0.5 * (m.x0[m.bconn[feids, 0], :2] + m.x0[m.bconn[feids, 1], :2])
                hit = (mid_xy[:, 1] > 150.0) if tw == 1 else (mid_xy[:, 1] < -150.0)
                removed_eids.extend(int(e) for e in feids[hit])
        f_pull = _configure_fire_and_pullin(ta, trig_kind, T_fire=T_fire)
    elif trig_kind == "gap":
        n_gap = int(spec["gap_storeys"])
        frac_cols = float(spec.get("gap_col_fraction", 1.0))
        all_cids = list(ta.cols.keys())
        if frac_cols < 0.999:
            # Sort columns from South-to-North (WTC 1) or SE-to-NW (WTC 2) for asymmetric partial-section loss:
            if tw == 1:
                all_cids.sort(key=lambda c: ta.cols[c]["y"])
            else:
                all_cids.sort(key=lambda c: -ta.cols[c]["x"] + ta.cols[c]["y"])
            n_cut = max(1, int(round(frac_cols * len(all_cids))))
            cut_cids = all_cids[:n_cut]
        else:
            cut_cids = all_cids
        fl_gap_hi = 98 if tw == 1 else 83
        fl_gap_lo = fl_gap_hi - n_gap
        removed_eids = apply_column_gap(ta, cut_cids, (fl_gap_lo, fl_gap_hi), bfac_target=1.0)
        if frac_cols >= 0.999:
            # Also release spandrels/seats inside completely removed gap storeys:
            for fl_g in range(fl_gap_lo + 1, fl_gap_hi):
                if fl_g in ta.spandrel_elems:
                    removed_eids.extend(int(e) for e in ta.spandrel_elems[fl_g])
    else:
        raise ValueError(f"Unknown trigger: {trig_kind}")

    rem_arr = np.unique(np.asarray(removed_eids, np.int32))

    if "pre_tilt_deg" in spec and spec["pre_tilt_deg"] is not None:
        de, ds = spec["pre_tilt_deg"]
        strad = _impose_initial_upper_tilt(ta, f_top_init - 2, float(de), float(ds))
        if len(strad):
            rem_arr = np.setdiff1d(rem_arr, strad)

    # Mass-proportional collapse damping: baseline 0.5% critical at f_1 ~ 0.09 Hz -> c = 2 * zeta * (2*pi*0.09)
    zeta_damp = float(spec.get("zeta_damping", 0.005))
    m.damping = 2.0 * zeta_damp * (2.0 * math.pi * 0.090)

    # Precompute floor node index arrays for ultra-fast O(1) storey-height & upper-CG monitoring:
    col_ids_all = list(ta.cols.keys())
    fl_node_mat = np.array([[ta.col_nodes[(c, fl)] for c in col_ids_all] for fl in range(1, 112)], np.int32)  # (111, 283)
    dh0_storeys = np.array([ta.elevs[fl + 1]["z_in"] - ta.elevs[fl]["z_in"] for fl in range(1, 111)], float)   # (110,)
    z15_0 = ta.elevs[15]["z_in"]
    z50_0 = ta.elevs[50]["z_in"]
    fl50_nodes = fl_node_mat[49]
    lower50_nodes = np.nonzero(m.x0[:, 2] <= z50_0 + 1.0)[0]
    upper_mask = m.x0[:, 2] >= z_ftop
    upper_nodes = np.nonzero(upper_mask)[0]
    upper_m = m.mass_phys[upper_nodes]
    upper_mtot = max(float(upper_m.sum()), 1e-12)
    total_mass = float(m.mass_phys.sum())

    # Viewer export node subset: 12 perimeter ring columns + 4 core corners across 29 representative floors (~464 nodes)
    view_fls = sorted(set([1, 5, 9, 15, 20, 25, 30, 35, 41, 45, 50, 55, 60, 65, 70, 74, 77, 80, 83, 86, 90, 93, 96, 98, 101, 105, 108, 110, 111]))
    view_cids = ["101", "120", "140", "201", "220", "240", "301", "320", "340", "401", "420", "440", "501", "508", "1001", "1008"]
    view_nodes = np.array([ta.col_nodes[(c, fl)] for fl in view_fls for c in view_cids], np.int32)
    save_viewer = bool(spec.get("save_viewer", False))
    viewer_frames: list[dict] = []

    m._prepare()
    # Set fire temperature group 1 immediately with Tprev = Tnow so no spurious thermal strain step occurs:
    if len(m.Tnow) > 1:
        m.Tnow[0] = 20.0
        m.Tnow[1] = T_fire
        m.Tprev[:] = m.Tnow

    has_pull = bool(np.any(f_pull != 0.0))
    f_base_grav = ta.f_gravity.copy()

    # Event timestamps (None until triggered):
    events: dict[str, float | None] = {k: None for k in ("E1", "E2", "E3", "E4", "E5", "E6")}
    t_1khz: list[float] = []
    z110_1khz: list[float] = []
    vz110_1khz: list[float] = []
    tilt_e_hist: list[float] = []
    tilt_s_hist: list[float] = []
    cg_xy_hist: list[tuple[float, float]] = []
    nup_hist: list[int] = []
    ndown_hist: list[int] = []
    shed_frac_hist: list[float] = []
    rubble_frac_hist: list[float] = []
    fl50_z_hist: list[float] = []
    max_energy_err = 0.0

    t_cap = float(spec.get("t_cap", 25.0))
    t_stop_at: float | None = None
    outcome_latched: str | None = None
    arrest_window_start: float | None = None
    topple_window_start: float | None = None
    next_1khz = 0.0
    next_20hz = 0.0
    next_view_t = 0.0
    next_prog_t = 2.0

    # Elements in storey `[f_base - 1, f_base]` for E2 axial force check:
    eids_below_base = np.array([ta.col_elems[(c, f_base - 1)][0] for c in col_ids_all], np.int32)

    while m.t < t_cap:
        t_cur = m.t
        # Smooth 0.05 s ramp of severed elements (1 -> 0) and optional 0.15 s pull-in decay:
        if t_cur <= t_ramp + m.dt and len(rem_arr):
            fac_rem = max(0.0, 0.5 * (1.0 + math.cos(math.pi * min(1.0, t_cur / t_ramp))))
            m.bfac[rem_arr] = fac_rem
        elif len(rem_arr) and m.bfac[rem_arr[0]] != 0.0:
            m.bfac[rem_arr] = 0.0

        if has_pull:
            if t_cur <= 0.25:
                w_p = math.sin(math.pi * min(1.0, t_cur / 0.25))
                m.fpat[:, :3] = f_base_grav + w_p * f_pull
            else:
                m.fpat[:, :3] = f_base_grav
                has_pull = False

        m.step(1.0)

        # 1,000 Hz roofline audit (`Audit A`):
        if m.t >= next_1khz - 1e-9:
            next_1khz += 1.0e-3
            z110 = float(m.x[ta.fl110_nodes, 2].mean())
            vz110 = float(m.v[ta.fl110_nodes, 2].mean())
            t_1khz.append(round(float(m.t), 5))
            z110_1khz.append(round(z110, 4))
            vz110_1khz.append(round(vz110, 4))

            if events["E1"] is None and (z110_settled - z110) > 72.0:
                events["E1"] = round(float(m.t), 4)

            if events["E2"] is None:
                p_dyn = float(-m.bdiag[eids_below_base, 0].sum())
                if p_dyn > 1.25 * p_static_below or (ta.tower_contact.out[5] > 0 and (z110_settled - z110) > 12.0):
                    events["E2"] = round(float(m.t), 4)

        # 20 Hz full-tower structural & event audit (`Audits B, C, D` + `E3..E6` + stopping criteria):
        if m.t >= next_20hz - 1e-9:
            next_20hz += 0.05
            z_fl_mean = m.x[fl_node_mat, 2].mean(axis=1)   # (111,) mean floor z for Fl 1..111
            dh_cur = z_fl_mean[1:] - z_fl_mean[:-1]        # (110,) current storey heights for [1..2] .. [110..111]
            crushed = dh_cur < (0.5 * dh0_storeys)

            # Lower intact storeys: Fl 1 .. f_base-1 -> indices 0 .. f_base-2
            n_down = int(crushed[: f_base - 1].sum())
            # Upper block storeys: Fl f_top_init .. 110 -> indices f_top_init-1 .. 109
            n_up = int(crushed[f_top_init - 1 :].sum())
            nup_hist.append(n_up)
            ndown_hist.append(n_down)

            if events["E3"] is None and n_down >= 3:
                events["E3"] = round(float(m.t), 4)
            if events["E4"] is None and n_up >= 2:
                events["E4"] = round(float(m.t), 4)

            # Rigid-body tilt of upper roofline corners + upper block horizontal CG:
            rc = ta.roof_corner_nodes
            dx0 = m.x0[rc] - m.x0[rc].mean(axis=0)
            dz_rc = m.x[rc, 2] - m.x0[rc, 2]
            sx = float((dx0[:, 0] * dz_rc).sum() / max((dx0[:, 0] ** 2).sum(), 1.0))
            sy = float((dx0[:, 1] * dz_rc).sum() / max((dx0[:, 1] ** 2).sum(), 1.0))
            th_e = math.degrees(math.atan(-sx))
            th_s = math.degrees(math.atan(+sy))
            th_tot = math.hypot(th_e, th_s)
            tilt_e_hist.append(round(th_e, 3))
            tilt_s_hist.append(round(th_s, 3))

            cg_x = float((upper_m * m.x[upper_nodes, 0]).sum() / upper_mtot)
            cg_y = float((upper_m * m.x[upper_nodes, 1]).sum() / upper_mtot)
            cg_xy_hist.append((round(cg_x, 2), round(cg_y, 2)))

            # Mass ledger (Audit D): overboard shed vs confined moving rubble vs intact standing
            m_shed = float(ta.tower_contact.out[6])
            in_foot = (np.abs(m.x[:, 0]) <= ECRL_HALF + float(spec.get("footprint_margin_in", 24.0))) & (
                np.abs(m.x[:, 1]) <= ECRL_HALF + float(spec.get("footprint_margin_in", 24.0))
            )
            dropped_node = (m.x0[:, 2] - m.x[:, 2]) > 36.0
            m_rubble = float(m.mass_phys[in_foot & dropped_node].sum())
            shed_frac = m_shed / total_mass
            rub_frac = m_rubble / total_mass
            shed_frac_hist.append(round(shed_frac, 4))
            rubble_frac_hist.append(round(rub_frac, 4))

            # Check E5 (Lateral topple / shed) and E6 (Total collapse):
            z50_standing = float((m.x[fl50_nodes, 2] > 0.5 * z50_0).mean())
            fl50_z_hist.append(float(m.x[fl50_nodes, 2].mean()))
            if events["E5"] is None and z50_standing > 0.50:
                if th_tot > 35.0 or abs(cg_x) > ECRL_HALF or abs(cg_y) > ECRL_HALF:
                    events["E5"] = round(float(m.t), 4)

            fl15_crushed = float(((m.x[fl_node_mat[15], 2] - m.x[fl_node_mat[14], 2]) < 0.5 * dh0_storeys[14]).mean())
            fl15_dropped = float((m.x[fl_node_mat[14], 2] < z15_0 - 72.0).mean())
            z110_now = z110_1khz[-1] if z110_1khz else z110_settled
            if events["E6"] is None and max(fl15_crushed, fl15_dropped) > 0.80 and z110_now < 2664.0:
                events["E6"] = round(float(m.t), 4)

            es = m.energy_summary()
            if es["rel_error"] > max_energy_err:
                max_energy_err = float(es["rel_error"])
            if not np.isfinite(es["ke"]):
                outcome_latched = "INCOMPLETE"
                break

            tot_ie_diss = max(es["ie_elem"] + es["joint_int"] + es["damping"] + es["contact_diss"] + es["lost_energy"], 1e-9)
            ke_lo50 = (
                0.5 * float((m.mass[lower50_nodes] * (m.v[lower50_nodes] ** 2).sum(axis=1)).sum())
                + 0.5 * float((m.rinert[lower50_nodes] * (m.w[lower50_nodes] ** 2).sum(axis=1)).sum())
            )

            # Live 2.0 s progress log:
            if m.t >= next_prog_t - 1e-9:
                next_prog_t += 2.0
                vz_now_ft_s = -(vz110_1khz[-1] / 12.0) if vz110_1khz else 0.0
                print(
                    f"  [{run_id} t={m.t:4.1f}s] drop={(z110_settled - z110_now)/12.0:6.1f}ft "
                    f"v={vz_now_ft_s:5.1f}ft/s up/dn={n_up}/{n_down} tilt={th_e:+5.1f}E/{th_s:+5.1f}S "
                    f"err={100.0 * es['rel_error']:.2f}% wall={time.perf_counter() - t_wall0:.0f}s",
                    flush=True,
                )

            # Pre-registered stopping criteria (§3 & §6):
            if outcome_latched is None:
                if events["E6"] is not None:
                    outcome_latched = "TOTAL"
                    t_stop_at = m.t + 1.50
                elif events["E5"] is not None and z50_standing >= 0.50 and len(fl50_z_hist) >= 11 and len(z110_1khz) >= 501:
                    vz50_05s = (fl50_z_hist[-11] - fl50_z_hist[-1]) / 0.50
                    vz110_05s = (z110_1khz[-501] - z110_1khz[-1]) / 0.50
                    topple_settled = (
                        (ke_lo50 / tot_ie_diss) < 0.01
                        and abs(vz50_05s) < 2.0
                        and (abs(vz110_05s) < 2.0 or abs(cg_x) > ECRL_HALF or abs(cg_y) > ECRL_HALF)
                    )
                    if topple_settled:
                        if topple_window_start is None:
                            topple_window_start = m.t
                        elif (m.t - topple_window_start) >= 0.50:
                            outcome_latched = "TOPPLE_SHED"
                            t_stop_at = m.t + 2.00
                    else:
                        topple_window_start = None
                elif m.t >= 0.80 and len(z110_1khz) >= 501:
                    # Pre-registration §3: mean downward speed of Floor 110 over continuous 0.5 s window < 2.0 in./s
                    # AND KE < 1 % of cumulative internal + dissipated energy:
                    vz_mean_05s = (z110_1khz[-501] - z110_1khz[-1]) / 0.50
                    if abs(vz_mean_05s) < 2.0 and (es["ke"] / tot_ie_diss) < 0.01:
                        if arrest_window_start is None:
                            arrest_window_start = m.t
                        elif (m.t - arrest_window_start) >= 0.50:
                            outcome_latched = "ARRESTED_CRUSH"
                            t_stop_at = m.t + 2.00
                    else:
                        arrest_window_start = None

            if t_stop_at is not None and m.t >= t_stop_at:
                # Re-verify if E6 occurred during post-E5 window:
                if events["E6"] is not None:
                    outcome_latched = "TOTAL"
                break

        if save_viewer and m.t >= next_view_t - 1e-9:
            next_view_t += 0.25
            pts = np.round(m.x[view_nodes], 1).tolist()
            viewer_frames.append(dict(t=round(float(m.t), 3), pts=pts))

    if outcome_latched is None:
        if events["E6"] is not None:
            outcome_latched = "TOTAL"
        elif events["E5"] is not None and z50_standing >= 0.50 and (ke_lo50 / tot_ie_diss) < 0.01:
            outcome_latched = "TOPPLE_SHED"
        else:
            outcome_latched = "INCOMPLETE"

    # Compute Mandatory Forensic Audits A, B, C, D:
    t_arr = np.asarray(t_1khz, float)
    z_arr = np.asarray(z110_1khz, float)
    vz_arr = np.asarray(vz110_1khz, float)
    az_1khz_g = -np.gradient(vz_arr, 1.0e-3) / G_IN_S2 if len(vz_arr) >= 3 else np.zeros(1)

    dt_cam = 1.0 / 30.0
    t_cam = np.arange(0.0, float(t_arr[-1]) + 1e-9, dt_cam) if len(t_arr) else np.zeros(1)
    if len(t_cam) >= 4:
        z_cam = np.interp(t_cam, t_arr, z_arr)
        vz_cam = np.gradient(z_cam, dt_cam)
        az_30_g = -np.gradient(vz_cam, dt_cam) / G_IN_S2
    else:
        z_cam = z_arr
        vz_cam = vz_arr
        az_30_g = az_1khz_g

    t_e2 = events["E2"] if events["E2"] is not None else 0.0
    t_jolt_hi = min(4.0, float(t_cam[-1]))
    post_e2_30 = (t_cam >= (t_e2 + 0.05)) & (t_cam <= t_jolt_hi)
    a30_min_post_e2 = float(az_30_g[post_e2_30].min()) if np.any(post_e2_30) else float(az_30_g.min())
    post_e2_1k = (t_arr >= (t_e2 + 0.005)) & (t_arr <= t_jolt_hi)
    a1k_min_post_e2 = float(az_1khz_g[post_e2_1k].min()) if np.any(post_e2_1k) else float(az_1khz_g.min())

    # Mean downward acceleration over first 100 ft (1,200 in.) of drop after E1 (or 0.2..2.5 s) vs Chandler 0.64 g:
    drop_in = z110_settled - z_cam
    band_100ft = (drop_in >= 12.0) & (drop_in <= 1200.0)
    if np.count_nonzero(band_100ft) >= 3:
        mean_a30_first_100ft_g = float(az_30_g[band_100ft].mean())
    else:
        early = (t_cam >= 0.20) & (t_cam <= min(2.50, float(t_cam[-1])))
        mean_a30_first_100ft_g = float(az_30_g[early].mean()) if np.any(early) else 0.0

    def _ratio_at(sec_target: float) -> dict:
        idx = min(len(nup_hist) - 1, max(0, int(round(sec_target / 0.05)) - 1))
        nu, nd = (nup_hist[idx], ndown_hist[idx]) if nup_hist else (0, 0)
        return dict(n_up=nu, n_down=nd, ratio=round(nu / max(nd, 1), 3))

    max_te = float(np.max(np.abs(tilt_e_hist))) if tilt_e_hist else 0.0
    max_ts = float(np.max(np.abs(tilt_s_hist))) if tilt_s_hist else 0.0
    peak_ie = int(np.argmax(np.abs(tilt_e_hist))) if tilt_e_hist else 0
    peak_is = int(np.argmax(np.abs(tilt_s_hist))) if tilt_s_hist else 0

    wall_s = time.perf_counter() - t_wall0
    res = dict(
        id=run_id,
        tower=tw,
        label=spec.get("label", run_id),
        group=spec.get("group", "matrix"),
        outcome=outcome_latched,
        sim_end_s=round(float(m.t), 3),
        wall_time_s=round(wall_s, 2),
        events=events,
        drop_ft=round(float((z110_settled - z_arr[-1]) / 12.0), 2) if len(z_arr) else 0.0,
        max_energy_rel_error=round(max_energy_err, 5),
        audit_A_missing_jolt=dict(
            min_1khz_accel_post_E2_g=round(a1k_min_post_e2, 3),
            min_30fps_accel_post_E2_g=round(a30_min_post_e2, 3),
            jolt_reversal_at_30fps=bool(a30_min_post_e2 < -0.05),
            mean_30fps_accel_first_100ft_g=round(mean_a30_first_100ft_g, 3),
            chandler_ref_g=0.64,
            # Store 30 fps trace for website interactive plot (`0 .. min(sim_end, 14 s)`):
            t_30fps=[round(float(v), 4) for v in t_cam],
            z110_drop_ft_30fps=[round(float((z110_settled - v) / 12.0), 3) for v in z_cam],
            v110_ft_s_30fps=[round(float(-v / 12.0), 3) for v in vz_cam],
            a110_g_30fps=[round(float(v), 4) for v in az_30_g],
            # Also store 1,000 Hz trace over the first 3.0 s so website overlays raw 1 kHz spikes vs 30 fps filter!
            t_1khz_3s=t_1khz[:3001],
            a110_g_1khz_3s=[round(float(v), 4) for v in az_1khz_g[:3001]],
        ),
        audit_B_crush_up_vs_down=dict(
            at_2s=_ratio_at(2.0),
            at_4s=_ratio_at(4.0),
            at_end=dict(
                n_up=nup_hist[-1] if nup_hist else 0,
                n_down=ndown_hist[-1] if ndown_hist else 0,
                ratio=round((nup_hist[-1] / max(ndown_hist[-1], 1)) if nup_hist else 0.0, 3),
            ),
            nup_20hz=nup_hist[::4],      # 5 Hz compact series for web chart
            ndown_20hz=ndown_hist[::4],
        ),
        audit_C_tilt=dict(
            peak_east_deg=round(float(tilt_e_hist[peak_ie]), 2) if tilt_e_hist else 0.0,
            peak_south_deg=round(float(tilt_s_hist[peak_is]), 2) if tilt_s_hist else 0.0,
            max_total_tilt_deg=round(float(math.hypot(max_te, max_ts)), 2),
            max_cg_offset_in=round(float(max((math.hypot(x, y) for x, y in cg_xy_hist), default=0.0)), 1),
            tilt_east_5hz=tilt_e_hist[::4],
            tilt_south_5hz=tilt_s_hist[::4],
        ),
        audit_D_mass_ledger=dict(
            total_mass_kip=round(total_mass * G_IN_S2, 1),
            final_shed_overboard_frac=shed_frac_hist[-1] if shed_frac_hist else 0.0,
            final_confined_rubble_frac=rubble_frac_hist[-1] if rubble_frac_hist else 0.0,
            final_intact_standing_frac=round(
                max(0.0, 1.0 - (shed_frac_hist[-1] if shed_frac_hist else 0.0) - (rubble_frac_hist[-1] if rubble_frac_hist else 0.0)), 4
            ),
            shed_5hz=shed_frac_hist[::4],
        ),
    )

    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(res, indent=2) + "\n")

    if save_viewer and viewer_frames:
        VIEWER_DIR.mkdir(parents=True, exist_ok=True)
        vpayload = dict(
            id=run_id, tower=tw, label=res["label"], outcome=res["outcome"],
            floors=view_fls, cols=view_cids, frames=viewer_frames,
        )
        (VIEWER_DIR / f"{run_id}.json").write_text(json.dumps(vpayload, separators=(",", ":")))

    return res


def build_preregistered_matrix() -> list[dict]:
    """Return the complete ordered list of pre-registered verification, baseline, gap, and P1-P8 sweep specs."""
    runs: list[dict] = [
        # --- Primary Baselines & Impact Cases (with 3D viewer keyframes saved!) ---
        dict(id="W1_nist", tower=1, group="baseline", label="WTC 1 NIST Case B Baseline (600 C)",
             trigger="W1_nist", T_fire=600.0, save_viewer=True),
        dict(id="W2_nist", tower=2, group="baseline", label="WTC 2 NIST Case D Baseline (600 C)",
             trigger="W2_nist", T_fire=600.0, save_viewer=True),
        dict(id="W1_caseA", tower=1, group="impact_case", label="WTC 1 NIST Case A Impact + 600 C",
             trigger="W1_caseA", T_fire=600.0),
        dict(id="W2_caseC", tower=2, group="impact_case", label="WTC 2 NIST Case C Impact + 600 C",
             trigger="W2_caseC", T_fire=600.0),

        # --- Step 6 Verification Gates: Repeatability & 4-el/storey Crush-Zone Mesh Refinement ---
        dict(id="W1_nist_repeat", tower=1, group="verification", label="WTC 1 Repeatability Check",
             trigger="W1_nist", T_fire=600.0, resume=False),
        dict(id="W1_nist_mesh4", tower=1, group="verification", label="WTC 1 Mesh Refinement (4 el/storey Fl 85-105)",
             trigger="W1_nist", T_fire=600.0, crush_refine_band=(85, 105)),
        dict(id="W2_nist_mesh4", tower=2, group="verification", label="WTC 2 Mesh Refinement (4 el/storey Fl 70-90)",
             trigger="W2_nist", T_fire=600.0, crush_refine_band=(70, 90)),

        # --- Ambient 20 C Storey-Removal & Partial-Section Threshold Sweeps (§5.3) ---
        dict(id="W1_gap1_50pct", tower=1, group="ambient_gap", label="WTC 1 Ambient 1-Storey 50% South Cut",
             trigger="gap", gap_storeys=1, gap_col_fraction=0.50),
        dict(id="W1_gap1_75pct", tower=1, group="ambient_gap", label="WTC 1 Ambient 1-Storey 75% South Cut",
             trigger="gap", gap_storeys=1, gap_col_fraction=0.75),
        dict(id="W1_gap1", tower=1, group="ambient_gap", label="WTC 1 Ambient 1-Storey 100% Gap (Fl 97-98)",
             trigger="gap", gap_storeys=1, gap_col_fraction=1.0, save_viewer=True),
        dict(id="W1_gap2_50pct", tower=1, group="ambient_gap", label="WTC 1 Ambient 2-Storey 50% South Cut",
             trigger="gap", gap_storeys=2, gap_col_fraction=0.50),
        dict(id="W1_gap2_75pct", tower=1, group="ambient_gap", label="WTC 1 Ambient 2-Storey 75% South Cut",
             trigger="gap", gap_storeys=2, gap_col_fraction=0.75),
        dict(id="W1_gap2", tower=1, group="ambient_gap", label="WTC 1 Ambient 2-Storey 100% Gap (Fl 96-98)",
             trigger="gap", gap_storeys=2, gap_col_fraction=1.0),
        dict(id="W1_gap3", tower=1, group="ambient_gap", label="WTC 1 Ambient 3-Storey 100% Gap (Fl 95-98)",
             trigger="gap", gap_storeys=3, gap_col_fraction=1.0),
        dict(id="W1_gap4", tower=1, group="ambient_gap", label="WTC 1 Ambient 4-Storey 100% Gap (Fl 94-98)",
             trigger="gap", gap_storeys=4, gap_col_fraction=1.0),

        dict(id="W2_gap1_50pct", tower=2, group="ambient_gap", label="WTC 2 Ambient 1-Storey 50% SE Cut",
             trigger="gap", gap_storeys=1, gap_col_fraction=0.50),
        dict(id="W2_gap1_75pct", tower=2, group="ambient_gap", label="WTC 2 Ambient 1-Storey 75% SE Cut",
             trigger="gap", gap_storeys=1, gap_col_fraction=0.75, save_viewer=True),
        dict(id="W2_gap1", tower=2, group="ambient_gap", label="WTC 2 Ambient 1-Storey 100% Gap (Fl 82-83)",
             trigger="gap", gap_storeys=1, gap_col_fraction=1.0),
        dict(id="W2_gap2", tower=2, group="ambient_gap", label="WTC 2 Ambient 2-Storey 100% Gap (Fl 81-83)",
             trigger="gap", gap_storeys=2, gap_col_fraction=1.0),
        dict(id="W2_gap3", tower=2, group="ambient_gap", label="WTC 2 Ambient 3-Storey 100% Gap (Fl 80-83)",
             trigger="gap", gap_storeys=3, gap_col_fraction=1.0),
        dict(id="W2_gap4", tower=2, group="ambient_gap", label="WTC 2 Ambient 4-Storey 100% Gap (Fl 79-83)",
             trigger="gap", gap_storeys=4, gap_col_fraction=1.0),
    ]

    # --- One-at-a-time Parameter Sweeps P1..P8 (§5.4) ---
    for tw, base_trig in ((1, "W1_nist"), (2, "W2_nist")):
        p = f"W{tw}"
        runs.extend([
            dict(id=f"{p}_P1_ll00", tower=tw, group="sweep", label=f"{p} P1 Live Load 0.0", trigger=base_trig, T_fire=600.0, ll_fraction=0.0),
            dict(id=f"{p}_P1_ll50", tower=tw, group="sweep", label=f"{p} P1 Live Load 0.50", trigger=base_trig, T_fire=600.0, ll_fraction=0.50),
            dict(id=f"{p}_P2_fold075", tower=tw, group="sweep", label=f"{p} P2 Box Folding x0.75", trigger=base_trig, T_fire=600.0, s_fold=0.75),
            dict(id=f"{p}_P2_fold125", tower=tw, group="sweep", label=f"{p} P2 Box Folding x1.25", trigger=base_trig, T_fire=600.0, s_fold=1.25),
            dict(id=f"{p}_P2_compact", tower=tw, group="sweep", label=f"{p} P2 Compact Squash Bound", trigger=base_trig, T_fire=600.0, compact_boxes=True, save_viewer=(tw == 1)),
            dict(id=f"{p}_P3_seat075", tower=tw, group="sweep", label=f"{p} P3 Seat Cap x0.75", trigger=base_trig, T_fire=600.0, seat_cap_scale=0.75),
            dict(id=f"{p}_P3_seat125", tower=tw, group="sweep", label=f"{p} P3 Seat Cap x1.25", trigger=base_trig, T_fire=600.0, seat_cap_scale=1.25),
            dict(id=f"{p}_P4_splice050", tower=tw, group="sweep", label=f"{p} P4 Splice Cap x0.50", trigger=base_trig, T_fire=600.0, splice_cap_scale=0.50),
            dict(id=f"{p}_P4_splice150", tower=tw, group="sweep", label=f"{p} P4 Splice Cap x1.50", trigger=base_trig, T_fire=600.0, splice_cap_scale=1.50),
            dict(id=f"{p}_P5_shed96", tower=tw, group="sweep", label=f"{p} P5 Shed Margin +96 in.", trigger=base_trig, T_fire=600.0, footprint_margin_in=96.0),
            dict(id=f"{p}_P5_confined", tower=tw, group="sweep", label=f"{p} P5 100% Confined Bound", trigger=base_trig, T_fire=600.0, footprint_margin_in=1.0e6),
            dict(id=f"{p}_P6_T20C", tower=tw, group="sweep", label=f"{p} P6 Post-Impact Ambient 20 C (No Fire)", trigger=base_trig, T_fire=20.0, save_viewer=True),
            dict(id=f"{p}_P6_T700C", tower=tw, group="sweep", label=f"{p} P6 Fire Zone 700 C", trigger=base_trig, T_fire=700.0),
            dict(id=f"{p}_P7_damp0", tower=tw, group="sweep", label=f"{p} P7 Damping 0%", trigger=base_trig, T_fire=600.0, zeta_damping=0.0),
            dict(id=f"{p}_P7_damp20", tower=tw, group="sweep", label=f"{p} P7 Damping 2.0%", trigger=base_trig, T_fire=600.0, zeta_damping=0.020),
        ])

    # P2 on W1_gap1 + P8 on WTC 2 + Combined Arrest/Collapse Bounds (§5.4):
    runs.extend([
        dict(id="W1_gap1_compact", tower=1, group="sweep", label="WTC 1 Gap-1 Compact Squash Bound",
             trigger="gap", gap_storeys=1, gap_col_fraction=1.0, compact_boxes=True),
        dict(id="W2_P8_tilt0", tower=2, group="sweep", label="WTC 2 P8 Zero Initial Tilt",
             trigger="W2_nist", T_fire=600.0, pre_tilt_deg=(0.0, 0.0)),
        dict(id="W2_P8_tilt8E", tower=2, group="sweep", label="WTC 2 P8 Pre-Tilted +8E/+3.5S deg",
             trigger="W2_nist", T_fire=600.0, pre_tilt_deg=(8.0, 3.5), save_viewer=True),

        dict(id="W1_combined_arrest", tower=1, group="combined", label="WTC 1 Combined Arrest-Favouring Bound",
             trigger="W1_nist", T_fire=20.0, ll_fraction=0.0, s_fold=1.25, seat_cap_scale=1.25,
             splice_cap_scale=1.50, footprint_margin_in=24.0, zeta_damping=0.020),
        dict(id="W1_combined_collapse", tower=1, group="combined", label="WTC 1 Combined Collapse-Favouring Bound",
             trigger="W1_nist", T_fire=700.0, ll_fraction=0.50, s_fold=0.75, seat_cap_scale=0.75,
             splice_cap_scale=0.50, footprint_margin_in=1.0e6, zeta_damping=0.0),
        dict(id="W2_combined_arrest", tower=2, group="combined", label="WTC 2 Combined Arrest-Favouring Bound",
             trigger="W2_nist", T_fire=20.0, ll_fraction=0.0, s_fold=1.25, seat_cap_scale=1.25,
             splice_cap_scale=1.50, footprint_margin_in=24.0, zeta_damping=0.020),
        dict(id="W2_combined_collapse", tower=2, group="combined", label="WTC 2 Combined Collapse-Favouring Bound",
             trigger="W2_nist", T_fire=700.0, ll_fraction=0.50, s_fold=0.75, seat_cap_scale=0.75,
             splice_cap_scale=0.50, footprint_margin_in=1.0e6, zeta_damping=0.0, pre_tilt_deg=(8.0, 3.5)),
    ])
    return runs


def write_summary(results_by_id: dict[str, dict], ordered_specs: list[dict]) -> dict:
    ordered = [results_by_id[s["id"]] for s in ordered_specs if s["id"] in results_by_id]

    def _verdict(tw: int) -> str:
        base_id = f"W{tw}_nist"
        if base_id not in results_by_id:
            return "PENDING"
        if results_by_id[base_id]["outcome"] == "TOTAL":
            return "PROPAGATION SUFFICIENT"
        any_tot = any(r["outcome"] == "TOTAL" for r in ordered if r["tower"] == tw and r["group"] in ("baseline", "ambient_gap", "sweep"))
        return "CONDITIONAL" if any_tot else "PROPAGATION NOT SUFFICIENT"

    v_wtc1 = _verdict(1)
    v_wtc2 = _verdict(2)

    # Verification gate checks (§7):
    rep_ok = (
        "W1_nist" in results_by_id and "W1_nist_repeat" in results_by_id
        and results_by_id["W1_nist"]["outcome"] == results_by_id["W1_nist_repeat"]["outcome"]
        and results_by_id["W1_nist"]["events"] == results_by_id["W1_nist_repeat"]["events"]
    )
    mesh1_ok = (
        "W1_nist" in results_by_id and "W1_nist_mesh4" in results_by_id
        and results_by_id["W1_nist"]["outcome"] == results_by_id["W1_nist_mesh4"]["outcome"]
    )
    mesh2_ok = (
        "W2_nist" in results_by_id and "W2_nist_mesh4" in results_by_id
        and results_by_id["W2_nist"]["outcome"] == results_by_id["W2_nist_mesh4"]["outcome"]
    )
    energy_ok = all(r["max_energy_rel_error"] <= 0.05 for r in ordered)

    compact_rows = []
    for r in ordered:
        aa = r["audit_A_missing_jolt"]
        ab = r["audit_B_crush_up_vs_down"]
        ac = r["audit_C_tilt"]
        ad = r["audit_D_mass_ledger"]
        compact_rows.append(dict(
            id=r["id"], tower=r["tower"], group=r["group"], label=r["label"],
            outcome=r["outcome"], sim_end_s=r["sim_end_s"], wall_time_s=r["wall_time_s"],
            drop_ft=r["drop_ft"], events=r["events"],
            min_30fps_g=aa["min_30fps_accel_post_E2_g"],
            min_1khz_g=aa["min_1khz_accel_post_E2_g"],
            mean_100ft_g=aa["mean_30fps_accel_first_100ft_g"],
            jolt_30fps=aa["jolt_reversal_at_30fps"],
            n_up_end=ab["at_end"]["n_up"], n_down_end=ab["at_end"]["n_down"],
            crush_ratio_end=ab["at_end"]["ratio"],
            peak_east_deg=ac["peak_east_deg"], peak_south_deg=ac["peak_south_deg"],
            shed_frac=ad["final_shed_overboard_frac"],
            max_energy_err=r["max_energy_rel_error"],
        ))

    summary = dict(
        verdicts=dict(WTC1=v_wtc1, WTC2=v_wtc2),
        verification_gates=dict(
            repeatability_exact=rep_ok,
            wtc1_mesh4_outcome_match=mesh1_ok,
            wtc2_mesh4_outcome_match=mesh2_ok,
            all_energy_errors_under_5pct=energy_ok,
        ),
        total_runs=len(compact_rows),
        runs=compact_rows,
    )
    (OUT_DIR / "matrix_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    md = [
        "# WTC 1 & WTC 2 3D Global Propagation, 'Missing Jolt' & Tilt-vs-Crush Matrix (`Steps 6–7`)",
        "",
        f"- **WTC 1 Primary Verdict:** **`{v_wtc1}`**",
        f"- **WTC 2 Primary Verdict:** **`{v_wtc2}`**",
        f"- **Verification Gates (§7):** Repeatability = `{'PASS' if rep_ok else 'FAIL'}`, "
        f"WTC 1 `4 el/storey` Mesh = `{'PASS' if mesh1_ok else 'FAIL'}`, "
        f"WTC 2 `4 el/storey` Mesh = `{'PASS' if mesh2_ok else 'FAIL'}`, "
        f"Energy Balance `< 5 %` = `{'PASS' if energy_ok else 'FAIL'}`.",
        "",
        "## Complete Run Matrix (`59` Pre-Registered Runs)",
        "",
        "| Run ID | Tw | Outcome | Drop (ft) | E1 / E2 / E6 (s) | `a_30,min` (g) | `a_mean,100ft` (g) | `N_up / N_down` | Peak Tilt (E / S °) | Shed (%) | Energy Err |",
        "|---|---:|---|---:|---|---:|---:|---:|---|---:|---:|",
    ]
    for r in compact_rows:
        ev = r["events"]
        e_str = f"{ev['E1'] or '—'} / {ev['E2'] or '—'} / {ev['E6'] or '—'}"
        md.append(
            f"| `{r['id']}` | {r['tower']} | **{r['outcome']}** | `{r['drop_ft']:.1f}` | `{e_str}` | "
            f"`{r['min_30fps_g']:+.2f}` | `{r['mean_100ft_g']:.2f}` | `{r['n_up_end']}/{r['n_down_end']}` | "
            f"`{r['peak_east_deg']:+.1f}° / {r['peak_south_deg']:+.1f}°` | `{100*r['shed_frac']:.1f}%` | `{100*r['max_energy_err']:.2f}%` |"
        )
    (OUT_DIR / "matrix_summary.md").write_text("\n".join(md) + "\n")
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", help="Run only specific run IDs (e.g. pilot check)")
    ap.add_argument("--workers", type=int, default=4, help="Parallel worker processes")
    ap.add_argument("--threads", type=int, default=1, help="OpenMP threads per worker")
    args = ap.parse_args()

    all_specs = build_preregistered_matrix()
    selected = [s for s in all_specs if (not args.only or s["id"] in args.only)]
    for s in selected:
        s["threads"] = args.threads

    results_by_id: dict[str, dict] = {}
    # Load any already-finished runs so summary always reflects full progress:
    if RUNS_DIR.exists():
        for p in RUNS_DIR.glob("*.json"):
            try:
                d = json.loads(p.read_text())
                results_by_id[d["id"]] = d
            except Exception:
                pass

    if args.workers <= 1 or len(selected) == 1:
        for s in selected:
            r = execute_single_run(s)
            results_by_id[r["id"]] = r
            print(f"[{r['id']}] -> {r['outcome']} (drop={r['drop_ft']} ft, a100={r['audit_A_missing_jolt']['mean_30fps_accel_first_100ft_g']:.2f}g, "
                  f"tilt={r['audit_C_tilt']['peak_east_deg']:+.1f}E/{r['audit_C_tilt']['peak_south_deg']:+.1f}S, wall={r['wall_time_s']}s)", flush=True)
    else:
        os.environ["OMP_NUM_THREADS"] = str(args.threads)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(execute_single_run, s): s["id"] for s in selected}
            done_cnt = 0
            for fut in as_completed(futs):
                done_cnt += 1
                r = fut.result()
                results_by_id[r["id"]] = r
                print(f"[{done_cnt}/{len(selected)}] {r['id']:22s} -> {r['outcome']:14s} "
                      f"drop={r['drop_ft']:6.1f}ft  a100={r['audit_A_missing_jolt']['mean_30fps_accel_first_100ft_g']:+.2f}g  "
                      f"up/dn={r['audit_B_crush_up_vs_down']['at_end']['n_up']}/{r['audit_B_crush_up_vs_down']['at_end']['n_down']}  "
                      f"tilt={r['audit_C_tilt']['peak_east_deg']:+5.1f}E/{r['audit_C_tilt']['peak_south_deg']:+5.1f}S  "
                      f"shed={100*r['audit_D_mass_ledger']['final_shed_overboard_frac']:4.1f}%  wall={r['wall_time_s']:.1f}s",
                      flush=True)

    summary = write_summary(results_by_id, all_specs)
    print("Verdicts:", json.dumps(summary["verdicts"]), "Gates:", json.dumps(summary["verification_gates"]), flush=True)


if __name__ == "__main__":
    main()

