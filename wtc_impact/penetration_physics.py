"""First-principles 3D aircraft penetration, column cutting, floor debris drag, and SFRM stripping model.

Computes floor-by-floor exterior column cuts, destroyed floor bays, core column damage classifications,
far-wall exits, and SFRM dislodgement zones from Boeing 767-200ER packets (`aircraft_data.py`) and
283-column tower schedules (`wtc12/data.py`) using Cowper-Symonds dynamic strength, Jones / Wierzbicki
rigid-plastic beam-column cutting energy, hydrodynamic Jet-A ram pressure, and inelastic momentum conservation.
Never reads NIST Case A/B/C/D damage lists.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from wtc12.data import (
    ECRL_HALF,
    PERIM_HALF,
    STEEL_GRADES,
    build_column_plan,
    build_tower_elevations,
    core_column_spec,
    perimeter_column_spec,
)
from wtc7.xfe import box_beam_section, w_beam_section
from wtc_impact.aircraft_data import (
    B767_FUSE_DIAM_IN,
    FUEL_DENSITY_LB_IN3,
    G_IN_S2,
    MPH_TO_IPS,
    ImpactPacket,
    aircraft_basis_vectors,
    build_b767_packets,
    flight_trajectory_params,
)


def cowper_symonds_factor(fy_ksi: float, strain_rate_s: float) -> float:
    """Return dynamic yield multiplier `NCSTAR 1-2Bv1 §2.2.4 Eq. (5)` (`p = 6.7824`)."""
    if strain_rate_s <= 1e-4:
        return 1.0
    p_cs = 6.7824
    log_c = -7.55 + 0.324 * fy_ksi - 0.00153 * (fy_ksi ** 2)
    c_cs = 10.0 ** log_c
    return float(1.0 + (strain_rate_s / max(c_cs, 1e-6)) ** (1.0 / p_cs))


def column_section_mechanics(zone: str, spec: dict, tw_eps_scale: float = 1.0) -> dict:
    """Return `(A, D_face, Zp, flow_dyn_ksi, eps_f, mass_per_in_lb, E_cut_kip_in, F_cut_kip)`."""
    gk = spec["grade"]
    g = STEEL_GRADES[gk]
    fy_rt = g["fy_rt"]
    fu_rt = g["fu_rt"]
    if spec["kind"] == "box":
        sec = box_beam_section("_tmp", spec["B"], spec["D"], spec["tf"], spec["tw_out"], spec["tw_in"],
                               E_ref=29700.0, fy_ref=fy_rt)
        A = float(sec.A)
        d_face = float(max(spec["B"], spec["D"]))
        # Approximate plastic section modulus Zp of 4-plate rectangular hollow box:
        zp = float(spec["B"] * spec["tf"] * (spec["D"] - spec["tf"])
                   + 0.25 * (spec["tw_out"] + spec["tw_in"]) * (max(spec["D"] - 2.0 * spec["tf"], 1.0) ** 2))
        t_wall = float(0.5 * (spec["tf"] + 0.5 * (spec["tw_out"] + spec["tw_in"])))
    else:
        sec = w_beam_section("_tmp", spec["shape"])
        A = float(sec.A)
        d_face = float(sec.depth)
        # Zp ~ 1.13 * Sx = 1.13 * Ix / (d/2):
        zp = float(1.13 * sec.Ix / (0.5 * d_face))
        t_wall = float(A / 42.0)

    # Dynamic flow stress at characteristic aircraft impact strain rate (~450 s^-1):
    cs_mult = cowper_symonds_factor(fy_rt, 450.0)
    sig_flow_dy = 0.5 * (fy_rt + fu_rt) * cs_mult

    # Coarse-component failure strain (12% base metal adjusted for weld HAZ on thin perim boxes, `1-2Bv1 §5.2`):
    eps_f = (0.11 if zone == "perimeter" else 0.13) * tw_eps_scale

    # Clamped span L_clr between spandrels (92 in. perimeter window; 144 in. typical core floor-to-floor):
    l_clr = 92.0 if zone == "perimeter" else 144.0
    theta_f = math.sqrt(2.0 * eps_f)
    mp_dy = zp * sig_flow_dy
    # Clamped 3-hinge rotational + membrane tearing + local shear-plugging energy:
    delta_shear = min(3.5, 0.22 * d_face) * (0.8 + 0.2 * tw_eps_scale)
    e_shear = 0.58 * sig_flow_dy * A * delta_shear
    e_hinge = 4.0 * mp_dy * theta_f * (92.0 / l_clr) ** 0.25
    e_cut_kip_in = e_shear + e_hinge

    # Minimum crushing/cutting force to initiate local wall shear rupture & plastic collapse mechanism:
    # (Rigid-plastic collapse load P_c = 8 Mp / L_clr capped by local shear-plug resistance 0.58 * sig_dy * A)
    p_hinge = 8.0 * mp_dy / l_clr
    p_shear = 0.58 * sig_flow_dy * A
    f_cut_kip = 0.65 * min(p_shear, 1.35 * p_hinge) + 0.35 * p_shear

    # Steel density = 0.2836 lb/in^3
    mass_per_in_lb = A * 0.2836
    return dict(
        A=A, d_face=d_face, t_wall=t_wall, Zp=zp,
        sig_flow_dy=sig_flow_dy, eps_f=eps_f,
        e_cut_kip_in=e_cut_kip_in, f_cut_kip=f_cut_kip,
        mass_per_in_lb=mass_per_in_lb,
    )


def evaluate_packet_column_hit(
    m_pkt_lb: float,
    fuel_lb: float,
    v_ips: float,
    w_pkt_in: float,
    h_pkt_in: float,
    len_pkt_in: float,
    sigma_proj_ksi: float,
    is_compact: bool,
    col_mech: dict,
    spandrel_t_in: float = 0.0,
) -> dict:
    """Compute physical damage fraction `d_frac` and residual `(v_res_ips, m_res_lb)` for one column hit.

    Models:
      1. Coupling fraction `eta_coup` across projectile width onto column width `d_face`.
      2. Available cutting force `F_avail` (airframe crushing + hydrodynamic fuel ram) vs. `f_cut_kip`.
      3. Inelastic kinetic energy available in the coupled swept column + projectile mass vs. `e_cut_kip_in`.
    """
    if v_ips <= 50.0 or m_pkt_lb <= 1.0:
        return dict(d_frac=0.0, v_res_ips=v_ips, m_res_lb=m_pkt_lb, severed=False)

    d_col = col_mech["d_face"]
    # Effective coupled fraction of packet width interacting with one column:
    eta_w = min(1.0, d_col / max(w_pkt_in, d_col)) if w_pkt_in > d_col else 1.0
    if is_compact:
        # Rigid compact projectiles (engine core, gear, heavy keel) transfer full cross-sectional momentum on strike:
        eta_w = min(1.0, max(eta_w, 0.85))

    m_coup_lb = m_pkt_lb * eta_w
    fuel_coup_lb = fuel_lb * eta_w

    # Kinetic energy in kip-in: KE = 0.5 * (m_lb / 1000 / g) * v^2
    def _ke_kip_in(m_lbm: float, vel: float) -> float:
        return 0.5 * (m_lbm / (1000.0 * G_IN_S2)) * (vel ** 2)

    ke_coup = _ke_kip_in(m_coup_lb, v_ips)
    # Effective projectile cutting force on column face:
    # - Structural metal crushing area: distributed over length along impact path (`m_struct_lb / (rho_al * len_pkt)`)
    m_struct_coup = max(0.0, m_coup_lb - fuel_coup_lb)
    rho_al = 0.100  # lb/in^3 aluminum effective structural density
    a_metal_eff = (m_struct_coup / (rho_al * max(len_pkt_in, 24.0))) * (1.8 if is_compact else 1.0)
    f_struct_kip = sigma_proj_ksi * min(d_col * h_pkt_in * 0.35, a_metal_eff)

    # - Hydrodynamic fuel ram force: P_ram = 0.5 * rho_fuel * v^2 over column face x tank height:
    rho_fuel_mass = FUEL_DENSITY_LB_IN3 / (1000.0 * G_IN_S2)  # kip*s^2 / in^4
    p_ram_ksi = 0.5 * rho_fuel_mass * (v_ips ** 2)
    h_fuel_eff = 0.65 * h_pkt_in if fuel_coup_lb > 5.0 else 0.0
    f_fuel_kip = p_ram_ksi * min(w_pkt_in, d_col) * h_fuel_eff

    # Combined dynamic impulse peak (with 25% transient shock amplification for short rigid slugs):
    f_avail_kip = f_struct_kip + f_fuel_kip * (1.15 if fuel_coup_lb > 20.0 else 1.0)

    # Energy required includes any struck spandrel plate (~25% of hit height if exterior wall):
    e_cut = col_mech["e_cut_kip_in"]
    if spandrel_t_in > 0.0:
        # 52-in. spandrel belt resists tearing proportionally to overlap:
        e_cut *= (1.0 + 0.35 * (spandrel_t_in / max(col_mech["t_wall"], 0.25)) * min(1.0, 26.0 / max(h_pkt_in, 12.0)))

    # If packet cannot generate >= 60% of local cutting force, projectile crushes on the column face:
    force_ratio = f_avail_kip / max(col_mech["f_cut_kip"], 1.0)
    e_ratio = ke_coup / max(e_cut, 1.0)

    if force_ratio < 0.55:
        # Weak/empty thin airframe skin (e.g., dry wingtip) splatters without slicing the steel box:
        d_frac = min(0.38, 0.45 * (force_ratio / 0.55) * min(1.0, e_ratio))
        # High velocity loss in the crushed fraction:
        m_ej = 0.15 * col_mech["mass_per_in_lb"] * min(h_pkt_in, 48.0)
        v_res = v_ips * max(0.20, 1.0 - 0.65 * eta_w)
        return dict(d_frac=float(d_frac), v_res_ips=float(v_res), m_res_lb=float(m_pkt_lb),
                    severed=False, force_ratio=float(force_ratio), e_ratio=float(e_ratio))

    # Effective energy transfer factor (finite-length impact efficiency ~ 0.55-0.85):
    e_eff_factor = 0.80 if is_compact else min(0.75, 0.40 + 0.35 * min(1.0, force_ratio))
    d_frac = e_ratio * e_eff_factor
    severed = bool(d_frac >= 1.0 and force_ratio >= 0.72)

    # Inelastic momentum + cut-work energy update for packet:
    m_col_ej = col_mech["mass_per_in_lb"] * min(max(h_pkt_in, 18.0), 60.0) * (1.0 if severed else 0.35)
    e_abs = min(0.92 * _ke_kip_in(m_pkt_lb, v_ips), e_cut if severed else min(e_cut * 0.75, ke_coup * 0.7))
    ke_tot_after = max(0.0, _ke_kip_in(m_pkt_lb, v_ips) - e_abs)
    # Apply momentum scaling across coupled ejected column mass:
    mom_ratio = m_pkt_lb / max(m_pkt_lb + m_col_ej, 1.0)
    v_res = math.sqrt(max(0.0, 2.0 * ke_tot_after * 1000.0 * G_IN_S2 / max(m_pkt_lb + 0.5 * m_col_ej, 1.0)))
    v_res = min(v_ips * mom_ratio, v_res)
    return dict(
        d_frac=float(d_frac),
        v_res_ips=float(v_res),
        m_res_lb=float(m_pkt_lb + 0.35 * m_col_ej),
        severed=severed,
        force_ratio=float(force_ratio),
        e_ratio=float(e_ratio),
    )


def _floor_for_z(z: float, elevs: dict[int, dict]) -> int | None:
    """Return `fl_low` such that `elevs[fl_low]['z_in'] <= z < elevs[fl_low+1]['z_in']`."""
    for fl in range(1, 111):
        if elevs[fl]["z_in"] <= z < elevs[fl + 1]["z_in"]:
            return fl
    return None


def simulate_tower_impact(tower: int, level: str = "Baseline") -> dict[str, Any]:
    """Run full 3D first-principles packet ray-marching through exterior wall, floor bays, core, and exit wall."""
    p = flight_trajectory_params(tower, level)
    v_hat, b_fwd, b_right, b_up = aircraft_basis_vectors(p)
    packets = build_b767_packets(p, dy_wing_in=20.0)
    elevs = build_tower_elevations(tower)
    cols = build_column_plan(tower)

    v0_ips = p["speed_mph"] * MPH_TO_IPS
    nose = np.asarray(p["nose_xyz"], float)
    tw_eps_s = p["tw_eps_scale"]
    cnt_s = p["contents_scale"]

    # Determine entry wall plane (`+PERIM_HALF` North on WTC 1, `-PERIM_HALF` South on WTC 2) & exit wall:
    entry_y = +PERIM_HALF if tower == 1 else -PERIM_HALF
    entry_series = 100 if tower == 1 else 400
    vy = float(v_hat[1])

    # Track accumulated damage per (col_id, fl_low) -> {d_frac, max_force_rat, hits}
    perim_dmg: dict[tuple[str, int], dict] = {}
    core_dmg: dict[tuple[str, int], dict] = {}
    destroyed_floor_pts: dict[int, list[tuple[float, float, float]]] = {}   # fl -> list of (x, y, ke_flux_kip_in_ft2)
    sfrm_core_stripped: set[str] = set()
    sfrm_floor_pts: dict[int, list[tuple[float, float]]] = {}
    far_wall_exits: list[dict] = []

    # Cache column mechanics lookup:
    mech_cache: dict[tuple[str, int], dict] = {}
    def get_mech(cid: str, fl_low: int) -> tuple[dict, float]:
        ci = cols[cid]
        if ci["zone"] == "perimeter":
            key = (f"P{ci['col_index']}", fl_low)
            if key not in mech_cache:
                ps = perimeter_column_spec(ci["col_index"], fl_low)
                mech_cache[key] = (column_section_mechanics("perimeter", ps, tw_eps_s), ps["t_spandrel"])
            return mech_cache[key]
        else:
            key = (cid, fl_low)
            if key not in mech_cache:
                cs = core_column_spec(cid, fl_low, ci)
                mech_cache[key] = (column_section_mechanics("core", cs, tw_eps_s), 0.0)
            return mech_cache[key]

    # Pre-build column spatial arrays for fast intersection:
    perim_entry_cids = [cid for cid, ci in cols.items() if ci["zone"] == "perimeter" and ci["series"] == entry_series]
    perim_all_cids = [cid for cid, ci in cols.items() if ci["zone"] == "perimeter"]
    core_cids = [cid for cid, ci in cols.items() if ci["zone"] == "core"]

    # Sort packets front-to-back along trajectory so earlier fuselage/fuel packets open paths logically:
    packets.sort(key=lambda pk: pk.xb_aft)

    # Track total fuel mass entering floor regions & residual velocities for summary diagnostics:
    tot_ke0_kip_ft = 0.0
    tot_ke_res_core_exit = 0.0

    for pk in packets:
        # Packet start coordinate in space just at impact plane of nose (`xb_aft = 0` at nose):
        # Position of packet at t=0 (when nose touches entry_y):
        p_t0 = nose - pk.xb_aft * b_fwd + pk.yb_right * b_right + pk.zb_up * b_up
        # Advance/intersect packet ray `p(s) = p_t0 + s * v_hat` onto entry plane `y = entry_y`:
        s_ent = (entry_y - p_t0[1]) / vy
        p_ent = p_t0 + s_ent * v_hat

        # Check if packet stays inside building X span `[-PERIM_HALF, +PERIM_HALF]` (if outside, misses tower):
        if abs(p_ent[0]) > PERIM_HALF + 0.5 * pk.width_in:
            continue

        # Vertical range covered by packet height `h_pkt_in`:
        z_lo_ent = p_ent[2] - 0.5 * pk.height_in
        z_hi_ent = p_ent[2] + 0.5 * pk.height_in
        fl_cands = set()
        for z_test in (z_lo_ent, p_ent[2], z_hi_ent):
            fl_t = _floor_for_z(z_test, elevs)
            if fl_t is not None:
                fl_cands.add(fl_t)
        if not fl_cands:
            continue

        # 1. Layer 1: Exterior Entry Wall hits (`entry_series`):
        v_curr = v0_ips
        m_curr = pk.mass_lb
        tot_ke0_kip_ft += 0.5 * (pk.mass_lb / (1000.0 * G_IN_S2)) * (v0_ips ** 2) / 12.0

        hit_entry_cols = [
            cid for cid in perim_entry_cids
            if abs(cols[cid]["x"] - p_ent[0]) <= 0.5 * max(pk.width_in, 32.0) + 7.0
        ]
        if hit_entry_cols:
            # Share packet kinetic impulse across simultaneous struck perimeter columns & floors:
            n_split = max(1, len(hit_entry_cols))
            m_per_hit = m_curr / n_split
            f_per_hit = pk.fuel_lb / n_split
            v_next_list = []
            for cid in hit_entry_cols:
                for fl_low in sorted(fl_cands):
                    cmech, t_sp = get_mech(cid, fl_low)
                    # Check if packet overlaps floor spandrel zone (`±26 in.` around floor):
                    z_fl = elevs[fl_low]["z_in"]
                    sp_hit = t_sp if (abs(p_ent[2] - z_fl) < 26.0 + 0.3 * pk.height_in) else 0.0
                    # Scale mass across simultaneous floors only if tall vertical packet:
                    n_fl_share = max(1.0, 0.7 * len(fl_cands))
                    res = evaluate_packet_column_hit(
                        m_per_hit / n_fl_share, f_per_hit / n_fl_share, v_curr,
                        pk.width_in / n_split, pk.height_in, pk.length_in,
                        pk.sigma_proj_ksi, pk.is_compact_core, cmech, spandrel_t_in=sp_hit,
                    )
                    rec = perim_dmg.setdefault((cid, fl_low), dict(d_frac=0.0, f_rat=0.0, n_hits=0))
                    rec["d_frac"] += res["d_frac"]
                    rec["f_rat"] = max(rec["f_rat"], res.get("force_ratio", 0.0))
                    rec["n_hits"] += 1
                    v_next_list.append(res["v_res_ips"])
            v_curr = float(np.mean(v_next_list)) if v_next_list else v_curr

        if v_curr < 180.0:
            # Arrested in exterior wall (insufficient residual velocity to punch deep interior damage):
            continue

        # 2. Layer 2 & 3: March ray through building interior in `36 in.` (3 ft) steps from entry to exit!
        # Find exit `s_exit` when `(x, y)` leaves `[-PERIM_HALF, +PERIM_HALF]^2`:
        ds = 36.0
        s = s_ent + ds
        hit_core_done: set[tuple[str, int]] = set()
        for _step in range(120):
            pos = p_t0 + s * v_hat
            x, y, z = float(pos[0]), float(pos[1]), float(pos[2])
            if abs(x) > PERIM_HALF + 2.0 or abs(y) > PERIM_HALF + 2.0:
                # Reached far exterior perimeter wall! Check compact heavy projectiles (`engine`, `gear`) exiting:
                if v_curr > 400.0 and pk.is_compact_core:
                    fl_ex = _floor_for_z(z, elevs)
                    if fl_ex is not None:
                        near_exit = [
                            cid for cid in perim_all_cids
                            if cid not in perim_entry_cids and math.hypot(cols[cid]["x"] - x, cols[cid]["y"] - y) <= 72.0
                        ]
                        if near_exit:
                            # Test cutting far-wall panel:
                            cmech, t_sp = get_mech(near_exit[0], fl_ex)
                            res_ex = evaluate_packet_column_hit(
                                m_curr, 0.0, v_curr, pk.width_in, pk.height_in, pk.length_in,
                                pk.sigma_proj_ksi, True, cmech, spandrel_t_in=t_sp,
                            )
                            if res_ex["d_frac"] >= 0.45:
                                for ecid in near_exit[:3]:
                                    rec = perim_dmg.setdefault((ecid, fl_ex), dict(d_frac=0.0, f_rat=0.0, n_hits=0))
                                    rec["d_frac"] += res_ex["d_frac"]
                                    rec["f_rat"] = max(rec["f_rat"], res_ex.get("force_ratio", 0.0))
                                    rec["n_hits"] += 1
                                far_wall_exits.append(dict(
                                    packet=pk.pid, floor=fl_ex, cols=near_exit[:3],
                                    exit_v_mph=round(res_ex["v_res_ips"] / MPH_TO_IPS, 1),
                                    x_in=round(x, 1), y_in=round(y, 1),
                                ))
                tot_ke_res_core_exit += 0.5 * (m_curr / (1000.0 * G_IN_S2)) * (v_curr ** 2) / 12.0
                break

            # Floor & contents hydrodynamic drag over step `ds`:
            # Slab (53 psf within ±24" of slab elevation) + office contents (12.5 psf distributed through storey):
            fl_now = _floor_for_z(z, elevs)
            if fl_now is None:
                break
            near_slab = False
            for fl_chk in (fl_now, fl_now + 1):
                if abs(z - elevs[fl_chk]["z_in"]) <= max(20.0, 0.5 * pk.height_in):
                    near_slab = True
                    # Check slab destruction & SFRM stripping:
                    ke_pkt_kip_ft = 0.5 * (m_curr / (1000.0 * G_IN_S2)) * (v_curr ** 2) / 12.0
                    area_swath_ft2 = (max(pk.width_in, 24.0) / 12.0) * (ds / 12.0)
                    ke_flux = ke_pkt_kip_ft / max(area_swath_ft2, 1.0)
                    # Composite 4" LWC slab + truss local shear/crushing resistance ~ 18 kip-ft / ft^2:
                    if ke_flux >= 16.0:
                        destroyed_floor_pts.setdefault(fl_chk, []).append((x, y, ke_flux))
                    # Shock overpressure >= 3 psi (`ke_flux >= 2.5 kip-ft/ft^2`) strips fragile SFRM (`1-6v1 p. 122`):
                    if ke_flux >= 2.5:
                        sfrm_floor_pts.setdefault(fl_chk, []).append((x, y))

            # Swept interior mass drag (`m_swept` over area `w_pkt * min(h_pkt, 72) * ds`):
            rho_contents_lb_in3 = (12.5 / 1728.0) * cnt_s   # ~12.5 psf over 12 ft -> ~0.00072 lb/in^3 effective
            if near_slab:
                rho_contents_lb_in3 += (41.0 / 1728.0) * 0.18 * cnt_s  # partial 4" slab interception drag
            m_swept_lb = rho_contents_lb_in3 * max(pk.width_in, 20.0) * min(pk.height_in, 60.0) * ds
            # Dense compact cores punch cleaner with lower drag coefficient (`Cd_eff = 0.45 vs 1.0`):
            drag_c = 0.40 if pk.is_compact_core else 0.85
            # Momentum exchange + slab shear energy loss:
            v_curr *= m_curr / max(m_curr + drag_c * m_swept_lb, 1.0)
            if pk.fuel_lb > 20.0:
                # Liquid fuel spray disperses across interior bay (`e-folding` ~ 70 ft):
                m_curr = max(pk.mass_lb - 0.8 * pk.fuel_lb, m_curr - 0.035 * pk.fuel_lb)

            # Check core column hits along this `ds` step:
            if abs(x) <= 850.0 and abs(y) <= 850.0:
                hit_cores = [
                    cid for cid in core_cids
                    if (cid, fl_now) not in hit_core_done
                    and math.hypot(cols[cid]["x"] - x, cols[cid]["y"] - y) <= 0.5 * max(pk.width_in, 28.0) + 12.0
                ]
                for ccid in hit_cores:
                    hit_core_done.add((ccid, fl_now))
                    cmech, _ = get_mech(ccid, fl_now)
                    # Check SFRM stripping along debris path (any hit with > 1.5 kip-ft local KE):
                    ke_hit = 0.5 * (m_curr / (1000.0 * G_IN_S2)) * (v_curr ** 2) / 12.0
                    if ke_hit >= 2.0:
                        sfrm_core_stripped.add(ccid)
                    res_c = evaluate_packet_column_hit(
                        m_curr, pk.fuel_lb * max(0.0, 1.0 - (s - s_ent) / 600.0), v_curr,
                        pk.width_in, pk.height_in, pk.length_in,
                        pk.sigma_proj_ksi, pk.is_compact_core, cmech, spandrel_t_in=0.0,
                    )
                    rec_c = core_dmg.setdefault((ccid, fl_now), dict(d_frac=0.0, f_rat=0.0, n_hits=0))
                    rec_c["d_frac"] += res_c["d_frac"]
                    rec_c["f_rat"] = max(rec_c["f_rat"], res_c.get("force_ratio", 0.0))
                    rec_c["n_hits"] += 1
                    v_curr = res_c["v_res_ips"]

            if v_curr < 120.0:
                break
            s += ds

    # Classify exterior & core damage `(col_id, fl_low)` from accumulated `d_frac` & `f_rat`:
    def _classify_map(dmg_dict: dict[tuple[str, int], dict]) -> dict[str, dict[int, str]]:
        out: dict[str, dict[int, str]] = {}
        for (cid, fl), rec in dmg_dict.items():
            df = rec["d_frac"]
            fr = rec["f_rat"]
            if df >= 1.0 and fr >= 0.72:
                lvl = "Severed"
            elif df >= 0.45 and fr >= 0.55:
                lvl = "Heavy"
            elif df >= 0.15:
                lvl = "Moderate"
            else:
                continue
            out.setdefault(cid, {})[fl] = lvl
        return out

    perim_classified = _classify_map(perim_dmg)
    core_classified = _classify_map(core_dmg)

    def _count_cols(cmap: dict[str, dict[int, str]]) -> dict[str, list[str]]:
        sev, hvy, mod = [], [], []
        for cid, fls in sorted(cmap.items()):
            vals = set(fls.values())
            if "Severed" in vals:
                sev.append(cid)
            elif "Heavy" in vals:
                hvy.append(cid)
            elif "Moderate" in vals:
                mod.append(cid)
        return dict(severed=sev, heavy=hvy, moderate=mod)

    p_sum = _count_cols(perim_classified)
    c_sum = _count_cols(core_classified)

    # Compute exact 72-in. diagonal swath grid cells + bounding summaries for destroyed & SFRM-stripped floors:
    def _swath_cells(pts_xy: np.ndarray, grid_in: float = 72.0) -> list[list[float]]:
        cells_set = {(round(float(round(px / grid_in) * grid_in), 1),
                      round(float(round(py / grid_in) * grid_in), 1))
                     for px, py in pts_xy}
        return [list(c) for c in sorted(cells_set)]

    destroyed_floors: dict[str, dict] = {}
    for fl, pts in sorted(destroyed_floor_pts.items()):
        arr = np.asarray(pts, float)
        destroyed_floors[str(fl)] = dict(
            n_pts=len(pts),
            x_min=round(float(arr[:, 0].min()), 1), x_max=round(float(arr[:, 0].max()), 1),
            y_min=round(float(arr[:, 1].min()), 1), y_max=round(float(arr[:, 1].max()), 1),
            cells=_swath_cells(arr[:, :2], 72.0),
        )

    sfrm_floors: dict[str, dict] = {}
    for fl, pts in sorted(sfrm_floor_pts.items()):
        arr = np.asarray(pts, float)
        sfrm_floors[str(fl)] = dict(
            n_pts=len(pts),
            x_min=round(float(arr[:, 0].min()), 1), x_max=round(float(arr[:, 0].max()), 1),
            y_min=round(float(arr[:, 1].min()), 1), y_max=round(float(arr[:, 1].max()), 1),
            cells=_swath_cells(arr[:, :2], 72.0),
        )

    return dict(
        tower=tower,
        level=level,
        trajectory=p,
        perim_damage={cid: {str(k): v for k, v in fls.items()} for cid, fls in sorted(perim_classified.items())},
        core_damage={cid: {str(k): v for k, v in fls.items()} for cid, fls in sorted(core_classified.items())},
        perim_summary=p_sum,
        core_summary=c_sum,
        destroyed_floors=destroyed_floors,
        sfrm_stripped_floors=sfrm_floors,
        sfrm_stripped_core_cols=sorted(sfrm_core_stripped),
        far_wall_exits=far_wall_exits,
        tot_ke_initial_kip_ft=round(tot_ke0_kip_ft, 1),
        tot_ke_exit_kip_ft=round(tot_ke_res_core_exit, 1),
    )
