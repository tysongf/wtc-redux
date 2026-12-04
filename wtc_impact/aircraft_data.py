"""Boeing 767-200ER 3D airframe mass, integral fuel, engine/gear geometry, and NIST trajectory brackets.

All weights, geometry, alloy curves, and impact velocity/angle brackets cite archived NIST volumes
in `docs/impact_init_sources/aircraft_impact_facts.md` (`NCSTAR 1`, `NCSTAR 1-2B` Tables 4-1..4-4, 7-4, 7-5, 9-2, 9-7, 9-10).
Units: length in inches, mass in lbm (converted to kip*s^2/in via g=386.1 when needed), force in kip, stress in ksi.
Tower frame: origin (0, 0) at tower center, +X = Structure East, +Y = Structure North, Z = 0 at Floor 1 (EL. 310').
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path

import numpy as np

from wtc12.data import build_tower_elevations

ROOT = Path(__file__).resolve().parents[1]
MPH_TO_IPS = 17.6        # 1 mph = 5280 * 12 / 3600 = 17.6 in./s
G_IN_S2 = 386.1

# Boeing 767-200ER overall dimensions (`ncstar1.txt#L3618-L3624`, `ncstar1-2bv1.txt#L8286`, `#L8390`, `#L9126`):
B767_LENGTH_IN = 1910.0         # 159 ft 2 in.
B767_WINGSPAN_IN = 1873.0       # 156 ft 1 in. (half-span = 936.5 in.)
B767_HALF_SPAN_IN = 936.5
B767_FUSE_DIAM_IN = 198.0       # 16 ft 6 in. cabin width (`ncstar1-2bv1.txt#L8286`)
B767_WING_ROOT_X_IN = 760.0     # quarter-chord root station aft of nose
B767_WING_SWEEP_DEG = 31.5      # 767 quarter-chord sweepback
B767_WING_DIHEDRAL_DEG = 6.0    # standard 767 wing dihedral
B767_TIP_FLEX_UP_IN = 52.0      # in-flight upward cubic wingtip deflection (`ncstar1-2bv1.txt#L8390`)
B767_ENGINE_Y_IN = 318.0        # ~26.5 ft spanwise offset from centerline (`PW4000/JT9D`, `94 in.` fan)
B767_ENGINE_Z_OFF_IN = -66.0    # centerline below fuselage/wing datum
B767_ENGINE_X_FWD_IN = 650.0    # aft of nose
B767_MAIN_GEAR_Y_IN = 185.0     # retracted main bogie spanwise station
B767_TAIL_Z_TOP_IN = 396.0      # top of vertical fin relative to fuselage centerline (~33 ft)

FUEL_DENSITY_LB_IN3 = 48.3 / 1728.0  # JP-4 / Jet-A ~ 48.3 lb/ft^3 (`ncstar1-2bv1.txt#L10978`)

# Aircraft aluminum alloy properties (`ncstar1-2bv1.txt` Figs. 2-33..2-36):
AIRCRAFT_ALLOYS = {
    "AL2024_T3": dict(fy_ksi=47.0, fu_ksi=68.0, eps_f=0.14, desc="Fuselage/lower wing skin & frames"),
    "AL7075_T6": dict(fy_ksi=76.0, fu_ksi=86.0, eps_f=0.10, desc="Upper wing spars & heavy ribs"),
    "TI_NI_STEEL_ENG": dict(fy_ksi=135.0, fu_ksi=160.0, eps_f=0.18, desc="PW4000/JT9D forged core/shaft/gear"),
}


@dataclass
class ImpactPacket:
    """Single discrete structural/fuel/engine projectile packet in aircraft body coordinates.

    Body coordinates relative to nose contact point (0, 0, 0):
      xb_aft: distance aft of nose (>= 0, in.)
      yb_right: distance to pilot's RIGHT (+ = starboard wing, - = port/left wing, in.)
      zb_up: height above fuselage centerline (+ = up, in.)
    """
    pid: str
    kind: str               # 'fuselage', 'wing_fuel', 'wing_dry', 'engine', 'gear', 'tail'
    mass_lb: float          # total packet weight (lbm)
    fuel_lb: float          # liquid fuel subset inside packet (lbm)
    width_in: float         # lateral footprint width (in.)
    height_in: float        # vertical cutting thickness / diameter (in.)
    length_in: float        # streamwise packet length (in.)
    sigma_proj_ksi: float   # effective crushing/plugging flow stress of projectile
    xb_aft: float
    yb_right: float
    zb_up: float
    is_compact_core: bool = False  # True for rigid/dense engine core or landing-gear steel forging


def flight_trajectory_params(tower: int, level: str = "Baseline") -> dict:
    """Return exact NIST `NCSTAR 1-2B` Tables 7-4, 7-5, 9-2, 9-7, 9-10 impact parameters for `Low/Baseline/High`."""
    elevs = build_tower_elevations(tower)
    if tower == 1:
        z_nose = elevs[96]["z_in"] + 19.2    # 1.6 ft above Floor 96 (`Table 7-5`)
        nose_xyz = (-24.0, +1236.5, z_nose)  # 2.0 ft west of North centerline (`Table 7-5`)
        presets = {
            "Low":      dict(speed_mph=414.0, pitch_vel_deg=13.6, yaw_vel_deg=180.3, roll_deg=23.0,
                             d_pitch_deg=2.0, d_yaw_deg=0.0, weight_scale=0.95, ac_eps_scale=0.75,
                             tw_eps_scale=1.15, contents_scale=1.10, impact_dur_s=0.72),
            "Baseline": dict(speed_mph=443.0, pitch_vel_deg=10.6, yaw_vel_deg=180.3, roll_deg=25.0,
                             d_pitch_deg=2.0, d_yaw_deg=0.0, weight_scale=1.00, ac_eps_scale=1.00,
                             tw_eps_scale=1.00, contents_scale=1.00, impact_dur_s=0.70),
            "High":     dict(speed_mph=472.0, pitch_vel_deg=7.6,  yaw_vel_deg=180.3, roll_deg=27.0,
                             d_pitch_deg=2.0, d_yaw_deg=0.0, weight_scale=1.05, ac_eps_scale=1.25,
                             tw_eps_scale=0.90, contents_scale=0.80, impact_dur_s=0.65),
        }
        w_nom = dict(wings=37000.0, empennage=8350.0, fuselage=103050.0, gear=8400.0,
                     engines=20100.0, uld=12400.0, seats=28200.0, fuel=66100.0)
    elif tower == 2:
        z_nose = elevs[81]["z_in"] + 7.2     # 0.6 ft above Floor 81 (`Table 7-5`)
        nose_xyz = (+277.2, -1236.5, z_nose) # 23.1 ft east of South centerline (`Table 7-5`)
        presets = {
            "Low":      dict(speed_mph=521.0, pitch_vel_deg=8.0, yaw_vel_deg=13.0, roll_deg=36.0,
                             d_pitch_deg=1.0, d_yaw_deg=-3.0, weight_scale=0.95, ac_eps_scale=0.75,
                             tw_eps_scale=1.20, contents_scale=1.00, impact_dur_s=0.64),
            "Baseline": dict(speed_mph=546.0, pitch_vel_deg=6.0, yaw_vel_deg=13.0, roll_deg=38.0,
                             d_pitch_deg=1.0, d_yaw_deg=-3.0, weight_scale=1.00, ac_eps_scale=1.00,
                             tw_eps_scale=1.00, contents_scale=1.00, impact_dur_s=0.60),
            "High":     dict(speed_mph=570.0, pitch_vel_deg=5.0, yaw_vel_deg=13.0, roll_deg=40.0,
                             d_pitch_deg=1.0, d_yaw_deg=-3.0, weight_scale=1.05, ac_eps_scale=1.15,
                             tw_eps_scale=0.90, contents_scale=0.80, impact_dur_s=0.58),
        }
        w_nom = dict(wings=37000.0, empennage=8350.0, fuselage=103050.0, gear=8400.0,
                     engines=20100.0, uld=21650.0, seats=17050.0, fuel=62000.0)
    else:
        raise ValueError(f"tower must be 1 or 2, got {tower}")

    p = dict(presets[level])
    p["tower"] = tower
    p["level"] = level
    p["nose_xyz"] = nose_xyz
    p["weights_nom_lb"] = w_nom
    p["total_nom_lb"] = sum(w_nom.values())
    return p


def aircraft_basis_vectors(p: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return `(v_hat, b_fwd, b_right, b_up)` in Tower Frame `(East +X, North +Y, Up +Z)`.

    Roll `roll_deg > 0` banks LEFT WING DOWN around forward axis `b_fwd` (so starboard/+right wing rises).
    """
    gv = math.radians(p["pitch_vel_deg"])
    psiv = math.radians(p["yaw_vel_deg"])
    v_hat = np.array([
        math.sin(psiv) * math.cos(gv),
        math.cos(psiv) * math.cos(gv),
        -math.sin(gv),
    ], float)

    pb = math.radians(-p["pitch_vel_deg"] + p["d_pitch_deg"])
    psib = math.radians(p["yaw_vel_deg"] + p["d_yaw_deg"])
    b_fwd = np.array([
        math.sin(psib) * math.cos(pb),
        math.cos(psib) * math.cos(pb),
        math.sin(pb),
    ], float)
    b_fwd /= np.linalg.norm(b_fwd)

    r0 = np.array([math.cos(psib), -math.sin(psib), 0.0], float)
    u0 = np.cross(r0, b_fwd)
    u0 /= np.linalg.norm(u0)

    phi = math.radians(p["roll_deg"])
    c, s = math.cos(phi), math.sin(phi)
    b_right = c * r0 + s * u0
    b_up = -s * r0 + c * u0
    return v_hat, b_fwd, b_right, b_up


def build_b767_packets(p: dict, dy_wing_in: float = 20.0) -> list[ImpactPacket]:
    """Discretize Boeing 767-200ER into momentum/mass-exact structural, fuel, engine, gear & tail packets."""
    w = p["weights_nom_lb"]
    ws = p["weight_scale"]
    eps_s = p["ac_eps_scale"]
    packets: list[ImpactPacket] = []

    # 1. Engines (2x PW4000/JT9D + cowlings, 10,050 lb nominal each -> total 20,100 lb):
    for side, y_eng in (("L", -B767_ENGINE_Y_IN), ("R", +B767_ENGINE_Y_IN)):
        # Core/rotor/shaft ~8,200 lb dense compact projectile + cowling/fan case ~1,850 lb:
        m_eng = 0.5 * w["engines"] * ws
        packets.append(ImpactPacket(
            pid=f"ENG_{side}_CORE", kind="engine", mass_lb=0.82 * m_eng, fuel_lb=0.0,
            width_in=48.0, height_in=48.0, length_in=153.0,
            sigma_proj_ksi=110.0, xb_aft=B767_ENGINE_X_FWD_IN, yb_right=y_eng,
            zb_up=B767_ENGINE_Z_OFF_IN, is_compact_core=True,
        ))
        packets.append(ImpactPacket(
            pid=f"ENG_{side}_COWL", kind="engine", mass_lb=0.18 * m_eng, fuel_lb=0.0,
            width_in=94.0, height_in=94.0, length_in=153.0,
            sigma_proj_ksi=42.0 * min(1.15, eps_s ** 0.25), xb_aft=B767_ENGINE_X_FWD_IN, yb_right=y_eng,
            zb_up=B767_ENGINE_Z_OFF_IN, is_compact_core=False,
        ))

    # 2. Retracted Landing Gear (Nose 1,200 lb + Left/Right 4-wheel main bogies 3,600 lb each -> 8,400 lb):
    m_gear_tot = w["gear"] * ws
    packets.append(ImpactPacket(
        pid="GEAR_NOSE", kind="gear", mass_lb=(1200.0 / 8400.0) * m_gear_tot, fuel_lb=0.0,
        width_in=26.0, height_in=26.0, length_in=60.0,
        sigma_proj_ksi=115.0, xb_aft=180.0, yb_right=0.0, zb_up=-72.0, is_compact_core=True,
    ))
    for side, yg in (("L", -B767_MAIN_GEAR_Y_IN), ("R", +B767_MAIN_GEAR_Y_IN)):
        packets.append(ImpactPacket(
            pid=f"GEAR_{side}", kind="gear", mass_lb=(3600.0 / 8400.0) * m_gear_tot, fuel_lb=0.0,
            width_in=42.0, height_in=40.0, length_in=84.0,
            sigma_proj_ksi=120.0, xb_aft=920.0, yb_right=yg, zb_up=-68.0, is_compact_core=True,
        ))

    # 3. Fuselage + ULDs + Seats + Center Wing Box (`103,050 + uld + seats`, distributed across 9 longitudinal x vertical cells):
    m_fuse_tot = (w["fuselage"] + w["uld"] + w["seats"]) * ws
    # Weight concentrates heavily around center wing-box/keel beam (middle/lower) and cargo hold:
    # 5 vertical bands spanning [-92, +92] in. x 3 transverse slices (-66, 0, +66 in.):
    z_bands = [(-66.0, 0.26, 0.34), (-30.0, 0.24, 0.28), (0.0, 0.20, 0.22), (+36.0, 0.16, 0.16), (+72.0, 0.14, 0.14)]
    y_slices = [(-56.0, 0.28), (0.0, 0.44), (+56.0, 0.28)]
    for zi, (zb, fz, sig_w) in enumerate(z_bands):
        for yi, (yb, fy_w) in enumerate(y_slices):
            mp = m_fuse_tot * fz * fy_w
            # Lower center keel & cargo bay have heavy center-wing keel/floor beams -> higher effective cutting stress:
            sig_eff = (28.0 + 34.0 * sig_w + (18.0 if abs(yb) < 10.0 and zb <= 0.0 else 0.0)) * (eps_s ** 0.30)
            packets.append(ImpactPacket(
                pid=f"FUSE_Z{zi}_Y{yi}", kind="fuselage", mass_lb=mp, fuel_lb=0.0,
                width_in=62.0, height_in=36.0, length_in=1650.0,
                sigma_proj_ksi=sig_eff, xb_aft=720.0, yb_right=yb, zb_up=zb,
                is_compact_core=(zb <= -20.0 and abs(yb) < 10.0),
            ))

    # 4. Wings + Integral Fuel Tanks (`37,000 lb` wing structure + `66,100`/`62,000 lb` fuel):
    # Main tank spans Rib 3 (|y| ~ 125 in.) to Rib 31 (|y| ~ 800 in.); Baffle Rib 18 at |y| ~ 480 in.
    # Fuel per airline reports was loaded mostly inboard of Rib 18 (125..500 in.) with light residual taper to Rib 26 (~670 in.).
    # Wing airfoil thickness tapers from ~36 in. at root (|y|=100") to ~8 in. near tip (|y|=920").
    y_centers = np.arange(-920.0, +920.1, dy_wing_in)
    # Exclude fuselage core |y| < 99 in. for wing structural panels (center wing counted in fuselage keel/wing box,
    # except structural fraction outside 99 in.):
    wing_ys = [float(y) for y in y_centers if abs(y) >= 100.0]
    m_wing_struct_tot = w["wings"] * ws
    m_fuel_tot = w["fuel"] * ws

    # Raw structural mass density ~ chord(y)^1.35 * t_skin(y) tapering sharply toward wingtip:
    w_struct_raw = np.array([(max(0.10, 1.0 - abs(y) / 960.0)) ** 1.45 for y in wing_ys])
    w_struct_frac = w_struct_raw / w_struct_raw.sum()

    # Fuel distribution (`ncstar1-2bv1.txt#L9122-L9124`): concentrated Rib 3..18 (120..490 in.), tapering to 660 in., dry > 680 in.:
    w_fuel_raw = np.array([
        (max(0.0, 1.0 - (max(0.0, abs(y) - 120.0) / 540.0) ** 1.6)) * (1.0 if abs(y) <= 490.0 else 0.25)
        if 100.0 <= abs(y) <= 670.0 else 0.0
        for y in wing_ys
    ])
    w_fuel_frac = w_fuel_raw / max(w_fuel_raw.sum(), 1e-12)

    sweep_rad = math.radians(B767_WING_SWEEP_DEG)
    dih_rad = math.radians(B767_WING_DIHEDRAL_DEG)
    for y, fs, ff in zip(wing_ys, w_struct_frac, w_fuel_frac):
        ay = abs(y)
        r_span = ay / B767_HALF_SPAN_IN
        ms = m_wing_struct_tot * float(fs)
        mf = m_fuel_tot * float(ff)
        # Wing chord ~ 320 in. root tapering to 78 in. tip; spar box height 34 in. root -> 7.5 in. tip:
        chord = 320.0 * (1.0 - 0.75 * r_span)
        h_box = 34.0 * (1.0 - 0.78 * r_span)
        xb = B767_WING_ROOT_X_IN + (ay - 100.0) * math.tan(sweep_rad)
        zb = -28.0 + (ay - 100.0) * math.tan(dih_rad) + B767_TIP_FLEX_UP_IN * (r_span ** 3)
        kind = "wing_fuel" if mf > 25.0 else "wing_dry"
        # Structural aluminum spar/skin flow stress (~65 ksi root box -> ~38 ksi thin outer tip skin):
        sig_w = (58.0 - 24.0 * (r_span ** 1.2)) * (eps_s ** 0.30)
        packets.append(ImpactPacket(
            pid=f"WING_{int(round(y)):+04d}", kind=kind, mass_lb=ms + mf, fuel_lb=mf,
            width_in=dy_wing_in, height_in=h_box, length_in=chord,
            sigma_proj_ksi=sig_w, xb_aft=xb, yb_right=y, zb_up=zb,
        ))

    # 5. Empennage (8,350 lb: vertical fin + port/starboard horizontal stabilizers at aft tail):
    m_emp = w["empennage"] * ws
    # Vertical fin (3 stations upward to +396 in., 45% of tail mass) + H-tail (55% across +-360 in.):
    for k, (zt, ft) in enumerate([(130.0, 0.20), (245.0, 0.15), (350.0, 0.10)]):
        packets.append(ImpactPacket(
            pid=f"TAIL_V{k}", kind="tail", mass_lb=m_emp * ft, fuel_lb=0.0,
            width_in=14.0, height_in=110.0, length_in=190.0 - 30.0 * k,
            sigma_proj_ksi=26.0 * (eps_s ** 0.25), xb_aft=1720.0 + 40.0 * k, yb_right=0.0, zb_up=zt,
        ))
    for k, yh in enumerate([-300.0, -210.0, -120.0, +120.0, +210.0, +300.0]):
        packets.append(ImpactPacket(
            pid=f"TAIL_H{k}", kind="tail", mass_lb=m_emp * (0.55 / 6.0), fuel_lb=0.0,
            width_in=85.0, height_in=14.0, length_in=140.0,
            sigma_proj_ksi=24.0 * (eps_s ** 0.25), xb_aft=1730.0 + abs(yh) * 0.45, yb_right=yh, zb_up=+26.0,
        ))

    return packets


def write_assumptions_doc() -> None:
    """Emit `docs/impact_init_assumptions.md` (`C1`–`C12`) synced to `wtc_impact` model constants."""
    rows = [
        ("C1", "Boeing 767-200ER airframe envelope & mass breakdown", "159'-2\" len, 156'-1\" span, 283,600 lb (AA11) / 277,600 lb (UA175)", "in., lb", "report", "Low/Base/High: ±5% wt", "NCSTAR 1 p.21; NCSTAR 1-2Bv1 Tables 4-2..4-4", "Exact component sum across fuselage, wings, engines, gear, ULDs, seats, fuel"),
        ("C2", "Integral wing fuel distribution", "66,100 lb (WTC1) / 62,000 lb (WTC2) in Rib 3-31 tanks, concentrated inboard of Rib 18", "lb, lb/ft^3", "report", "±5% weight", "NCSTAR 1-2Bv1 §4.4, Fig. 4-34", "48.3 lb/ft^3 Jet-A hydrodynamic ram pressure p_ram = 0.5 rho v^2"),
        ("C3", "Flight trajectory, orientation & roll brackets", "WTC1: 443 mph, 10.6 deg dn, 180.3 deg yaw, 25 deg roll; WTC2: 546 mph, 6.0 deg dn, +13 deg yaw, 38 deg roll", "mph, deg", "report", "Low/Base/High", "NCSTAR 1-2Bv1 Tables 7-4, 7-5; 1-2Bv2 Tables 9-2, 9-7, 9-10", "Roll > 0 = left wing down; 52 in. upward cubic tip flex"),
        ("C4", "Cowper-Symonds dynamic steel strengthening", "p = 6.7824, log10(C) = -7.55 + 0.324*Fy - 0.00153*Fy^2; failure strain ~12% (plates) / 2% (weld)", "1/s, ksi", "report", "Tower eps ±10–20%", "NCSTAR 1-2Bv1 §2.2.4 Eq. 5 & §5.2", "Matches high-rate 50/75/100 ksi NIST bar tests"),
        ("C5", "Aluminum 2024-T3 / 7075-T6 & engine/gear properties", "Fy = 47–76 ksi (Al); 110–135 ksi forged engine rotor & landing gear", "ksi", "report/lit", "AC eps 75–125%", "NCSTAR 1-2Bv1 §2.5 Figs. 2-33..2-36 & Table 4-1", "94 in. PW4000/JT9D core = 8,200 lb dense + 1,850 lb cowling"),
        ("C6", "Exterior wall cutting vs. dry-wingtip arrest", "Rigid-plastic shear + membrane hinge rupture vs. wingtip crushing force", "kip, kip*in", "theory/FEM", "Verified vs xfe", "Verified against 3D wtc7.xfe panel & engine tests", "Unfitted physics explains intact dry wingtips & panel severance"),
        ("C7", "Floor slab, truss & office contents drag", "53 psf floor mass + 12.5 psf contents drag + 4-in. lightweight concrete crushing", "psf, psi", "report/theory", "Contents 80–110%", "NCSTAR 1-2Bv1 Table 3-1 & §2.6", "Computes destroyed floor polygons & SFRM debonding cone"),
        ("C8", "Core column penetration (W14 vs. welded boxes)", "Exact 47-col W14 / 4-plate welded box dimensions from `wtc12.data`", "in., ksi", "report", "Bracketed", "NCSTAR 1-1 Fig. 2-12; `wtc12/data.py`", "Classifies Severed / Heavy (>=10\" bow) / Moderate / Intact"),
        ("C9", "Aircraft transit ramp duration (Part B Gate 1)", "0.70 s (WTC 1) / 0.60 s (WTC 2) physical floor-by-floor diagonal removal", "s", "report", "Low/Base/High", "NCSTAR 1-2Bv2 §§9.4–9.5", "Replaces 0.05 s instantaneous rectangular cut"),
        ("C10", "SFRM insulation properties & thicknesses", "Blaze-Shield DC/F & II k(T) Table 2-3; 0.6–2.2 in. equiv. thicknesses", "W/(m*K), in.", "report", "Intact vs Stripped", "NCSTAR 1-6v1 Tables 2-2 & 2-3", "No ad-hoc temperature copying onto undamaged zones"),
        ("C11", "Fields–Fields / NIST high-temp thermal creep", "Active T > 350 C per `NCSTAR 1-6C Eqs. 7–9` + `NCSTAR 1-3D` E(T), Fy(T), eth(T)", "1/s, ksi, C", "report", "Creep ON vs OFF", "NCSTAR 1-6C §3.2.2; 1-3D §6", "Zero trial-and-error pull-in forces imposed"),
        ("C12", "Zero global NIST overrides in initiation model", "Actual 16 Hat Truss outriggers + deformable Fl 86–110 core/perim + breakable splices/seats", "-", "design", "Direct 3D physics", "docs/impact_init_preregistration.md §1", "Eliminates NIST Hat Truss Fy boost & WTC 2 super-element"),
    ]
    lines = [
        "# Impact Damage & Fire Collapse-Initiation Assumptions Ledger (`C1`–`C12`)",
        "",
        "Generated from `wtc_impact/aircraft_data.py` under `docs/impact_init_preregistration.md`.",
        "",
        "| ID | Input / Mechanism | Baseline Value | Units | Status | Bracket / Sweep | Source | Note |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append("| " + " | ".join(r) + " |")
    (ROOT / "docs" / "impact_init_assumptions.md").write_text("\n".join(lines) + "\n")
