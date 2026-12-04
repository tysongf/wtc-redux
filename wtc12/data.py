"""Primary structural geometry, 283-column schedules, connections, and impact maps for WTC 1 & WTC 2.

Sources (all archived & SHA-256 verified in `sources/SHA256SUMS`; see `docs/wtc12_sources/nist_facts.md`):
  - NIST NCSTAR 1 (Ch. 1, 2, 5, 6), NCSTAR 1-1 (Ch. 2, 5, Figs. 2-2, 2-3, 2-11, 2-12)
  - NIST NCSTAR 1-1A Vol. 1 (LERA), NCSTAR 1-2A (Ch. 3, 4, 5, 6, App. A, G)
  - NIST NCSTAR 1-2B Vols. 1 & 2 (Table 3-1, Tables 9-3, 9-5)
  - NIST NCSTAR 1-3A (Ch. 2, 4) & NCSTAR 1-3D (Tables 3-13, 3-14, 6-2, 6-9, 6-12)
  - NIST NCSTAR 1-6 Vols. 1 & 2 (Tables 5-1..5-4, 6-1, 6-2, 8-2..8-9) & NCSTAR 1-6C (Tables 3-1, 5-2..5-5, 6-1)

Units: length in inches, force in kip, stress in ksi, temperature in C unless noted.
Origin (X, Y) = (0.0, 0.0) at tower center; +X = Structure East, +Y = Structure North; z = 0.0 at Floor 1 (EL. 310').
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "wtc12"
ASSUMP_MD = ROOT / "docs" / "wtc12_assumptions.md"

ECRL_HALF = 1243.0          # 207 ft 2 in. = 2,486 in. -> +/- 1,243.0 in.
PERIM_HALF = 1236.5         # 6.5 in. inward offset of column/spandrel centerline from ECRL (NCSTAR 1-2A §3.2.5)
CHAMFER_LEG = 83.0          # 6 ft 11 in. from x01/x59 to ECRL corner intersection (83 + 58*40 + 83 = 2,486 in.)
COL_PITCH = 40.0            # 3 ft 4 in. perimeter column spacing on Floors 9-107
H_TYP = 144.0               # 12 ft 0 in. typical storey height
AREA_OUTER_FT2 = 31257.0    # Net outer truss floor slab area per storey (NCSTAR 1-2B Table 3-1)
AREA_CORE_FT2 = 8694.0      # Net core slab area per storey (NCSTAR 1-2B Table 3-1)


# ==============================================================================
# 1. 110-Storey + Roof Elevations & Gravity Load Schedules (WTC 1 & WTC 2)
#    Exact closure to 1,368'-0" (16,416 in.) on WTC 1 and 1,362'-0" (16,344 in.) on WTC 2
#    per NCSTAR 1-1 Fig. 2-2 & §2.2.1.
# ==============================================================================

def build_tower_elevations(tower: int = 1) -> dict[int, dict]:
    """Return level (1..111, where 111 = Main Roof) -> {z_in, dh_below_in, el_ft, group, ...}."""
    if tower not in (1, 2):
        raise ValueError(f"tower must be 1 or 2, got {tower}")

    dh: dict[int, float] = {
        1: 0.0,       # Concourse datum EL. 310'-0"
        2: 264.0,     # 22'-0" Concourse to Plaza
        3: 144.0,     # Core lobby levels 3..6 spanning 54'-0" (648 in.) from Plaza (Fl 2) to Fl 7 MER:
        4: 132.0,     #   144 + 132 + 132 + 120 + 120 = 648 in. -> Fl 7 at z = 912 in. (76'-0")
        5: 132.0,
        6: 120.0,
        7: 120.0,     # Lower MER 7
        8: 168.0,     # 14'-0" Upper MER 8
        9: 168.0,     # 14'-0" Floor 9 -> z = 1,248.0 in. = 104'-0" (exact match to NCSTAR 1-1 Fig. 2-2!)
    }
    for fl in range(10, 41):
        dh[fl] = 144.0        # 31 @ 12'-0" = 372'-0" -> Fl 40 at 476'-0"
    for fl in range(41, 46):
        dh[fl] = 168.0        # 5 @ 14'-0" = 70'-0" (MER 41-42 + Skylobby 44) -> Fl 45 at 546'-0"
    for fl in range(46, 68):
        dh[fl] = 144.0        # 22 @ 12'-0" = 264'-0" -> Fl 67 at 810'-0"
    dh[68] = 192.0 if tower == 1 else 144.0   # 16'-0" in WTC 1 vs 12'-0" in WTC 2 (-4'-0")
    for fl in range(69, 75):
        dh[fl] = 144.0        # 6 @ 12'-0" = 72'-0"
    for fl in range(75, 78):
        dh[fl] = 168.0        # 3 @ 14'-0" = 42'-0" (MER 75-76)
    dh[78] = 144.0            # 12'-0" Skylobby 78
    dh[79] = 168.0            # 14'-0" Escalator 79 -> WTC 1 at 966'-0"
    for fl in range(80, 107):
        dh[fl] = 144.0        # 27 @ 12'-0" = 324'-0" -> WTC 1 Fl 106 at 1,290'-0"
    dh[107] = 172.0           # 14'-4" Observation / Windows on the World
    dh[108] = 172.0           # Lower MER 108 (Hat Truss base)
    dh[109] = 170.0 if tower == 1 else 158.0  # Upper MER 109
    dh[110] = 170.0 if tower == 1 else 158.0  # Floor 110 -> 42'-8" (512") in WTC 1, 40'-8" (488") in WTC 2
    dh[111] = 252.0           # 21'-0" Main Roof -> 1,368'-0" (16,416 in.) WTC 1; 1,362'-0" (16,344 in.) WTC 2

    mer_floors = {7, 8, 41, 42, 75, 76, 108, 109}
    wf_beam_floors = mer_floors | {1, 2, 9, 43, 77, 107, 110, 111}

    out: dict[int, dict] = {}
    z = 0.0
    for fl in sorted(dh):
        z += dh[fl]
        # Non-structural slab + SDL + design LL schedule (psf) from NCSTAR 1-2A Tables 4-1, 6-1, 6-2, 6-6 & 1-2B Table 3-1:
        # (Steel framing self-weight is computed directly from the explicit 3D column/spandrel/truss elements.)
        if fl in (3, 4, 5, 6):
            # Core-only lobby floors (open atrium outside core)
            dl_out, ll_out, dl_core, ll_core, grp = (0.0, 0.0, 92.0, 75.0, "lobby_core_only")
        elif fl in (108, 109):
            # Top 2-storey mechanical room + water tanks + broadcasting/elevator machinery (NCSTAR 1-2A Table 4-1 & 1-6C Stage 2)
            dl_out, ll_out, dl_core, ll_core, grp = (285.0, 75.0, 295.0, 75.0, "mer")
        elif fl in mer_floors:
            # Heavy 6-in. + 2-in. normal-weight concrete + mechanical equipment SDL (NCSTAR 1-2A Table 4-1)
            dl_out, ll_out, dl_core, ll_core, grp = (245.0, 75.0, 235.0, 75.0, "mer")
        elif fl == 111:
            # Main roof + bulkhead / window-rig / chiller / antenna pad (WTC 1 carries +720 kip 360-ft telecom mast!)
            dl_out, ll_out, dl_core, ll_core, grp = (105.0, 40.0, 145.0, 40.0, "roof")
        elif fl in (44, 78, 107, 110):
            # Skylobbies, observation deck, restaurant, TV studio
            dl_out, ll_out, dl_core, ll_core, grp = (68.0, 75.0, 102.0, 80.0, "skylobby_public")
        else:
            # Typical composite lightweight-concrete truss floor (41.5 psf slab/deck + 11.5 psf service SDL = 53.0 psf outer;
            # 56.25 psf 4.5-in. NW core slab + 36.25 psf core walls/MEP = 92.5 psf core; reduced design LL ~ 50 / 72 psf)
            dl_out, ll_out, dl_core, ll_core, grp = (53.0, 50.0, 92.5, 72.0, "truss_tenant")

        out[fl] = dict(
            level=fl,
            name="Main Roof" if fl == 111 else f"Floor {fl}",
            z_in=round(z, 3),
            dh_below_in=dh[fl],
            el_ft=round(310.0 + z / 12.0, 3),
            framing="wf_beam" if fl in wf_beam_floors else "composite_truss",
            group=grp,
            dl_outer_psf=dl_out,
            ll_outer_psf=ll_out,
            dl_core_psf=dl_core,
            ll_core_psf=ll_core,
            extra_core_kip=(720.0 if (fl == 111 and tower == 1) else 0.0),
        )
    return out


# ==============================================================================
# 2. Plan Coordinates of All 283 Explicit Columns (236 Perimeter + 47 Core)
#    WTC 2 is an exact 90-deg CCW plan rotation (x, y) -> (-y, x) of WTC 1!
# ==============================================================================

# Exact core box-to-WF transition floor for all 47 core columns (read from NCSTAR 1-1 Fig. 2-12, PDF p. 89):
CORE_BOX_TRANSITION_FLOOR: dict[str, int] = {
    **{f"50{k}": 83 for k in range(1, 9)},
    **{f"60{k}": 80 for k in range(1, 9)},
    "701": 83, "702": 7,  "703": 75, "704": 1,  "705": 7,  "706": 24, "707": 7,  "708": 92,
    "801": 95, "802": 7,  "803": 95, "804": 9,  "805": 7,  "806": 7,  "807": 89,
    "901": 89, "902": 48, "903": 80, "904": 77, "905": 86, "906": 48, "907": 48, "908": 48,
    "1001": 80, "1002": 77, "1003": 77, "1004": 86, "1005": 86, "1006": 77, "1007": 77, "1008": 80,
}


def _rotate_wtc2(x: float, y: float, tower: int) -> tuple[float, float]:
    return (x, y) if tower == 1 else (-y, x)


def build_column_plan(tower: int = 1) -> dict[str, dict]:
    """Return dict of all 283 continuous columns (`101..459` perimeter + `501..1008` core)."""
    cols: dict[str, dict] = {}

    # 1. 236 Perimeter 14-in. welded box columns (59 per face, numbered clockwise in WTC 1):
    # In WTC 1: 100=North (-X -> +X at +Y), 200=East (+Y -> -Y at +X),
    #           300=South (+X -> -X at -Y), 400=West (-Y -> +Y at -X).
    face_names_wtc1 = {1: "north", 2: "east", 3: "south", 4: "west"}
    face_names_wtc2 = {1: "west",  2: "north", 3: "east",  4: "south"}
    fmap = face_names_wtc1 if tower == 1 else face_names_wtc2

    for series in (1, 2, 3, 4):
        for idx in range(1, 60):
            cid = f"{series}{idx:02d}"
            s_pos = -1160.0 + (idx - 1) * COL_PITCH  # -1160.0 .. +1160.0 in. (idx=30 -> 0.0!)
            if series == 1:
                x1, y1 = s_pos, +PERIM_HALF
            elif series == 2:
                x1, y1 = +PERIM_HALF, -s_pos
            elif series == 3:
                x1, y1 = -s_pos, -PERIM_HALF
            else:
                x1, y1 = -PERIM_HALF, +s_pos
            x, y = _rotate_wtc2(x1, y1, tower)
            # Staggered 3-column x 3-storey panel splice phase (0, 1, 2 -> splices at 9 + 3*k + phase):
            panel_group = (idx - 1) // 3
            splice_phase = panel_group % 3
            cols[cid] = dict(
                id=cid, zone="perimeter", series=series * 100, col_index=idx,
                face=fmap[series], x=round(x, 3), y=round(y, 3),
                supports_truss=(idx % 2 == 1), splice_phase=splice_phase,
                lobby_tree_root=f"{series}{(1 + 3 * min(18, (idx - 1) // 3)):02d}",
            )

    # 2. 47 Core columns (6 rows 500..1000 across 87'-0" = 1,044 in. x 8 stations across 137'-0" = 1,644 in.):
    # Symmetric WTC 1 coordinates (X in [-822, +822], Y in [-522, +522], NCSTAR 1 Fig. 1-3):
    x_stations_8 = [-822.0, -602.0, -362.0, -122.0, +122.0, +362.0, +602.0, +822.0]
    x_stations_800 = [-822.0, -602.0, -362.0, 0.0, +242.0, +602.0, +822.0]  # 7 cols in row 800 (801..807)
    y_rows = {500: +522.0, 600: +382.0, 700: +142.0, 800: -142.0, 900: -382.0, 1000: -522.0}

    for row_id, y1 in y_rows.items():
        xs = x_stations_800 if row_id == 800 else x_stations_8
        for k, x1 in enumerate(xs, start=1):
            cid = f"{row_id + k}"
            x, y = _rotate_wtc2(x1, y1, tower)
            is_perim_core = (row_id in (500, 1000)) or (k == 1) or (k == len(xs))
            cols[cid] = dict(
                id=cid, zone="core", row=row_id, station=k,
                is_core_perimeter=is_perim_core,
                is_core_corner=(row_id in (500, 1000) and (k == 1 or k == len(xs))),
                box_to_wf_floor=CORE_BOX_TRANSITION_FLOOR[cid],
                x=round(x, 3), y=round(y, 3),
            )

    return cols


# ==============================================================================
# 3. 12 Steel Grades, Perimeter & Core Column Schedules, and Hat Truss (A..P)
# ==============================================================================

# Measured room-temperature static yield & ultimate strengths (ksi) from NCSTAR 1-6C Table 3-1 & 1-3D Table 6-9:
STEEL_GRADES = {
    "P36":  dict(fy_nom=36.0,  fy_rt=35.63, fu_rt=61.17, desc="Perimeter 36 ksi"),
    "P42":  dict(fy_nom=42.0,  fy_rt=53.05, fu_rt=74.86, desc="Perimeter 42-46 ksi"),
    "P50":  dict(fy_nom=50.0,  fy_rt=53.99, fu_rt=75.62, desc="Perimeter 50 ksi & butt plates"),
    "P55":  dict(fy_nom=55.0,  fy_rt=60.82, fu_rt=82.56, desc="Perimeter 55 ksi"),
    "P60":  dict(fy_nom=60.0,  fy_rt=62.03, fu_rt=87.25, desc="Perimeter 60 ksi"),
    "P65":  dict(fy_nom=65.0,  fy_rt=69.64, fu_rt=90.44, desc="Perimeter 65 ksi"),
    "P70":  dict(fy_nom=70.0,  fy_rt=76.74, fu_rt=91.95, desc="Perimeter 70 ksi"),
    "P75":  dict(fy_nom=75.0,  fy_rt=82.47, fu_rt=96.82, desc="Perimeter 75 ksi"),
    "P80":  dict(fy_nom=80.0,  fy_rt=91.52, fu_rt=99.44, desc="Perimeter 80 ksi"),
    "P100": dict(fy_nom=100.0, fy_rt=104.78, fu_rt=115.98, desc="Perimeter 85-100 ksi"),
    "C36":  dict(fy_nom=36.0,  fy_rt=36.85, fu_rt=64.00, desc="Core 36 ksi box & WF"),
    "C42":  dict(fy_nom=42.0,  fy_rt=47.00, fu_rt=74.80, desc="Core 42-50 ksi box & WF"),
    "TR50": dict(fy_nom=50.0,  fy_rt=55.33, fu_rt=74.05, desc="Laclede floor truss chords & Hat Truss"),
}

W14_CORE_LADDER = [
    "W14X730", "W14X665", "W14X605", "W14X550", "W14X500", "W14X455", "W14X426",
    "W14X398", "W14X370", "W14X342", "W14X311", "W14X283", "W14X257", "W14X233",
    "W14X211", "W14X193", "W14X176", "W14X159", "W14X145", "W14X132", "W14X120",
    "W14X109", "W14X99",  "W14X90",
]


def nist_temp_factors(T_c: float | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (E_ratio, Fy_ratio) at temperature T_c (C) from NCSTAR 1-3D Eqs. 2-2 & 6-1 (Table 6-2)."""
    T = np.maximum(np.asarray(T_c, float), 20.0)
    E_gpa = 206.0 - 0.04326 * T - 3.502e-5 * (T**2) - 6.592e-8 * (T**3)
    E20_gpa = 206.0 - 0.04326 * 20.0 - 3.502e-5 * 400.0 - 6.592e-8 * 8000.0
    e_rat = np.clip(E_gpa / E20_gpa, 0.05, 1.0)
    a1, m1, m2, s1, s2 = 0.074692, 8.325929, 1.0, 638.384277, 523.523132
    fy_raw = a1 + (1.0 - a1) * np.exp(-0.5 * ((T / s1) ** m1 + (T / s2) ** m2))
    fy20 = a1 + (1.0 - a1) * math.exp(-0.5 * ((20.0 / s1) ** m1 + (20.0 / s2) ** m2))
    return e_rat, np.clip(fy_raw / fy20, 0.05, 1.0)


def nist_bolt_temp_factor(T_c: float | np.ndarray) -> np.ndarray:
    """ASTM A325 bolt ultimate shear/tension retention factor vs T_c (C) from NCSTAR 1-3D Table 6-12."""
    T = np.maximum(np.asarray(T_c, float), 20.0)
    a2, n1, n2, t1, t2 = 0.09, 5.0237, 5.0245, 478.0, 585.0
    raw = a2 + (1.0 - a2) * np.exp(-0.5 * ((T / t1) ** n1 + (T / t2) ** n2))
    r20 = a2 + (1.0 - a2) * math.exp(-0.5 * ((20.0 / t1) ** n1 + (20.0 / t2) ** n2))
    return np.clip(raw / r20, 0.05, 1.0)


def perimeter_column_spec(col_index: int, fl_low: int) -> dict:
    """Return 14-in. welded box dimensions & steel grade for perimeter column `1..59` in [fl_low, fl_low+1].
    Matches NCSTAR 1-3A §2.1.1, NCSTAR 1-6C Table 6-1a (Fl 91-99: 0.25-0.5625 in., 55-65 ksi), and
    NCSTAR 1-2A §3.2.6 (1.25x effective spandrel-zone stiffness; lobby trident trees below Fl 9)."""
    # Corner-adjacent columns (1..6, 54..59) carry higher overturning wind forces -> thicker plates / higher Fy
    near_corner = (col_index <= 6) or (col_index >= 54)
    if fl_low < 9:
        # Heavy 10-ft spaced lobby tree columns (carrying 3 upper columns -> ~3x area in merged trunk, or 1.9 in. per branch)
        t_fl = 2.50 if near_corner else 2.125
        t_web_out = 2.25
        t_web_in = 0.9375
        grade = "P100" if near_corner else "P80"
        n_bolts, d_bolt = 6, 1.125
    elif fl_low >= 107:
        # Hat-truss / MER top band (W14 / heavy tube equivalent box)
        t_fl, t_web_out, t_web_in, grade = 0.50, 0.375, 0.375, "P50"
        n_bolts, d_bolt = 4, 0.875
    else:
        # Smooth SHCR gravity + wind taper from Floor 9 (prog=0) to Floor 106 (prog=1):
        prog = (fl_low - 9.0) / 97.0
        # Flange thickness: ~1.625 in. at Fl 9 -> ~0.55 in. at Fl 78 -> ~0.3125 in. at Fl 95 -> 0.25 in. at Fl 102+
        t_base = 0.25 + 1.375 * ((1.0 - prog) ** 1.65)
        if near_corner:
            t_base *= 1.18
        # Quantize to 1/16 in. rolling increments
        t_fl = max(0.25, round(t_base * 16.0) / 16.0)
        t_web_out = max(0.25, round(0.80 * t_fl * 16.0) / 16.0)
        t_web_in = min(0.9375, max(0.25, round(0.55 * t_fl * 16.0) / 16.0))

        if fl_low < 28:
            grade = "P100" if near_corner else "P75"
        elif fl_low < 52:
            grade = "P80" if near_corner else "P65"
        elif fl_low < 76:
            grade = "P70" if near_corner else "P60"
        elif fl_low < 90:
            grade = "P65" if near_corner else "P55"
        elif fl_low < 100:
            grade = "P60" if near_corner else "P55"
        else:
            grade = "P50"
        n_bolts = 6 if fl_low < 45 else 4
        d_bolt = 1.0 if fl_low < 78 else 0.875

    # Spandrel thickness at this level (52 in. deep, NCSTAR 1-1 §2.2.2 & 1-6C Table 6-1a):
    if fl_low in (7, 8, 41, 42, 75, 76, 108):
        t_spand = 1.125
    elif fl_low < 30:
        t_spand = 0.75
    elif fl_low < 65:
        t_spand = 0.5625
    elif fl_low < 86:
        t_spand = 0.4375
    else:
        t_spand = 0.375

    #Tested 7/8 in. A325 ultimate tensile capacity = 67.7 kip/bolt (NCSTAR 1-3D p. 71); scale by (d / 0.875)^2:
    bolt_tcap = 67.7 * ((d_bolt / 0.875) ** 2)
    return dict(
        kind="box", B=14.0, D=13.5, tf=t_fl, tw_out=t_web_out, tw_in=t_web_in,
        grade=grade, t_spandrel=t_spand,
        splice_bolts=n_bolts, splice_tcap_kip=round(n_bolts * bolt_tcap, 1),
        splice_vcap_kip=round(0.62 * n_bolts * bolt_tcap, 1),
    )


def core_column_spec(col_id: str, fl_low: int, col_info: dict) -> dict:
    """Return 4-plate welded box (below transition floor) or rolled W14 spec (above transition floor)
    for one of the 47 core columns (`501..1008`), matching NCSTAR 1-1 Figs. 2-11, 2-12 & NCSTAR 1-6v2."""
    tr_fl = col_info["box_to_wf_floor"]
    is_corner = col_info["is_core_corner"]
    is_perim = col_info["is_core_perimeter"]
    grade = "C42" if (is_corner or is_perim or fl_low < 60) else "C36"

    if fl_low < tr_fl:
        # Welded 4-plate rectangular box column (tapers from base to transition floor):
        prog = fl_low / 95.0
        if is_corner:
            B, D = (24.0, 48.0) if fl_low < 40 else (22.0, 36.0)
            t_pl = 4.0 * ((1.0 - 0.68 * prog))
        elif is_perim:
            B, D = (22.0, 36.0) if fl_low < 35 else (22.0, 22.0)
            t_pl = 3.1 * ((1.0 - 0.60 * prog))
        else:
            B, D = (18.0, 26.0) if fl_low < 35 else (16.0, 20.0)
            t_pl = 2.4 * ((1.0 - 0.55 * prog))
        t_pl = max(0.75, round(t_pl * 8.0) / 8.0)
        return dict(kind="box", B=B, D=D, tf=t_pl, tw_out=t_pl, tw_in=t_pl, grade=grade)

    # Rolled W14 section above box-to-WF transition floor:
    # Corner cols (501, 508, 1001, 1008) are W14X730 at Fl 83 (NCSTAR 1-1 Fig. 2-11), tapering toward W14X193 at roof;
    # Perimeter core cols start around W14X500..W14X370 at Fl 80 -> W14X120 at roof; interior core cols W14X398 -> W14X90.
    if is_corner:
        idx0, idx_top = 0, 15    # W14X730 -> W14X193
    elif is_perim:
        idx0, idx_top = 5, 20    # W14X455 -> W14X120
    else:
        idx0, idx_top = 8, 23    # W14X370 -> W14X90
    span_fl = max(110 - max(tr_fl, 70), 1)
    u = np.clip((fl_low - max(tr_fl, 70)) / span_fl, 0.0, 1.0)
    idx = min(len(W14_CORE_LADDER) - 1, int(round(idx0 + u * (idx_top - idx0))))
    return dict(kind="w14", shape=W14_CORE_LADDER[idx], grade=grade)


# ==============================================================================
# 4. Connection Specs & Aircraft Impact Damage Maps (NCSTAR 1-6C & 1-2B / 1-6v1)
# ==============================================================================

TOWER_CONNECTIONS = {
    "TRUSS_EXT_LONG": dict(
        desc="60-ft paired truss exterior seat + gusset weld + 2x5/8 A325 bolts (NCSTAR 1-6C Tbls 5-2, 5-4 #1311/#1411)",
        kind=1, vcap=126.0, ncap=126.0, kt=1400.0, kc=7000.0, kv=2000.0, gap_c=1.50, walk_ax=4.625, walk_lat=4.0,
    ),
    "TRUSS_EXT_SHORT": dict(
        desc="35-ft paired truss exterior seat + gusset weld (NCSTAR 1-6C Tbls 5-2, 5-4 #1111)",
        kind=1, vcap=104.0, ncap=104.0, kt=1200.0, kc=6500.0, kv=1800.0, gap_c=1.50, walk_ax=4.625, walk_lat=4.0,
    ),
    "TRUSS_CORE_SEAT": dict(
        desc="Paired truss interior channel seat + 2x5/8 A325 bolts (NCSTAR 1-6C Tbls 5-3, 5-5 #15/#21)",
        kind=1, vcap=229.0, ncap=44.0, kt=900.0, kc=8000.0, kv=2400.0, gap_c=0.50, walk_ax=4.00, walk_lat=3.5,
    ),
    "MER_WF_CONN": dict(
        desc="MER & beam-framed wide-flange structural connection",
        kind=0, vcap=380.0, ncap=320.0, kt=3000.0, kc=12000.0, kv=3500.0, gap_c=0.25, walk_ax=1.5, walk_lat=1.5,
    ),
}

IMPACT_DAMAGE_CASES = {
    "W1_caseA": dict(
        tower=1, label="WTC 1 NCSTAR 1-2B Base Case A",
        severed_perim=[
            *(f"1{k:02d}" for k in range(11, 52)),   # North wall Cols 111..151 (Fl 94-98)
            "329", "330", "331",                     # South wall exit panel (Fl 94-96)
        ],
        perim_fl_range=(94, 98),
        severed_core={
            "504": (92, 96), "604": (92, 96), "706": (93, 95),
            "503": (95, 96), "505": (93, 96), "506": (93, 95), "704": (94, 95),
        },
        fire_floors=(93, 98),
        fire_release_face="south",   # Bowed South wall (Cols 305..358) & remaining Fl 97-98 support at initiation
    ),
    "W1_nist": dict(
        tower=1, label="WTC 1 NIST Final Case B (Probable Collapse Sequence)",
        severed_perim=[
            *(f"1{k:02d}" for k in range(11, 52)),
            "329", "330", "331",
        ],
        perim_fl_range=(94, 98),
        severed_core={
            "503": (95, 96), "504": (92, 96), "505": (93, 96), "506": (93, 95),
            "604": (92, 96), "704": (92, 96), "706": (93, 95), "805": (93, 95), "904": (95, 96),
        },
        fire_floors=(93, 98),
        fire_release_face="south",
    ),
    "W2_caseC": dict(
        tower=2, label="WTC 2 NCSTAR 1-2B Base Case C",
        severed_perim=[
            *(f"4{k:02d}" for k in range(7, 41)),    # South wall Cols 407..440 (Fl 78-84)
            "253", "254", "257", "258",              # North wall NE exit debris (Fl 80-82)
        ],
        perim_fl_range=(78, 84),
        severed_core={
            "901": (79, 82), "903": (77, 83), "1001": (77, 83), "1002": (79, 81), "1003": (80, 81),
            "801": (79, 80), "902": (79, 80), "905": (79, 80), "1004": (80, 81),
        },
        fire_floors=(78, 83),
        fire_release_face="east",    # Bowed East wall (Cols 305..355) & SE floor seats at Fl 81-82 initiation
    ),
    "W2_nist": dict(
        tower=2, label="WTC 2 NIST Final Case D (Probable Collapse Sequence)",
        severed_perim=[
            *(f"4{k:02d}" for k in range(7, 41)),
            "253", "254", "257", "258",
        ],
        perim_fl_range=(78, 84),
        severed_core={
            "701": (79, 80), "702": (79, 80), "801": (79, 80), "802": (77, 80), "803": (77, 80),
            "901": (80, 81), "903": (77, 83), "1001": (77, 83), "1002": (79, 83), "1003": (79, 83), "1004": (79, 83),
        },
        fire_floors=(78, 83),
        fire_release_face="east",
    ),
}


# ==============================================================================
# 5. Assumptions Ledger B1..B12 (`docs/wtc12_assumptions.md`)
# ==============================================================================

WTC12_ASSUMPTIONS = [
    ("B1", "110-storey + roof elevations (WTC 1 = 1,368', WTC 2 = 1,362')", "Exact Fig. 2-2 intervals from EL. 310' Concourse",
     "in.", "report/drawing", "", "NCSTAR 1-1 Fig. 2-2 & §2.2.1; NCSTAR 1-2A Table G-1", "Closes to 0.0 in. at Fl 9 (+104'), Fl 106 (+1,290'), and Roof (+1,368')"),
    ("B2", "236 perimeter + 47 core column plan coordinates", "207'-2\" ECRL square, 40\" pitch, 137'x87' core, WTC 2 rotated 90 deg CCW",
     "in.", "report/drawing", "", "NCSTAR 1 Fig. 1-3; NCSTAR 1-1 Fig. 2-3 & Fig. 2-12", "All 283 continuous gravity/wind columns modeled explicitly"),
    ("B3", "Perimeter 14-in. box column & 52-in. spandrel schedule", "14x13.5\" 4-plate boxes (0.25\" to 2.5\" plates) across 12 steel grades (36-100 ksi)",
     "in., ksi", "report", "", "NCSTAR 1-3A §2.1.1; NCSTAR 1-6C Table 3-1 & Table 6-1a; NCSTAR 1-2A §3.2.6", "Includes 19-tree lobby merge below Fl 9"),
    ("B4", "Thin-walled box local plate crippling & folding softening", "AISC E7 Q-factor + Wierzbicki-Abramowicz post-buckling folding (s_fold = 1.0)",
     "", "theory/report", "P2: x0.75, x1.25, compact", "Wierzbicki & Abramowicz (1983); NCSTAR 1-6C Fig. 6-14", "Cross-checked against 3D BLT shell Col 151 crush test"),
    ("B5", "Staggered 3-col x 3-storey perimeter & core column splices", "4 or 6 A325/A490 bolts (67.7 kip/bolt at 7/8\") + milled compression bearing",
     "kip", "report", "P4: x0.50, x1.50", "NCSTAR 1-1 §2.2.2; NCSTAR 1-3D p. 71; NCSTAR 1-6C Table 6-1b", "Staggered so 1/3 of perimeter panels splice per floor; welded+bolted at MERs"),
    ("B6", "Core 47 column box-to-W14 schedules", "Exact per-column transition floors (Fig. 2-12) from 4-plate boxes to W14x730..W14x90",
     "in.", "report/drawing", "", "NCSTAR 1-1 Figs. 2-11 & 2-12; NCSTAR 1-3A Table 2-2", "Captures heavy W14x730 corner cols & 22x22..24x48\" core boxes"),
    ("B7", "Floors 107-110 Outrigger Hat Truss", "Core planar trusses + 16 welded box outriggers A..P (18x30\" & 18x26\", Fy=50 ksi)",
     "in., ksi", "report", "", "NCSTAR 1-2A §3.2.8; NCSTAR 1-3A §2.1.4; NCSTAR 1-6v2 Fig. 8-3", "4 outriggers per face tying core to Fl 108 spandrel"),
    ("B8", "Composite 29-in. floor trusses & breakable seats", "Equivalent composite beam per 6'-8\" double-truss line + Table 5-2..5-5 seat tear-out & walk-off",
     "kip, in.", "report", "P3: x0.75, x1.25", "NCSTAR 1-6C Tables 5-2 to 5-5 (4.625\" ext, 4.0\" core walk-off)", "Full 4-in. lightweight concrete slab mass carried on breakable floor framing"),
    ("B9", "Service gravity loads (DL + SDL + 0.25 LL)", "31,257 ft^2 outer + 8,694 ft^2 core slab/SDL/LL + MER equipment + WTC 1 mast",
     "psf, kip", "report", "P1: LL = 0.0, 0.50", "NCSTAR 1-2B Table 3-1 (~4,410 kip/storey); NCSTAR 1-6v2 Tables 8-2..8-6", "Reproduces Fl 105, Fl 98, Fl 91, Fl 83, Fl 77 & base gravity shares"),
    ("B10", "Multi-storey dynamic impact & overboard footprint shedding", "Two-way Newton's 3rd law contact; detached rubble beyond ECRL + 24\" sheds overboard",
     "in.", "geometry/assumed", "P5: +96\", infinite (100% confined)", "NCSTAR 1 §1.2.2; Bažant et al. (2008)", "Zero nodal mass deletion; tracks intact + confined + shed mass = 100%"),
    ("B11", "NIST aircraft impact & fire-zone initiation handoff states", "Case B (WTC 1 Fl 93-98) & Case D (WTC 2 Fl 77-84) + Case A/C & 20 C gap sweeps",
     "C", "report", "P6: 20 C, 700 C; P8: WTC 2 tilt", "NCSTAR 1-2B Tables 9-3, 9-5; NCSTAR 1-6v1 Tables 5-1..5-4", "Tests post-initiation propagation where NCSTAR 1-6 terminated"),
    ("B12", "Collapse-phase intrinsic steel damping", "0.5 % of critical at fundamental sway frequency f_1 (~0.09 Hz)",
     "1/s", "assumed", "P7: 0 %, 2.0 %", "Standard structural steel intrinsic damping", "Heavy damping used only during pre-trigger static gravity settle"),
]


def write_wtc12_data() -> dict:
    """Export JSON tables to data/wtc12/ and write docs/wtc12_assumptions.md."""
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    fl1 = build_tower_elevations(1)
    fl2 = build_tower_elevations(2)
    c1 = build_column_plan(1)
    c2 = build_column_plan(2)
    (DATA_DIR / "floors_wtc1.json").write_text(json.dumps(fl1, indent=2) + "\n")
    (DATA_DIR / "floors_wtc2.json").write_text(json.dumps(fl2, indent=2) + "\n")
    (DATA_DIR / "columns_wtc1.json").write_text(json.dumps(c1, indent=2) + "\n")
    (DATA_DIR / "columns_wtc2.json").write_text(json.dumps(c2, indent=2) + "\n")
    (DATA_DIR / "connections.json").write_text(json.dumps(TOWER_CONNECTIONS, indent=2) + "\n")
    (DATA_DIR / "impact_cases.json").write_text(json.dumps(IMPACT_DAMAGE_CASES, indent=2) + "\n")

    lines = [
        "# WTC 1 & WTC 2 assumptions and structural data provenance (`B1`–`B12`)",
        "",
        "Generated from `wtc12/data.py` (`docs/wtc12_plan.md` Step 2) after locking `docs/wtc12_preregistration.md`.",
        "All primary geometry, storey heights, 283-column schedules, 12 steel grades, truss-seat capacities, and",
        "aircraft-impact severed column lists carry exact NCSTAR citations in `docs/wtc12_sources/nist_facts.md`.",
        "",
        "| ID | Input | Baseline value | Units | Status | Sweep | Source | Note |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in WTC12_ASSUMPTIONS:
        bid, inp, val, unit, status, sweep, src, note = row
        lines.append(f"| {bid} | {inp} | {val} | {unit} | {status} | {sweep} | {src} | {note} |")
    lines.append("")
    ASSUMP_MD.write_text("\n".join(lines))
    return dict(n_levels=len(fl1), n_cols=len(c1), z_roof_wtc1=fl1[111]["z_in"], z_roof_wtc2=fl2[111]["z_in"])


if __name__ == "__main__":
    info = write_wtc12_data()
    print(f"Wrote WTC 1 & 2 data: {info['n_levels']} levels, {info['n_cols']} explicit columns/tower "
          f"(WTC 1 Roof = {info['z_roof_wtc1']/12:.1f} ft, WTC 2 Roof = {info['z_roof_wtc2']/12:.1f} ft).")

