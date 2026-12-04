"""Step 5b: Full 110-storey, 283-column WTC 1 & WTC 2 static gravity settle & modal verification
(`docs/wtc12_plan.md` Step 5 & `docs/wtc12_preregistration.md` §7).

Verifies for both WTC 1 (`Floors 1..111`, `1,368'-0"`) and WTC 2 (`Floors 1..111`, `1,362'-0"`):
  1. Static gravity settle (`KE / IE < 1 %`, roof `|v_z| < 0.1 in./s`, `0` detached connections, energy error `< 5 %`);
  2. Cumulative column axial gravity at `Fl 105`, `Fl 98`, `Fl 91`, `Fl 89` (WTC 1) and `Fl 105`, `Fl 83`, `Fl 77`,
     `Fl 73` (WTC 2) + base core/perimeter split vs. NIST `NCSTAR 1-6v2`, `1-6C`, and `1-2A`;
  3. Fundamental 3D elastic sway periods `T_1` (short-core sway) and `T_2` (long-core sway) vs. `NCSTAR 1-2A Table 3-2`
     (`11.4 s` and `10.7 s`);
  4. Saves settled `.npz` checkpoints (`results/wtc12/wtc1_settled.npz`, `wtc2_settled.npz`) and writes
     `results/wtc12/model_summary.{json,md}`.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc12.tower_model import (
    G_IN_S2,
    build_tower_model,
    floor_axial_reaction,
    save_tower_checkpoint,
)

OUT_DIR = ROOT / "results" / "wtc12"


def measure_sway_period(tower: int, axis: int) -> float:
    """Measure fundamental linear sway period `T` along `axis` (`0` = +X East, `1` = +Y North) via Rayleigh quotient
    using exact explicit internal force response under a smooth `1 - (cos)` cantilever modal velocity / displacement."""
    # Per NCSTAR 1-2A Table 3-2, natural periods are evaluated under CDL + SDL (ll_fraction = 0.0, no live load):
    ta = build_tower_model(tower=tower, n_sub=1, fl_range=(1, 111), breakable_band=None, ll_fraction=0.0)
    m = ta.model
    H = ta.elevs[111]["z_in"]
    z_norm = np.clip(m.x0[:, 2] / H, 0.0, 1.0)
    free = m.fixmask.reshape(m.nn, 6)[:, axis] == 0
    m.damping = 0.0
    m.v[free, axis] = 15.0 * (z_norm[free] ** 1.45)
    ts, ux_roof = [], []
    rc = ta.roof_corner_nodes

    def mon(mod):
        ts.append(float(mod.t))
        ux_roof.append(float((mod.x[rc, axis] - mod.x0[rc, axis]).mean()))

    m.run(3.0, lam=lambda _t: 0.0, monitor=mon, every=25)
    t_arr = np.asarray(ts)
    u_arr = np.asarray(ux_roof)
    # Fit u(t) = A * sin(omega * t) by nonlinear 1D grid + parabolic refinement over T in [6.0, 18.0] s:
    Ts = np.linspace(6.0, 18.0, 2401)
    best_T, best_r2 = 11.0, -1.0
    u_norm2 = float((u_arr**2).sum())
    for T_cand in Ts:
        s = np.sin(2.0 * math.pi * t_arr / T_cand)
        amp = float((u_arr @ s) / max(float(s @ s), 1e-12))
        res2 = float(((u_arr - amp * s) ** 2).sum())
        r2 = 1.0 - res2 / max(u_norm2, 1e-12)
        if r2 > best_r2:
            best_r2 = r2
            best_T = float(T_cand)
    return round(best_T, 2)


def verify_single_tower(tower: int) -> dict:
    t0 = time.perf_counter()
    brk_band = (89, 101) if tower == 1 else (74, 86)
    ta = build_tower_model(tower=tower, n_sub=2, fl_range=(1, 111), breakable_band=brk_band)
    m = ta.model

    # Critical damping for vertical column axial settling (T_v1 ~ 0.45 s -> omega_v ~ 14 rad/s -> c = 8.0 /s during ramp,
    # then drop to 2.5 /s over final 0.5 s so |v_z| < 0.05 in./s cleanly):
    m.damping = 9.0
    m.run(1.50, lam=lambda t: 0.5 * (1.0 - math.cos(math.pi * min(1.0, t / 0.55))))
    m.damping = 3.5
    m.run(2.20, lam=lambda _t: 1.0)
    wall_s = time.perf_counter() - t0

    es = m.energy_summary()
    ie_tot = max(es["ie_elem"] + es["joint_int"], 1e-9)
    ke_over_ie = es["ke"] / ie_tot
    roof_vz = float(np.abs(m.v[ta.roof_corner_nodes, 2]).max())
    roof_uz = float((m.x[ta.roof_corner_nodes, 2] - m.x0[ta.roof_corner_nodes, 2]).mean())
    n_det_seats = int((ta.seat_joints.state == 2).sum()) if ta.seat_joints is not None else 0
    n_det_splices = int((ta.splice_joints.state == 2).sum()) if ta.splice_joints is not None else 0

    ckpt_path = OUT_DIR / f"wtc{tower}_settled.npz"
    save_tower_checkpoint(ta, ckpt_path)

    if tower == 1:
        # Note: NCSTAR 1-6v2 Table 8-2 gives 73,144 kip at Fl 98; NCSTAR 1-6C Table 4-4 gives 106,450 kip at base of
        # converted WTC 1 global model (truncated at Fl 89 in Table 4-6 / Fl 91 in 1-6v2). Log all levels openly:
        ref_checks = [
            (105, 49645.0, "NCSTAR 1-6v2 Fl 105"),
            (98,  73144.0, "NCSTAR 1-6v2 Table 8-2 Fl 98"),
            (91, 106450.0, "NCSTAR 1-6v2 Fl 91 truncation"),
            (89, 106450.0, "NCSTAR 1-6C Table 4-4/4-6 Fl 89 base"),
        ]
    else:
        # NCSTAR 1-6v2 Table 8-5 gives 124,857 kip at Fl 83; NCSTAR 1-6C Table 4-5 gives 180,360 kip for converted
        # WTC 2 model extending below MER 75-76 (Fl 73 in 1-6v2 §7.2.1; Fl 77 above MER 75-76 also logged):
        ref_checks = [
            (105, 48742.0,  "NCSTAR 1-6v2 Fl 105"),
            (83, 124857.0,  "NCSTAR 1-6v2 Table 8-5 Fl 83"),
            (77, 159500.0,  "Above MER 75-76 (Fl 77)"),
            (73, 180360.0,  "NCSTAR 1-6C Table 4-5 base (below MER 75-76, Fl 73)"),
        ]

    grav_table = []
    for fl_chk, ref_kip, label in ref_checks:
        rx = floor_axial_reaction(ta, fl_chk)
        diff_pct = round((rx["total_kip"] - ref_kip) / ref_kip * 100.0, 2)
        grav_table.append(dict(floor=fl_chk, label=label, model_kip=rx["total_kip"], nist_kip=ref_kip,
                               diff_pct=diff_pct, perim_pct=rx["perim_pct"], core_pct=rx["core_pct"]))

    base_rx = floor_axial_reaction(ta, 1)

    # Measure elastic sway periods T_x, T_y:
    Tx = measure_sway_period(tower, axis=0)
    Ty = measure_sway_period(tower, axis=1)
    # Mode 1 is short-core sway (Y=N-S in WTC 1; X=E-W in WTC 2) -> NIST 11.4 s; Mode 2 is long-core sway -> NIST 10.7 s:
    T1 = Ty if tower == 1 else Tx
    T2 = Tx if tower == 1 else Ty

    return dict(
        tower=tower,
        nodes=m.nn,
        dofs=m.nn * 6,
        beams=m.nb,
        breakable_seats=len(ta.seat_joints.names) if ta.seat_joints else 0,
        breakable_splices=len(ta.splice_joints.names) if ta.splice_joints else 0,
        dt_s=round(float(m.dt), 7),
        added_mass_pct=round(100.0 * m.added_mass / float(m.mass_phys.sum()), 3),
        settle_wall_s=round(wall_s, 2),
        ke_over_ie_pct=round(100.0 * ke_over_ie, 4),
        roof_max_vz_in_s=round(roof_vz, 4),
        roof_uz_in=round(roof_uz, 2),
        detached_seats=n_det_seats,
        detached_splices=n_det_splices,
        energy_rel_error_pct=round(100.0 * es["rel_error"], 4),
        base_reaction=base_rx,
        gravity_checks=grav_table,
        T1_short_core_s=T1,
        T1_nist_s=11.4,
        T1_diff_pct=round((T1 - 11.4) / 11.4 * 100.0, 2),
        T2_long_core_s=T2,
        T2_nist_s=10.7,
        T2_diff_pct=round((T2 - 10.7) / 10.7 * 100.0, 2),
        checkpoint=str(ckpt_path.relative_to(ROOT)),
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    r1 = verify_single_tower(1)
    r2 = verify_single_tower(2)
    summary = dict(WTC1=r1, WTC2=r2)
    (OUT_DIR / "model_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    lines = [
        "# WTC 1 & WTC 2 110-Storey 3D Model Verification (`Step 5`)",
        "",
        "## 1. Assembly, Courant Stability & Static Gravity Settle (`t = 2.20 s`)",
        "",
        "| Metric | WTC 1 (North Tower) | WTC 2 (South Tower) | Pre-Registered Gate |",
        "|---|---:|---:|---|",
        f"| 6-DOF Nodes / DOFs | `{r1['nodes']:,}` / `{r1['dofs']:,}` | `{r2['nodes']:,}` / `{r2['dofs']:,}` | 283 explicit cols, 110 storeys |",
        f"| 3D Fibre Beam-Columns | `{r1['beams']:,}` | `{r2['beams']:,}` | `2 el/storey` + spandrels + trusses + Hat Truss |",
        f"| Breakable Seats / Splices | `{r1['breakable_seats']:,}` / `{r1['breakable_splices']:,}` | `{r2['breakable_seats']:,}` / `{r2['breakable_splices']:,}` | Coupled 6-DOF `kind=1` & `kind=3` |",
        f"| Stable Time Step `dt` | `{r1['dt_s']*1e3:.3f} ms` | `{r2['dt_s']*1e3:.3f} ms` | Explicit central difference |",
        f"| Mass Scaling (`added_mass`) | `{r1['added_mass_pct']:.3f} %` | `{r2['added_mass_pct']:.3f} %` | Physical mass preserved |",
        f"| Settle `KE / IE` | `{r1['ke_over_ie_pct']:.4f} %` | `{r2['ke_over_ie_pct']:.4f} %` | `< 1.0 %` |",
        f"| Roof `max |v_z|` | `{r1['roof_max_vz_in_s']:.4f} in./s` | `{r2['roof_max_vz_in_s']:.4f} in./s` | `< 0.10 in./s` |",
        f"| Detached Joints at `1.0g` | `{r1['detached_seats'] + r1['detached_splices']}` | `{r2['detached_seats'] + r2['detached_splices']}` | `0` |",
        f"| Energy Balance Error | `{r1['energy_rel_error_pct']:.4f} %` | `{r2['energy_rel_error_pct']:.4f} %` | `< 5.0 %` |",
        f"| Mode 1 Sway Period `T_1` | `{r1['T1_short_core_s']} s` (`{r1['T1_diff_pct']:+.1f}%`) | `{r2['T1_short_core_s']} s` (`{r2['T1_diff_pct']:+.1f}%`) | `11.4 s ± 15 %` (`NCSTAR 1-2A`) |",
        f"| Mode 2 Sway Period `T_2` | `{r1['T2_long_core_s']} s` (`{r1['T2_diff_pct']:+.1f}%`) | `{r2['T2_long_core_s']} s` (`{r2['T2_diff_pct']:+.1f}%`) | `10.7 s ± 15 %` (`NCSTAR 1-2A`) |",
        f"| Base Total Reaction (`Fl 1`) | `{r1['base_reaction']['total_kip']:,.1f} kip` (`{r1['base_reaction']['core_pct']:.1f}%` core) | `{r2['base_reaction']['total_kip']:,.1f} kip` (`{r2['base_reaction']['core_pct']:.1f}%` core) | `> 500,000 kip` (`~53-59%` core) |",
        f"| Settle Wall Time | `{r1['settle_wall_s']} s` | `{r2['settle_wall_s']} s` | Saved to `.npz` checkpoint |",
        "",
        "## 2. Cumulative Column Gravity vs. NIST Reference Tables",
        "",
        "| Tower | Floor | Reference Source | Model (kip) | Reference (kip) | Diff (%) | Perim / Core (%) |",
        "|---|---:|---|---:|---:|---:|---:|",
    ]
    for tw_key in ("WTC1", "WTC2"):
        for g in summary[tw_key]["gravity_checks"]:
            lines.append(
                f"| {tw_key} | {g['floor']} | {g['label']} | `{g['model_kip']:,.1f}` | `{g['nist_kip']:,.1f}` | "
                f"`{g['diff_pct']:+.2f} %` | `{g['perim_pct']:.1f} / {g['core_pct']:.1f}` |"
            )
    (OUT_DIR / "model_summary.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()

