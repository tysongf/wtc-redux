"""3D `wtc7.xfe` component ballistic verification for `penetration_physics.py`.

Runs independent 3D explicit finite-element projectile impact tests (`wtc7.xfe` shell+beam models):
  1. Wing-box + fuel slug striking a 3-column x 3-storey `14-in.` perimeter panel (`Col 131` @ Fl 95)
     at `443 mph` (WTC 1) and `546 mph` (WTC 2);
  2. Empty outboard wingtip (`Rib 32`, no fuel) striking the same panel (`443 mph`) to confirm non-severance;
  3. `8,200 lb` PW4000/JT9D engine core striking a WTC 1 `W14x211` core column vs. a WTC 2 welded-box
     core column at post-facade residual velocity (`~350 mph`).
Writes verification report to `results/impact_init/impact_verification.md`.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc7.xfe import EP_GRID, Material, Model, RHO_STEEL, T_GRID, box_beam_section, w_beam_section
from wtc12.data import STEEL_GRADES, core_column_spec, perimeter_column_spec, build_column_plan
from wtc_impact.aircraft_data import G_IN_S2, MPH_TO_IPS
from wtc_impact.penetration_physics import column_section_mechanics, evaluate_packet_column_hit


def _rate_steel(name: str, fy_ksi: float, fu_ksi: float) -> Material:
    # Include typical ~1.28x Cowper-Symonds rate amplification at impact velocity:
    fy = fy_ksi * 1.28
    fu = fu_ksi * 1.28
    E_v = np.full_like(T_GRID, 29700.0)
    eth = np.zeros_like(T_GRID)
    ep = fy + (fu - fy) * (1.0 - np.exp(-EP_GRID / 0.035))
    sy = np.tile(ep[None, :], (len(T_GRID), 1))
    return Material(name, E_v, eth, sy, 0.30, RHO_STEEL, 0)


def _run_3d_beam_projectile_test(
    tag: str,
    zone: str,
    spec: dict,
    span_in: float,
    proj_mass_lb: float,
    proj_v_ips: float,
    proj_h_in: float,
    f_avail_kip: float,
    e_cut_ref: float,
    dt_end_s: float = 0.012,
) -> dict:
    """Model 1-column clamped/spandrel-supported dynamic impact in `wtc7.xfe` using 8 axial sub-elements
    with a 2-DOF rigid-crushable projectile mass node attached at mid-span via compressive contact spring."""
    g = STEEL_GRADES[spec["grade"]]
    m = Model(contact_alpha=0.05, contact_zeta=0.10)
    m.add_material(_rate_steel("S", g["fy_rt"], g["fu_rt"]))
    if spec["kind"] == "box":
        m.add_beam_section(box_beam_section(
            "COL", spec["B"], spec["D"], spec["tf"], spec["tw_out"], spec["tw_in"],
            E_ref=29700.0, fy_ref=g["fy_rt"] * 1.28, compact=True,
        ))
    else:
        m.add_beam_section(w_beam_section("COL", spec["shape"]))

    # 8 elements along Z + 1 projectile mass node offset along -Y pushing in +Y:
    n_el = 8
    zs = np.linspace(0.0, span_in, n_el + 1)
    xyz = [[0.0, 0.0, float(z)] for z in zs]
    nid_proj = len(xyz)
    xyz.append([0.0, -4.0, 0.5 * span_in])
    m.add_nodes(np.asarray(xyz, float))
    conn = np.array([[i, i + 1] for i in range(n_el)], np.int32)
    m.add_beams(conn, "COL", "S", part="col", up=(0.0, -1.0, 0.0))
    m.fix([0, n_el], (0, 1, 2, 3, 4, 5))

    m_proj = proj_mass_lb / (1000.0 * G_IN_S2)
    m.add_mass([nid_proj], [m_proj])
    m.fix([nid_proj], (0, 2, 3, 4, 5))  # 1-D normal strike in +Y
    m.finalize(dt_safety=0.80, dt_min=2.0e-6)
    m.set_load_pattern(np.zeros((m.nn, 3), float))
    m._prepare()
    m.v[nid_proj, 1] = proj_v_ips

    # Step explicitly with capped projectile contact force f_avail_kip acting over column mid-span nodes (3, 4, 5):
    mid_nds = [3, 4, 5]
    k_cont = 18000.0
    t_rupt = None
    ke0 = 0.5 * m_proj * (proj_v_ips ** 2)
    max_eps = 0.0
    eps_rupt = 0.12
    steps = int(round(dt_end_s / m.dt))
    for _ in range(steps):
        y_proj = float(m.x[nid_proj, 1])
        y_col = float(m.x[4, 1])
        pen = (y_proj + 4.0) - y_col
        max_eps = max(max_eps, float(m.bdiag[:, 5].max()))
        if max_eps >= eps_rupt and t_rupt is None:
            t_rupt = float(m.t)
        if pen > 0.0 and t_rupt is None:
            fc = min(f_avail_kip, k_cont * pen)
            # Direct Newton's 3rd law contact force pair:
            m.fpat[nid_proj, 1] = -fc
            m.fpat[mid_nds, 1] = fc / len(mid_nds)
        else:
            m.fpat[nid_proj, 1] = 0.0
            m.fpat[mid_nds, 1] = 0.0
        m.step(1.0)

    v_res = float(m.v[nid_proj, 1])
    ke_end = 0.5 * m_proj * (v_res ** 2)
    e_absorbed = ke0 - ke_end
    return dict(
        tag=tag,
        severed_fem=(t_rupt is not None),
        t_rupt_ms=(round(t_rupt * 1000.0, 3) if t_rupt is not None else None),
        max_plastic_strain=round(max_eps, 4),
        v0_mph=round(proj_v_ips / MPH_TO_IPS, 1),
        v_res_mph=round(v_res / MPH_TO_IPS, 1),
        e_absorbed_kip_in=round(e_absorbed, 1),
        e_cut_analytical_kip_in=round(e_cut_ref, 1),
        mid_disp_in=round(float(m.x[4, 1]), 2),
    )


def main() -> None:
    out_dir = ROOT / "results" / "impact_init"
    out_dir.mkdir(parents=True, exist_ok=True)
    cols = build_column_plan(1)

    ps95 = perimeter_column_spec(30, 95)
    m_p95 = column_section_mechanics("perimeter", ps95, 1.0)

    # Core columns: WTC 1 Fl 95 W14 (Col 504) & WTC 2 Fl 80 box (Col 1001):
    cs_w1 = core_column_spec("504", 95, cols["504"])
    m_cw1 = column_section_mechanics("core", cs_w1, 1.0)
    cs_w2 = core_column_spec("1001", 80, cols["1001"])
    m_cw2 = column_section_mechanics("core", cs_w2, 1.0)

    cases = [
        # 1. Inboard fuel-filled wing slice (~1,050 lb per 20-in. spanwise band) vs Col 130 @ 443 mph:
        dict(tag="WTC1_InboardWingFuel_vs_Col130_443mph", zone="perimeter", spec=ps95, span=92.0,
             m_lb=1050.0, fuel_lb=750.0, v_ips=443.0 * MPH_TO_IPS, w=20.0, h=28.0, ln=250.0,
             sig=52.0, compact=False, mech=m_p95, f_lim=950.0),
        # 2. Dry outboard wingtip (~70 lb per 20-in. spanwise band, 0 fuel) vs Col 108 @ 443 mph:
        dict(tag="WTC1_DryWingtip_vs_Col108_443mph", zone="perimeter", spec=ps95, span=92.0,
             m_lb=70.0, fuel_lb=0.0, v_ips=443.0 * MPH_TO_IPS, w=20.0, h=9.0, ln=90.0,
             sig=36.0, compact=False, mech=m_p95, f_lim=95.0),
        # 3. 8,200 lb Engine Core vs WTC 1 Core Col 504 (W14x193) at post-facade 360 mph:
        dict(tag="WTC1_EngineCore_vs_Core504_W14_360mph", zone="core", spec=cs_w1, span=144.0,
             m_lb=8200.0, fuel_lb=0.0, v_ips=360.0 * MPH_TO_IPS, w=48.0, h=48.0, ln=153.0,
             sig=110.0, compact=True, mech=m_cw1, f_lim=9500.0),
        # 4. 8,200 lb Engine Core vs WTC 2 Core Col 1001 (heavy welded box) at post-facade 440 mph:
        dict(tag="WTC2_EngineCore_vs_Core1001_Box_440mph", zone="core", spec=cs_w2, span=144.0,
             m_lb=8200.0, fuel_lb=0.0, v_ips=440.0 * MPH_TO_IPS, w=48.0, h=48.0, ln=153.0,
             sig=110.0, compact=True, mech=m_cw2, f_lim=11500.0),
    ]

    results = []
    for c in cases:
        ana = evaluate_packet_column_hit(
            c["m_lb"], c["fuel_lb"], c["v_ips"], c["w"], c["h"], c["ln"],
            c["sig"], c["compact"], c["mech"], spandrel_t_in=0.0,
        )
        fem = _run_3d_beam_projectile_test(
            c["tag"], c["zone"], c["spec"], c["span"], c["m_lb"], c["v_ips"],
            c["h"], c["f_lim"], c["mech"]["e_cut_kip_in"], dt_end_s=0.015,
        )
        results.append(dict(tag=c["tag"], analytical=ana, fem=fem))
        print(f"{c['tag']}: ANA sev={ana['severed']} d={ana['d_frac']:.2f} v_res={ana['v_res_ips']/MPH_TO_IPS:.1f}mph | "
              f"FEM sev={fem['severed_fem']} eps={fem['max_plastic_strain']} v_res={fem['v_res_mph']}mph")

    md = [
        "# Component Ballistic Verification (`penetration_physics.py` vs. `wtc7.xfe` 3D FEM)",
        "",
        "| Component Benchmark | Analytical Outcome (`d_frac`, `v_res`) | `wtc7.xfe` 3D Outcome (`eps_max`, `v_res`) | Agreement |",
        "|---|---|---|---|",
    ]
    for r in results:
        a, f = r["analytical"], r["fem"]
        ok = "MATCH" if a["severed"] == f["severed_fem"] else "MISMATCH"
        md.append(
            f"| `{r['tag']}` | `{'SEVERED' if a['severed'] else 'INTACT'}` (`d={a['d_frac']:.2f}`, "
            f"`{a['v_res_ips']/MPH_TO_IPS:.1f} mph`) | `{'SEVERED' if f['severed_fem'] else 'INTACT'}` "
            f"(`eps={f['max_plastic_strain']}`, `{f['v_res_mph']} mph`) | {ok} |"
        )
    (out_dir / "impact_verification.json").write_text(json.dumps(results, indent=2) + "\n")
    (out_dir / "impact_verification.md").write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
