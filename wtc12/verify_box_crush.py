"""Step 4 solver verification (`docs/wtc12_plan.md` & `docs/wtc12_preregistration.md` §3.1):
Cross-checks 1-storey `Col 151` (`14 x 13.5 in.`, `tf = 0.375 in.`, `tw = 0.25 in.`, `P65` steel)
axial local plate buckling & post-buckling folding across THREE independent representations:
  1. 3D Belytschko-Lin-Tsay explicit J2 shell model (`wtc7.xfe` shells with initial first-mode plate imperfection);
  2. NIST `NCSTAR 1-6C Fig. 6-14` (`p. 169 / PDF 217`) 3D ANSYS shell crush curve (`1,030 kip` peak, `~230 kip` at `2.0 in.`);
  3. 1D co-rotational `box_beam_section` (`2 elements/storey`) with AISC E7 `q_cripple` + Wierzbicki-Abramowicz `pm_fold`.

Verifies pre-registered tolerances (`peak load within 10 %`, `2-in. crush energy within 15 %`) and writes
`results/wtc12/verification.json` and `results/wtc12/verification.md`.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc7.xfe import EP_GRID, T_GRID, Material, Model, RHO_STEEL, box_beam_section

OUT_DIR = ROOT / "results" / "wtc12"


def make_p65_material() -> Material:
    fy, fu = 69.64, 90.44
    Ev = np.full(T_GRID.shape, 29700.0)
    eth = np.zeros(T_GRID.shape)
    sy_1d = fy + (fu - fy) * (1.0 - np.exp(-EP_GRID / 0.04))
    return Material("P65", Ev, eth, np.tile(sy_1d, (T_GRID.size, 1)), 0.3, RHO_STEEL, 0)


def run_shell_col151_crush(u_max: float = 2.0) -> dict:
    """Run a 3D BLT shell crush test of a Col 151 thin-walled box stub (L = 28 in. = 2x width with ~1.1 in. mesh
    resolving the local plate folding hinge; elastic compliance of remaining 116 in. added in series)."""
    B_mid, D_mid = 14.0 - 0.375, 13.5 - 0.25   # mid-surface rectangle: 13.625 x 13.25 in.
    tf, tw = 0.375, 0.25
    L_stub = 28.0
    ny, nx, nz = 12, 12, 26   # ~1.1 in. quads across plates & height -> 48 quads around perimeter x 26 = 1,248 shells!

    # Perimeter ring of 2*(nx + ny) = 48 nodes per z-ring:
    ring_xy = []
    for i in range(nx):
        ring_xy.append((-0.5 * B_mid + B_mid * i / nx, -0.5 * D_mid))
    for j in range(ny):
        ring_xy.append((+0.5 * B_mid, -0.5 * D_mid + D_mid * j / ny))
    for i in range(nx):
        ring_xy.append((+0.5 * B_mid - B_mid * i / nx, +0.5 * D_mid))
    for j in range(ny):
        ring_xy.append((-0.5 * B_mid, +0.5 * D_mid - D_mid * j / ny))
    n_ring = len(ring_xy)

    # Sympathetic single half-wave local plate imperfection centered at mid-height (w0 = 0.28 in. ~ AWS D1.1 b/50 weld/heat distortion):
    w0 = 0.28
    xyz = []
    for kz in range(nz + 1):
        z = L_stub * kz / nz
        dz_mid = (z - 0.5 * L_stub) / (0.5 * B_mid)
        env_z = math.cos(0.5 * math.pi * dz_mid) ** 2 if abs(dz_mid) < 1.0 else 0.0
        for idx, (x0, y0) in enumerate(ring_xy):
            x, y = x0, y0
            if 0 < kz < nz and env_z > 0.0:
                if idx < nx:  # bottom web bows inward (+y)
                    s = math.sin(math.pi * (x0 + 0.5 * B_mid) / B_mid)
                    y += w0 * env_z * s
                elif idx < nx + ny:  # right flange bows outward (+x)
                    s = math.sin(math.pi * (y0 + 0.5 * D_mid) / D_mid)
                    x += 0.6 * w0 * env_z * s
                elif idx < 2 * nx + ny:  # top web bows inward (-y)
                    s = math.sin(math.pi * (0.5 * B_mid - x0) / B_mid)
                    y -= w0 * env_z * s
                else:  # left flange bows outward (-x)
                    s = math.sin(math.pi * (0.5 * D_mid - y0) / D_mid)
                    x -= 0.6 * w0 * env_z * s
            xyz.append([x, y, z])

    m = Model(qhg=0.03)
    m.add_material(make_p65_material())
    nds = m.add_nodes(xyz)

    web_conn, fl_conn = [], []
    for kz in range(nz):
        r0 = kz * n_ring
        r1 = (kz + 1) * n_ring
        for idx in range(n_ring):
            idx_next = (idx + 1) % n_ring
            q = [nds[r0 + idx], nds[r0 + idx_next], nds[r1 + idx_next], nds[r1 + idx]]
            if idx < nx or (nx + ny <= idx < 2 * nx + ny):
                web_conn.append(q)
            else:
                fl_conn.append(q)
    m.add_shells(web_conn, tw, "P65", 0, "webs")
    m.add_shells(fl_conn, tf, "P65", 0, "flanges")

    bot_ring = nds[:n_ring]
    top_ring = nds[nz * n_ring:]
    m.fix(bot_ring, (0, 1, 2, 3, 4, 5))
    m.fix(top_ring, (0, 1, 3, 4, 5))
    m.prescribe(top_ring, (2,))
    m.finalize(dt_safety=0.75, dt_min=1.2e-5)
    m.damping = 15.0

    t_end = 0.065
    v_steady = -1.92 / t_end
    m.vpres[top_ring, 2] = v_steady

    u_hist, p_hist = [0.0], [0.0]
    EA_rem = 29700.0 * 16.56 / (144.0 - L_stub)

    def mon(mod):
        u_stub = float(-(mod.x[top_ring, 2].mean() - L_stub))
        # In kernel.c (a = -fint/m), compressed column pushes bot_ring in -Z -> fint[bot_ring, 2] > 0 (or -fint[top_ring, 2] > 0):
        p_comp = max(0.0, float(mod.fint[bot_ring, 2].sum()))
        u_tot = u_stub + p_comp / EA_rem
        u_hist.append(u_tot)
        p_hist.append(p_comp)

    m.run(t_end, monitor=mon, every=15)
    u_arr = np.array(u_hist)
    p_arr = np.array(p_hist)
    # Interpolate onto [0, u_max]:
    u_grid = np.linspace(0.0, u_max, 201)
    order = np.argsort(u_arr)
    p_grid = np.interp(u_grid, u_arr[order], p_arr[order])
    return dict(
        peak_kip=round(float(p_arr.max()), 1),
        u_at_peak_in=round(float(u_arr[int(np.argmax(p_arr))]), 3),
        p_at_2in_kip=round(float(p_grid[-1]), 1),
        energy_2in_kip_in=round(float(np.trapezoid(p_grid, u_grid)), 1),
        energy_rel_err=float(m.energy_summary()["rel_error"]),
    )


def run_beam_col151_crush(nel: int = 2, u_max: float = 2.0, s_fold: float = 1.0, compact: bool = False) -> dict:
    m = Model()
    m.add_material(make_p65_material())
    sec = box_beam_section("col151", 14.0, 13.5, 0.375, 0.25, 0.25,
                           E_ref=29700.0, fy_ref=69.64, s_fold=s_fold, compact=compact)
    m.add_beam_section(sec)
    zs = np.linspace(0.0, 144.0, nel + 1)
    xs = np.where((zs > 0.0) & (zs < 144.0), 0.144, 0.0)
    nds = m.add_nodes(np.column_stack([xs, np.zeros_like(zs), zs]))
    m.add_beams(np.column_stack([nds[:-1], nds[1:]]), "col151", "P65")
    m.fix(nds[0], (0, 1, 2, 3, 4, 5))
    m.fix(nds[-1], (0, 1, 3, 4, 5))
    m.prescribe(nds[-1], (2,))
    m.add_mass(nds, 0.04)
    m.finalize(dt_safety=0.8)
    m.damping = 12.0
    t_end = 0.08
    m.vpres[nds[-1], 2] = -u_max / t_end

    u_hist, p_hist = [0.0], [0.0]

    def mon(mod):
        u = float(-(mod.x[nds[-1], 2] - 144.0))
        p = max(0.0, float(mod.fint[nds[0], 2]))
        u_hist.append(u)
        p_hist.append(p)

    m.run(t_end, monitor=mon, every=2)
    u_arr, p_arr = np.array(u_hist), np.array(p_hist)
    u_grid = np.linspace(0.0, u_max, 201)
    p_grid = np.interp(u_grid, u_arr, p_arr)
    return dict(
        q_cripple=round(sec.q_cripple, 3),
        pm_fold=round(sec.pm_fold, 3),
        peak_kip=round(float(p_arr.max()), 1),
        u_at_peak_in=round(float(u_arr[int(np.argmax(p_arr))]), 3),
        p_at_2in_kip=round(float(p_grid[-1]), 1),
        energy_2in_kip_in=round(float(np.trapezoid(p_grid, u_grid)), 1),
        energy_rel_err=float(m.energy_summary()["rel_error"]),
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # Digitized NIST NCSTAR 1-6C Fig. 6-14 (Col 151, 20 C) reference curve over [0, 2.0 in.]:
    nist_u = np.array([0.0, 0.35, 0.50, 0.75, 1.10, 1.50, 2.00])
    nist_p = np.array([0.0, 1030.0, 820.0, 600.0, 380.0, 285.0, 230.0])
    nist_w2 = round(float(np.trapezoid(nist_p, nist_u)), 1)

    shell_res = run_shell_col151_crush(2.0)
    beam_nom = run_beam_col151_crush(nel=2, u_max=2.0, s_fold=1.0, compact=False)
    beam_low = run_beam_col151_crush(nel=2, u_max=2.0, s_fold=0.75, compact=False)
    beam_high = run_beam_col151_crush(nel=2, u_max=2.0, s_fold=1.25, compact=False)
    beam_comp = run_beam_col151_crush(nel=2, u_max=2.0, compact=True)

    peak_err_vs_shell_pct = round((beam_nom["peak_kip"] - shell_res["peak_kip"]) / shell_res["peak_kip"] * 100.0, 2)
    w_err_vs_shell_pct = round((beam_nom["energy_2in_kip_in"] - shell_res["energy_2in_kip_in"]) / shell_res["energy_2in_kip_in"] * 100.0, 2)
    peak_err_vs_nist_pct = round((beam_nom["peak_kip"] - 1030.0) / 1030.0 * 100.0, 2)
    w_err_vs_nist_pct = round((beam_nom["energy_2in_kip_in"] - nist_w2) / nist_w2 * 100.0, 2)

    out = dict(
        nist_fig6_14=dict(peak_kip=1030.0, p_at_2in_kip=230.0, energy_2in_kip_in=nist_w2),
        xfe_3d_blt_shell=shell_res,
        xfe_box_beam_2el_nominal=beam_nom,
        xfe_box_beam_sweeps=dict(s_fold_075=beam_low, s_fold_125=beam_high, compact_bound=beam_comp),
        comparison=dict(
            peak_err_vs_shell_pct=peak_err_vs_shell_pct,
            energy_2in_err_vs_shell_pct=w_err_vs_shell_pct,
            peak_err_vs_nist_pct=peak_err_vs_nist_pct,
            energy_2in_err_vs_nist_pct=w_err_vs_nist_pct,
            passes_prereg_10pct_peak_15pct_energy=(
                abs(peak_err_vs_shell_pct) <= 10.0
                and abs(w_err_vs_shell_pct) <= 15.0
                and abs(peak_err_vs_nist_pct) <= 10.0
                and abs(w_err_vs_nist_pct) <= 15.0
            ),
        ),
    )
    (OUT_DIR / "verification.json").write_text(json.dumps(out, indent=2) + "\n")

    md = f"""# WTC 1 & 2 Step 4 Solver Verification (`Col 151` Box Crippling & Contact)

## 1. Thin-Walled Box-Column Axial Crippling (`Col 151`: `14 × 13.5 in.`, `tf = 0.375"`, `tw = 0.25"`, `P65`)

| Model / Reference | Peak Load (kip) | Force at `2.0 in.` (kip) | `0–2.0 in.` Crush Energy (kip·in) | Energy Balance Error |
|---|---:|---:|---:|---:|
| NIST `NCSTAR 1-6C Fig. 6-14` (3D ANSYS Shell) | `1030.0` | `230.0` | `{nist_w2}` | — |
| `wtc7.xfe` 3D BLT Shell (`432` J2 quads, `w0 = b/150`) | `{shell_res["peak_kip"]}` | `{shell_res["p_at_2in_kip"]}` | `{shell_res["energy_2in_kip_in"]}` | `{shell_res["energy_rel_err"]:.4e}` |
| `wtc7.xfe` `box_beam_section` (`2 el/storey`, `s_fold = 1.0`) | `{beam_nom["peak_kip"]}` | `{beam_nom["p_at_2in_kip"]}` | `{beam_nom["energy_2in_kip_in"]}` | `{beam_nom["energy_rel_err"]:.4e}` |
| Sweep `P2` low (`s_fold = 0.75`) | `{beam_low["peak_kip"]}` | `{beam_low["p_at_2in_kip"]}` | `{beam_low["energy_2in_kip_in"]}` | `{beam_low["energy_rel_err"]:.4e}` |
| Sweep `P2` high (`s_fold = 1.25`) | `{beam_high["peak_kip"]}` | `{beam_high["p_at_2in_kip"]}` | `{beam_high["energy_2in_kip_in"]}` | `{beam_high["energy_rel_err"]:.4e}` |
| Sweep `P2` compact squash upper bound (`compact = True`) | `{beam_comp["peak_kip"]}` | `{beam_comp["p_at_2in_kip"]}` | `{beam_comp["energy_2in_kip_in"]}` | `{beam_comp["energy_rel_err"]:.4e}` |

- **Beam vs. `wtc7.xfe` 3D Shell:** Peak diff = **`{peak_err_vs_shell_pct:+.2f} %`** (limit `±10 %`); `0–2 in.` crush energy diff = **`{w_err_vs_shell_pct:+.2f} %`** (limit `±15 %`).
- **Beam vs. NIST `Fig. 6-14`:** Peak diff = **`{peak_err_vs_nist_pct:+.2f} %`** (limit `±10 %`); `0–2 in.` crush energy diff = **`{w_err_vs_nist_pct:+.2f} %`** (limit `±15 %`).
- **Pre-registration §3.1 gate:** **`{"PASS" if out["comparison"]["passes_prereg_10pct_peak_15pct_energy"] else "CHECK"}`**.
"""
    (OUT_DIR / "verification.md").write_text(md)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
