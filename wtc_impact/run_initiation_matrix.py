"""Part B Gate 2 runner: coupled fire, SFRM heat transfer, thermal creep & collapse initiation matrix.

Supports `--smoke` (verifies `midspan_trusses=True` 20 C checkpoints + runs `W1_ImpactBase_StrippedSFRM` and
`W2_ImpactBase_StrippedSFRM` only) and full matrix mode (`--workers 4 --threads 1`), writing per-run JSONs in
`results/impact_init/runs/` and summary `results/impact_init/initiation_summary.{json,md}`.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc_impact.initiation_model import OUT_DIR, ensure_g2_checkpoints, run_fire_initiation


def build_matrix_specs() -> list[dict]:
    """Build exact 22 pre-registered Part B Gate 2 fire-initiation specs (`docs/impact_init_preregistration.md §4`)."""
    specs: list[dict] = []
    for tw in (1, 2):
        specs.extend([
            dict(run_id=f"W{tw}_FireOnly_IntactSFRM", tower=tw, impact_level="None", sfrm_mode="intact", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_FireOnly_Bare", tower=tw, impact_level="None", sfrm_mode="all_bare", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_ImpactBase_IntactSFRM", tower=tw, impact_level="Baseline", sfrm_mode="intact", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_ImpactBase_StrippedSFRM", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_ImpactLow_StrippedSFRM", tower=tw, impact_level="Low", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_ImpactHigh_StrippedSFRM", tower=tw, impact_level="High", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_Sens_T600", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=600.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_Sens_T800", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=800.0, creep_on=True, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_Sens_CreepOFF", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=False, fy_mode="measured", core_intact=False),
            dict(run_id=f"W{tw}_Sens_FyNominal", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=True, fy_mode="nominal", core_intact=False),
            dict(run_id=f"W{tw}_Sens_CoreIntact", tower=tw, impact_level="Baseline", sfrm_mode="stripped", T_gas_peak=1000.0, creep_on=True, fy_mode="measured", core_intact=True),
        ])
    return specs


def _ckpt_worker(args: tuple[int, str, int]) -> tuple[int, str]:
    tw, fy_mode, threads = args
    ensure_g2_checkpoints(tw, fy_mode=fy_mode, threads=threads)
    return tw, fy_mode


def _run_worker(args: tuple[dict, int]) -> dict:
    spec, threads = args
    return run_fire_initiation(**spec, threads=threads)


def _write_summary(specs: list[dict]) -> None:
    runs_dir = OUT_DIR / "runs"
    results = []
    for sp in specs:
        p = runs_dir / f"{sp['run_id']}.json"
        if p.exists():
            results.append(json.loads(p.read_text()))
    (OUT_DIR / "initiation_summary.json").write_text(json.dumps(results, indent=2) + "\n")
    md = [
        "# Part B Gate 2: Coupled Fire, SFRM Heat Transfer & Creep Collapse-Initiation Matrix",
        "",
        "| Run ID | Outcome | Init Time | Roof Drop | `v_z` | Tilt (`E`, `S`) | Max Sag | Max Bow | Peak `T` (`Tr`, `Per`, `Cor`) | Seats / Splices | Max Err | Wall (s) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|",
    ]
    for r in results:
        t_i = f"`{r['t_init_min']:.1f} min`" if r["t_init_min"] is not None else "—"
        md.append(
            f"| `{r['run_id']}` | **{r['outcome']}** | {t_i} | `{r['drop_ft']:.2f} ft` | `{r['vz_end_ips']:+.1f} in/s` | "
            f"`{r['tilt_east_deg']:+.1f}°`, `{r['tilt_south_deg']:+.1f}°` | `{r['max_truss_sag_in']:.1f} in.` | "
            f"`{r['max_wall_bow_in']:.1f} in.` | `{r['max_T_truss_c']:.0f}/{r['max_T_perim_c']:.0f}/{r['max_T_core_c']:.0f} °C` | "
            f"`{r['seat_failures']}` / `{r['splice_failures']}` | `{r['max_energy_err_pct']:.2f} %` | `{r['wall_time_s']:.0f}` |"
        )
    (OUT_DIR / "initiation_summary.md").write_text("\n".join(md) + "\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", action="store_true", help="Build measured G2 checkpoints and run Baseline stripped SFRM smoke tests only")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()

    all_specs = build_matrix_specs()
    specs = (
        [s for s in all_specs if s["run_id"] in ("W1_ImpactBase_StrippedSFRM", "W2_ImpactBase_StrippedSFRM")]
        if args.smoke else all_specs
    )

    # Pre-build required settled + post-impact checkpoints cleanly in parallel:
    need_ckpts = sorted({(s["tower"], s["fy_mode"]) for s in specs})
    with ProcessPoolExecutor(max_workers=min(2, len(need_ckpts))) as ex:
        for tw, fy_m in ex.map(_ckpt_worker, [(tw, fy_m, 2) for tw, fy_m in need_ckpts]):
            print(f"G2 checkpoint ready: WTC {tw} ({fy_m})", flush=True)

    runs_dir = OUT_DIR / "runs"
    todo = [s for s in specs if not (runs_dir / f"{s['run_id']}.json").exists()]
    if todo:
        n_w = min(2, len(todo)) if args.smoke else min(args.workers, len(todo))
        n_t = 2 if args.smoke else args.threads
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            futs = [ex.submit(_run_worker, (s, n_t)) for s in todo]
            for fut in as_completed(futs):
                r = fut.result()
                print(
                    f"{r['run_id']:28s}: {r['outcome']:20s} t_init={r['t_init_min']} "
                    f"drop={r['drop_ft']:.2f}ft vz={r['vz_end_ips']:+.1f} sag={r['max_truss_sag_in']:.1f}in "
                    f"bow={r['max_wall_bow_in']:.1f}in err={r['max_energy_err_pct']:.2f}% wall={r['wall_time_s']:.0f}s",
                    flush=True,
                )

    _write_summary(all_specs if not args.smoke else specs)


if __name__ == "__main__":
    main()

