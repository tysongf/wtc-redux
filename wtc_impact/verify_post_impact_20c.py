"""Part B Gate 1 runner: settle pre-initiation 110-storey towers and verify 20 C diagonal-gash survival."""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc_impact.initiation_model import OUT_DIR, ensure_settled_initiation_tower, run_post_impact_20c


def _settle_worker(tw: int) -> tuple[int, dict]:
    _ta, info = ensure_settled_initiation_tower(tw, threads=2)
    return tw, info


def _worker(args: tuple[int, str, dict, bool, int]) -> dict:
    tw, lvl, imap, save_ck, threads = args
    return run_post_impact_20c(tw, lvl, imap, t_end=6.0, threads=threads, save_ckpt=save_ck)


def _print_row(r: dict) -> None:
    print(
        f"{r['run_id']:20s}: {r['outcome']:10s} drop={r['drop_in']:6.2f}in vz={r['vz_end_ips']:+6.2f}in/s "
        f"tilt=({r['tilt_east_deg']:+.2f}E,{r['tilt_south_deg']:+.2f}S) ke/ie={r['ke_over_ie_pct']:.3f}% "
        f"err={r['max_energy_err_pct']:.3f}% DCR=({r['max_perim_dcr']},{r['max_core_dcr']}) "
        f"orph={r['removed']['orphan_mass_pct']:.2f}% wall={r['wall_time_s']:.1f}s",
        flush=True,
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    # 1. Pre-settle WTC 1 & WTC 2 in parallel (2 workers x 2 OpenMP threads -> ~85 s):
    with ProcessPoolExecutor(max_workers=2) as ex:
        for f in as_completed([ex.submit(_settle_worker, 1), ex.submit(_settle_worker, 2)]):
            tw, info = f.result()
            print(f"Settled WTC {tw}: {info}", flush=True)
            if not info.get("loaded", False):
                assert info["added_mass_pct"] < 5.0
                assert info["detached"] == 0
                assert info["err_pct"] < 0.05

    maps = json.loads((OUT_DIR / "impact_maps.json").read_text())

    # 2. Run Baseline Gate 1 FIRST (2 workers x 2 OpenMP threads -> ~5 min):
    base_jobs = [(1, "Baseline", maps["WTC1_Baseline"], True, 2),
                 (2, "Baseline", maps["WTC2_Baseline"], True, 2)]
    results = []
    with ProcessPoolExecutor(max_workers=2) as ex:
        for f in as_completed([ex.submit(_worker, j) for j in base_jobs]):
            r = f.result()
            results.append(r)
            _print_row(r)

    if not all(r["outcome"] == "STANDS" for r in results):
        print("GATE 1 BASELINE FAILED - writing partial diagnostics and stopping before Low/High.", flush=True)
    else:
        # 3. Proceed to Low / High brackets (4 workers x 1 thread):
        lh_jobs = [(tw, lvl, maps[f"WTC{tw}_{lvl}"], False, 1) for tw in (1, 2) for lvl in ("Low", "High")]
        with ProcessPoolExecutor(max_workers=4) as ex:
            for f in as_completed([ex.submit(_worker, j) for j in lh_jobs]):
                r = f.result()
                results.append(r)
                _print_row(r)

    results.sort(key=lambda r: (r["tower"], ["Low", "Baseline", "High"].index(r["level"])))
    (OUT_DIR / "post_impact_20c.json").write_text(json.dumps(results, indent=2) + "\n")

    md = [
        "# Part B Gate 1: Post-Impact `20 °C` Diagonal-Gash Survival (`WTC 1` & `WTC 2`)",
        "",
        "Built with `build_initiation_tower()`: `compact_boxes=True` (`NCSTAR 1-6C §6.3`), true `52-in.` spandrel `Mp` with Timoshenko+panel shear-equivalent `E_spand`, intact-floor composite slab diaphragm bracing (`2.0 in²` `TR50`), `72-in.` diagonal swath floor-deletion mask, and degree-0 cavity orphan cleanup.",
        "",
        "| Run ID | Ramp (s) | Outcome | Roof Drop | Final `|v_z|` | Roof Tilt (`E`, `S`) | `KE/IE` | Max Energy Err | Max DCR (`Perim`, `Core`) | Splices / Seats | Cavity Mass |",
        "|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in results:
        md.append(
            f"| `{r['run_id']}` | `{r['t_ramp_s']:.2f}` | **{r['outcome']}** | `{r['drop_in']:.2f} in.` (`{r['drop_ft']:.3f} ft`) | "
            f"`{abs(r['vz_end_ips']):.2f} in./s` | `{r['tilt_east_deg']:+.2f}°`, `{r['tilt_south_deg']:+.2f}°` | "
            f"`{r['ke_over_ie_pct']:.3f} %` | `{r['max_energy_err_pct']:.3f} %` | `{r['max_perim_dcr']:.3f}`, `{r['max_core_dcr']:.3f}` | "
            f"`{r['splice_failures']}` / `{r['seat_failures']}` | `{r['removed']['orphan_mass_pct']:.3f} %` |"
        )
    md.extend(["", "## Incremental Wall Shortening at Entry/Impact Floors (`in.`, positive downward)", ""])
    for r in results:
        md.append(f"- **`{r['run_id']}`:** {r['face_drop_in_obs_fl']}")
    (OUT_DIR / "post_impact_20c.md").write_text("\n".join(md) + "\n")


if __name__ == "__main__":
    main()
