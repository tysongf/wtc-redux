"""Resumable parallel Phase 3 collapse matrix runner for WTC 7.

Executes pre-registered Phase 3 runs (`docs/phase3_preregistration.md`) using
cached settled-gravity `.npz` checkpoints and parallel single-thread OpenMP
workers (`--workers 4 --threads 1` by default).

Run sets:
  - pilot    : D0, RC, RU, RU_debris (4 headline runs, saves compressed 3D frames)
  - checks   : D0_repeat, RC_tr_half, RC_tr_double, D0_mesh4, RC_mesh4 (5 runs)
  - removal  : R1..R9 Column 79 removal-length sweep (9 runs)
  - sweeps   : T1..T9 one-at-a-time parameter sweeps on D0 and RC (30 runs)
  - combined : D0_comb_arrest, D0_comb_collapse derived from individual D0 sweeps (2 runs)
  - core     : pilot + checks + removal (18 runs)
  - all      : full pre-registered Phase 3 matrix (50 runs)

Outputs:
  - results/phase3/settled_<sig>.npz         (gitignored gravity checkpoints)
  - results/phase3/runs/<run_id>.json        (lightweight per-run metrics & histories)
  - results/phase3/frames/<run_id>.npz       (gitignored compressed replay frames for pilots)
  - results/phase3/matrix_summary.{json,md}  (verdict, checks, and full comparison tables)
"""

from __future__ import annotations

import argparse
import dataclasses
import hashlib
import json
import math
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from phase3.building_model import BuildingConfig, build_wtc7_model  # noqa: E402

OUT_DIR = ROOT / "results" / "phase3"
RUNS_DIR = OUT_DIR / "runs"
FRAMES_DIR = OUT_DIR / "frames"

# Locked in phase3/verify_model.py -> results/phase3/model_summary.md:
# First vertical mode T_v1 = 0.6684 s => baseline removal ramp t_r = 0.1 * T_v1
T_V1_LOCKED_S = 0.6684
T_R_BASELINE_S = round(0.1 * T_V1_LOCKED_S, 5)  # 0.06684 s

SWEEP_KEYS = (
    "ll_frac",
    "conn_scale",
    "splice_scale",
    "slab_scale",
    "fy_scale",
    "collapse_zeta",
    "col79_bow_over_L",
    "wtc1_debris",
    "elevated_temps",
)

# Fields that affect gravity settling (collapse_zeta is applied post-settle)
CKPT_FIELDS = (
    "ll_frac",
    "conn_scale",
    "splice_scale",
    "slab_scale",
    "fy_scale",
    "col79_bow_over_L",
    "wtc1_debris",
    "elevated_temps",
    "east_subdiv",
    "dt_min",
)

OUTCOME_RANK = {"LOCAL": 0, "PARTIAL": 1, "TOTAL": 2, "INCOMPLETE": 3}


def cfg_from_dict(d: dict[str, Any]) -> BuildingConfig:
    valid = {f.name for f in dataclasses.fields(BuildingConfig)}
    return BuildingConfig(**{k: v for k, v in d.items() if k in valid})


def checkpoint_signature(cfg: BuildingConfig) -> str:
    payload = {k: getattr(cfg, k) for k in CKPT_FIELDS}
    raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(raw).hexdigest()[:12]


def checkpoint_path_for(cfg: BuildingConfig) -> Path:
    return OUT_DIR / f"settled_{checkpoint_signature(cfg)}.npz"


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text)
    os.replace(tmp, path)


def _disk_free_gb(path: Path) -> float:
    usage = shutil.disk_usage(path)
    return usage.free / (1024.0 ** 3)


def _run_spec(
    run_id: str,
    group: str,
    trigger: str,
    cfg_overrides: dict[str, Any] | None = None,
    t_r: float = T_R_BASELINE_S,
    save_frames: bool = False,
    note: str = "",
) -> dict[str, Any]:
    cfg_dict = dataclasses.asdict(BuildingConfig())
    if cfg_overrides:
        cfg_dict.update(cfg_overrides)
    return {
        "id": run_id,
        "group": group,
        "trigger": trigger,
        "cfg": cfg_dict,
        "t_r": 0.0 if trigger == "D0" else float(t_r),
        "save_frames": bool(save_frames),
        "note": note,
    }


def build_base_specs() -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = []

    # 1. Pilot headline cases (with 3D replay frames saved compressed)
    specs.extend([
        _run_spec("D0", "pilot", "D0", {"col79_bow_over_L": 0.001},
                  save_frames=True, note="NIST 9-storey Column 79 damage state (baseline)"),
        _run_spec("RC", "pilot", "RC", {}, t_r=T_R_BASELINE_S,
                  save_frames=True, note="NIST classic Col 79 Fl 11-13 removal"),
        _run_spec("RU", "pilot", "RU", {}, t_r=T_R_BASELINE_S,
                  save_frames=True, note="UAF benchmark Cols 79,80,81 Fl 6-13 removal (no debris)"),
        _run_spec("RU_debris", "pilot", "RU_debris", {"wtc1_debris": True}, t_r=T_R_BASELINE_S,
                  save_frames=True, note="UAF benchmark + T8 SW WTC 1 debris damage"),
    ])

    # 2. Pre-registered Section 8 verification checks
    specs.extend([
        _run_spec("D0_repeat", "checks", "D0", {"col79_bow_over_L": 0.001},
                  note="Section 8 repeatability check on D0"),
        _run_spec("RC_tr_half", "checks", "RC", {}, t_r=round(0.5 * T_R_BASELINE_S, 5),
                  note="Section 8 removal duration check: t_r halved"),
        _run_spec("RC_tr_double", "checks", "RC", {}, t_r=round(2.0 * T_R_BASELINE_S, 5),
                  note="Section 8 removal duration check: t_r doubled"),
        _run_spec("D0_mesh4", "checks", "D0", {"col79_bow_over_L": 0.001, "east_subdiv": 4, "dt_min": 1.0e-4},
                  note="Section 8 east-zone mesh refinement (east_subdiv=4) on D0"),
        _run_spec("RC_mesh4", "checks", "RC", {"east_subdiv": 4, "dt_min": 1.0e-4}, t_r=T_R_BASELINE_S,
                  note="Section 8 east-zone mesh refinement (east_subdiv=4) on RC"),
    ])

    # 3. Column 79 removal-length sweep (R1..R9: Fl 14-N to 14)
    for n in range(1, 10):
        specs.append(
            _run_spec(f"R{n}", "removal", f"R{n}", {}, t_r=T_R_BASELINE_S,
                      note=f"Col 79 removed over {n} storey(s): Fl {14 - n} to 14")
        )

    # 4. Individual parameter sweeps (T1..T9 on D0 and RC)
    sweep_defs = [
        ("T1_ll0", "ll_frac", 0.0, "both", "T1: live load fraction = 0.0"),
        ("T1_ll50", "ll_frac", 0.50, "both", "T1: live load fraction = 0.50"),
        ("T2_conn075", "conn_scale", 0.75, "both", "T2: interior connection capacity x0.75"),
        ("T2_conn125", "conn_scale", 1.25, "both", "T2: interior connection capacity x1.25"),
        ("T3_splice050", "splice_scale", 0.50, "both", "T3: column splice capacity x0.50"),
        ("T3_splice150", "splice_scale", 1.50, "both", "T3: column splice capacity x1.50"),
        ("T4_slab050", "slab_scale", 0.50, "both", "T4: slab tensile/membrane capacity x0.50"),
        ("T4_slab200", "slab_scale", 2.0, "both", "T4: slab tensile/membrane capacity x2.0"),
        ("T5_fy090", "fy_scale", 0.90, "both", "T5: steel yield strength -10%"),
        ("T5_fy110", "fy_scale", 1.10, "both", "T5: steel yield strength +10%"),
        ("T6_zeta0", "collapse_zeta", 0.0, "both", "T6: collapse damping 0%"),
        ("T6_zeta20", "collapse_zeta", 0.020, "both", "T6: collapse damping 2.0%"),
        ("T7_bowL2000", "col79_bow_over_L", 0.0005, "d0_only", "T7: Col 79 bow L/2000 east"),
        ("T7_bowL500", "col79_bow_over_L", 0.0020, "d0_only", "T7: Col 79 bow L/500 east"),
        ("T8_debris", "wtc1_debris", True, "both", "T8: WTC 1 SW debris Zones 1+2"),
        ("T9_temps", "elevated_temps", True, "both", "T9: NIST Case B elevated temperatures (200C/450C)"),
    ]
    for sname, key, val, which, note in sweep_defs:
        specs.append(
            _run_spec(f"D0_{sname}", "sweeps", "D0", {"col79_bow_over_L": 0.001, key: val},
                      note=f"D0 {note}")
        )
        if which == "both":
            specs.append(
                _run_spec(f"RC_{sname}", "sweeps", "RC", {key: val}, t_r=T_R_BASELINE_S,
                          note=f"RC {note}")
            )

    return specs


def _collapse_severity_score(rec: dict[str, Any]) -> tuple[int, int, float, float]:
    """Order outcomes from least severe (most arrested) to most severe (fastest TOTAL)."""
    outcome = rec.get("outcome", "LOCAL")
    rank = OUTCOME_RANK.get(outcome, 0)
    ev = rec.get("events", {}) or {}
    n_ev = sum(1 for k in ("G1", "G2", "G3", "G4", "G5") if ev.get(k) is not None)
    g5 = ev.get("G5")
    g_earliest = min((float(ev[k]) for k in ("G1", "G2", "G3", "G4", "G5") if ev.get(k) is not None), default=999.0)
    hist = rec.get("history", {}) or {}
    max_c79 = max((float(v) for v in hist.get("col79_drop_in", [0.0])), default=0.0)
    max_north = max((float(v) for v in hist.get("north_drop_in", [0.0])), default=0.0)
    broken = int(rec.get("broken_interior_joints", 0)) + int(rec.get("broken_splices", 0))
    if outcome == "TOTAL" and g5 is not None:
        return (rank, n_ev, -float(g5), broken)
    return (rank, n_ev, -g_earliest, max_north + 0.1 * max_c79 + 0.01 * broken)


def build_combined_specs() -> list[dict[str, Any]]:
    """Construct D0_comb_arrest and D0_comb_collapse from individual D0 sweep JSONs."""
    # Physical priors if an individual sweep shows identical score to baseline
    param_candidates: dict[str, tuple[list[tuple[str, Any]], Any, Any]] = {
        "ll_frac": ([("D0_T1_ll0", 0.0), ("D0", 0.25), ("D0_T1_ll50", 0.50)], 0.0, 0.50),
        "conn_scale": ([("D0_T2_conn075", 0.75), ("D0", 1.0), ("D0_T2_conn125", 1.25)], 1.25, 0.75),
        "splice_scale": ([("D0_T3_splice050", 0.50), ("D0", 1.0), ("D0_T3_splice150", 1.50)], 1.50, 0.50),
        "slab_scale": ([("D0_T4_slab050", 0.50), ("D0", 1.0), ("D0_T4_slab200", 2.0)], 2.0, 0.50),
        "fy_scale": ([("D0_T5_fy090", 0.90), ("D0", 1.0), ("D0_T5_fy110", 1.10)], 1.10, 0.90),
        "collapse_zeta": ([("D0_T6_zeta0", 0.0), ("D0", 0.005), ("D0_T6_zeta20", 0.020)], 0.020, 0.0),
        "col79_bow_over_L": ([("D0_T7_bowL2000", 0.0005), ("D0", 0.001), ("D0_T7_bowL500", 0.0020)], 0.0005, 0.0020),
        "wtc1_debris": ([("D0", False), ("D0_T8_debris", True)], False, True),
        "elevated_temps": ([("D0", False), ("D0_T9_temps", True)], False, True),
    }

    arrest_cfg: dict[str, Any] = {}
    collapse_cfg: dict[str, Any] = {}
    for key, (opts, prior_arrest, prior_collapse) in param_candidates.items():
        loaded: list[tuple[tuple[int, int, float, float], Any, str]] = []
        for rid, val in opts:
            p = RUNS_DIR / f"{rid}.json"
            if p.exists():
                rec = json.loads(p.read_text())
                loaded.append((_collapse_severity_score(rec), val, rid))
        if len(loaded) >= 2:
            # Check whether scores actually vary across values
            distinct_scores = {x[0] for x in loaded}
            if len(distinct_scores) > 1:
                loaded.sort(key=lambda x: x[0])
                arrest_cfg[key] = loaded[0][1]
                collapse_cfg[key] = loaded[-1][1]
            else:
                arrest_cfg[key] = prior_arrest
                collapse_cfg[key] = prior_collapse
        else:
            arrest_cfg[key] = prior_arrest
            collapse_cfg[key] = prior_collapse

    return [
        _run_spec("D0_comb_arrest", "combined", "D0", arrest_cfg,
                  note="Combined D0 run: all parameters set most favourable to arrest"),
        _run_spec("D0_comb_collapse", "combined", "D0", collapse_cfg,
                  note="Combined D0 run: all parameters set most favourable to collapse"),
    ]


def _worker_settle_checkpoint(task: tuple[dict[str, Any], str, int]) -> dict[str, Any]:
    cfg_dict, ckpt_str, n_threads = task
    os.environ["OMP_NUM_THREADS"] = str(n_threads)
    ckpt_path = Path(ckpt_str)
    if ckpt_path.exists():
        return {"ckpt": ckpt_str, "cached": True, "wall_s": 0.0}

    t0 = time.perf_counter()
    cfg = cfg_from_dict(cfg_dict)
    bldg = build_wtc7_model(cfg)
    bldg.model.lib.set_threads(n_threads)
    grav = bldg.settle_gravity()
    tmp_npz = ckpt_path.with_name(f".{ckpt_path.name}.tmp.{os.getpid()}.npz")
    bldg.save_settled_checkpoint(tmp_npz)
    os.replace(tmp_npz, ckpt_path)
    wall = time.perf_counter() - t0
    return {"ckpt": ckpt_str, "cached": False, "wall_s": round(wall, 2), "grav": grav}


def _worker_execute_run(task: tuple[dict[str, Any], int, bool]) -> dict[str, Any]:
    spec, n_threads, force = task
    run_id = spec["id"]
    out_json = RUNS_DIR / f"{run_id}.json"
    if (not force) and out_json.exists():
        return json.loads(out_json.read_text())

    os.environ["OMP_NUM_THREADS"] = str(n_threads)
    t0 = time.perf_counter()
    cfg = cfg_from_dict(spec["cfg"])
    bldg = build_wtc7_model(cfg)
    bldg.model.lib.set_threads(n_threads)

    ckpt_path = checkpoint_path_for(cfg)
    if ckpt_path.exists():
        bldg.load_settled_checkpoint(ckpt_path)
        grav = {
            "from_checkpoint": ckpt_path.name,
            "t_settled_s": round(float(bldg.model.t), 4),
            "ke_over_ie": round(float(bldg.model.kinout[0] / max(bldg.model.energy[0], 1e-12)), 6),
        }
    else:
        grav = bldg.settle_gravity()

    frame_dt = 0.25 if spec.get("save_frames", False) else 0.0
    res = bldg.run_collapse(
        trigger=spec["trigger"],
        t_r=float(spec.get("t_r", T_R_BASELINE_S)),
        max_post_trigger_s=30.0,
        sample_dt=0.05,
        frame_dt=frame_dt,
    )

    frames_t = res.pop("frames_t", [])
    frames_xyz = res.pop("frames_xyz", [])
    frame_file = None
    if frame_dt > 0.0 and len(frames_t) > 0:
        FRAMES_DIR.mkdir(parents=True, exist_ok=True)
        frame_path = FRAMES_DIR / f"{run_id}.npz"
        tmp_f = frame_path.with_name(f".{frame_path.name}.tmp.{os.getpid()}.npz")
        np.savez_compressed(
            tmp_f,
            t=np.asarray(frames_t, dtype=np.float32),
            xyz=np.asarray(frames_xyz, dtype=np.float32),
        )
        os.replace(tmp_f, frame_path)
        frame_file = str(frame_path.relative_to(ROOT))

    res["id"] = run_id
    res["group"] = spec["group"]
    res["note"] = spec.get("note", "")
    res["cfg"] = spec["cfg"]
    res["checkpoint"] = ckpt_path.name
    res["gravity_check"] = grav
    res["frame_file"] = frame_file
    res["wall_s"] = round(time.perf_counter() - t0, 2)

    _atomic_write_text(out_json, json.dumps(res, indent=2))
    return res


def _fmt_ev(val: Any) -> str:
    return f"{float(val):.2f}" if val is not None else "—"


def _evaluate_verdict(runs: dict[str, dict[str, Any]]) -> dict[str, Any]:
    d0 = runs.get("D0")
    rc = runs.get("RC")
    ru = runs.get("RU")
    ru_deb = runs.get("RU_debris")

    # Section 8 checks (if present)
    checks: dict[str, Any] = {}
    for rid, rec in runs.items():
        checks[f"energy_{rid}"] = float(rec.get("max_energy_rel_err", 0.0)) < 0.05

    if "D0_repeat" in runs and d0 is not None:
        checks["repeatability_D0"] = (runs["D0_repeat"]["outcome"] == d0["outcome"])
    if "RC_tr_half" in runs and "RC_tr_double" in runs and rc is not None:
        checks["tr_sensitivity_RC"] = (
            runs["RC_tr_half"]["outcome"] == rc["outcome"]
            and runs["RC_tr_double"]["outcome"] == rc["outcome"]
        )
    for base_id, mesh_id in (("D0", "D0_mesh4"), ("RC", "RC_mesh4")):
        if base_id in runs and mesh_id in runs:
            b, m4 = runs[base_id], runs[mesh_id]
            same_out = (b["outcome"] == m4["outcome"])
            ev_ok = True
            for g in ("G1", "G2", "G3", "G4", "G5"):
                tb, tm = b["events"].get(g), m4["events"].get(g)
                if (tb is None) != (tm is None):
                    ev_ok = False
                elif tb is not None and tm is not None:
                    tol = max(0.5, 0.10 * float(tb))
                    if abs(float(tm) - float(tb)) > tol:
                        ev_ok = False
            checks[f"mesh4_{base_id}"] = same_out and ev_ok

    # Minimum N in R1..R9 giving TOTAL
    min_rem = None
    for n in range(1, 10):
        r = runs.get(f"R{n}")
        if r and r.get("outcome") == "TOTAL":
            min_rem = n
            break

    # Primary verdict logic (phase3_preregistration.md §3)
    in_range_runs = [
        r for rid, r in runs.items()
        if rid == "D0" or rid == "RC" or (rid.startswith("R") and rid[1:].isdigit())
        or rid.startswith("D0_") or rid.startswith("RC_")
    ]
    in_range_runs = [r for r in in_range_runs if r["id"] not in ("D0_mesh4", "RC_mesh4", "D0_repeat", "RC_tr_half", "RC_tr_double")]

    total_ids = sorted([r["id"] for r in in_range_runs if r.get("outcome") == "TOTAL"])
    if d0 is None:
        raw_verdict = "PENDING"
    elif any(r.get("outcome") == "INCOMPLETE" for r in in_range_runs):
        raw_verdict = "WITHHELD_INCOMPLETE"
    elif d0.get("outcome") == "TOTAL":
        raw_verdict = "SUFFICIENT"
    elif not total_ids:
        raw_verdict = "NOT_SUFFICIENT"
    else:
        raw_verdict = "CONDITIONAL"

    section8_all_passed = bool(checks) and all(bool(v) for v in checks.values())
    verdict = raw_verdict
    if raw_verdict not in ("PENDING", "WITHHELD_INCOMPLETE") and not section8_all_passed:
        verdict = "WITHHELD (Section 8 check failed)"

    return {
        "verdict": verdict,
        "raw_outcome_verdict": raw_verdict,
        "section8_all_passed": section8_all_passed,
        "min_removal_storeys_TOTAL": min_rem if min_rem is not None else "none up to 9 storeys",
        "total_runs_in_range": total_ids,
        "headline": {
            rid: {
                "outcome": runs[rid]["outcome"],
                "events": runs[rid]["events"],
                "g3_first_col": runs[rid].get("g3_first_col"),
                "peak_east_tilt_before_g5_in": runs[rid].get("peak_east_tilt_before_g5_in"),
                "max_energy_rel_err": runs[rid].get("max_energy_rel_err"),
            }
            for rid in ("D0", "RC", "RU", "RU_debris") if rid in runs
        },
        "checks": checks,
    }


def write_summary() -> dict[str, Any]:
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    runs: dict[str, dict[str, Any]] = {}
    for p in sorted(RUNS_DIR.glob("*.json")):
        rec = json.loads(p.read_text())
        runs[rec["id"]] = rec

    summary = _evaluate_verdict(runs)
    summary["n_runs_completed"] = len(runs)
    summary["runs"] = {
        rid: {
            k: rec.get(k)
            for k in (
                "id", "group", "trigger", "outcome", "t_end_rel_s", "t_r_s",
                "events", "g3_first_col", "t_north_onset_1in",
                "peak_east_tilt_before_g5_in", "max_energy_rel_err",
                "broken_interior_joints", "broken_spandrel_joints",
                "broken_splices", "broken_slab_ties", "observational", "wall_s",
            )
        }
        for rid, rec in runs.items()
    }
    _atomic_write_text(OUT_DIR / "matrix_summary.json", json.dumps(summary, indent=2))

    # Build clean Markdown table
    order_groups = ["pilot", "checks", "removal", "sweeps", "combined"]
    lines = [
        "# Phase 3 Full-Building Collapse Matrix Summary",
        "",
        f"- **Runs completed:** {len(runs)}",
        f"- **Primary verdict (§8 gated):** `{summary['verdict']}`",
        f"- **Raw §3 outcome verdict:** `{summary['raw_outcome_verdict']}`",
        f"- **Section 8 checks all passed:** `{summary['section8_all_passed']}`",
        f"- **Minimum Col 79 removal length (`R1`–`R9`) for `TOTAL`:** {summary['min_removal_storeys_TOTAL']}",
        f"- **`TOTAL` runs:** {', '.join(summary['total_runs_in_range']) if summary['total_runs_in_range'] else 'none'}",
        "",
        "| Run ID | Group | Outcome | G1 (s) | G2 (s) | G3 (s, first col) | G4 (s) | G5 (s) | E-tilt (in.) | Energy err | Wall (s) |",
        "|---|---|---|---:|---:|---|---:|---:|---:|---:|---:|",
    ]

    ordered = sorted(
        runs.values(),
        key=lambda r: (
            order_groups.index(r["group"]) if r.get("group") in order_groups else 99,
            r["id"],
        ),
    )
    for r in ordered:
        ev = r.get("events", {}) or {}
        g3s = f"{_fmt_ev(ev.get('G3'))} ({r.get('g3_first_col') or '—'})"
        err_pct = 100.0 * float(r.get("max_energy_rel_err", 0.0))
        lines.append(
            f"| `{r['id']}` | {r.get('group', '')} | **{r['outcome']}** | "
            f"{_fmt_ev(ev.get('G1'))} | {_fmt_ev(ev.get('G2'))} | {g3s} | "
            f"{_fmt_ev(ev.get('G4'))} | {_fmt_ev(ev.get('G5'))} | "
            f"{float(r.get('peak_east_tilt_before_g5_in', 0.0)):.2f} | "
            f"{err_pct:.2f}% | {float(r.get('wall_s', 0.0)):.1f} |"
        )

    lines.extend(["", "## Section 8 Checks", ""])
    for ck, ok in sorted(summary["checks"].items()):
        lines.append(f"- `{ck}`: {'PASS' if ok else 'FAIL'}")

    _atomic_write_text(OUT_DIR / "matrix_summary.md", "\n".join(lines) + "\n")
    return summary


def select_specs(set_name: str, force: bool) -> list[dict[str, Any]]:
    base = build_base_specs()
    if set_name == "pilot":
        return [s for s in base if s["group"] == "pilot"]
    if set_name == "checks":
        return [s for s in base if s["group"] == "checks"]
    if set_name == "removal":
        return [s for s in base if s["group"] == "removal"]
    if set_name == "sweeps":
        return [s for s in base if s["group"] == "sweeps"]
    if set_name == "sweeps_d0":
        return [s for s in base if s["group"] == "sweeps" and s["id"].startswith("D0_")]
    if set_name == "sweeps_rc":
        return [s for s in base if s["group"] == "sweeps" and s["id"].startswith("RC_")]
    if set_name == "combined":
        return build_combined_specs()
    if set_name == "core":
        return [s for s in base if s["group"] in ("pilot", "checks", "removal")]
    if set_name == "all":
        return base + build_combined_specs()
    raise ValueError(f"Unknown --set {set_name!r}")


def _run_specs_parallel(specs: list[dict[str, Any]], workers: int, threads: int, force: bool) -> None:
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    pending = [s for s in specs if force or not (RUNS_DIR / f"{s['id']}.json").exists()]
    print(f"[phase3] selected={len(specs)} pending={len(pending)} workers={workers} threads={threads}", flush=True)
    if not pending:
        return

    # Pre-settle missing checkpoints only when reused by >= 2 pending runs;
    # single-use configs settle directly in memory in _worker_execute_run to save disk space.
    sig_counts: dict[str, int] = {}
    for s in pending:
        sig = checkpoint_signature(cfg_from_dict(s["cfg"]))
        sig_counts[sig] = sig_counts.get(sig, 0) + 1

    missing_ckpts: dict[str, tuple[dict[str, Any], str]] = {}
    for s in pending:
        cfg = cfg_from_dict(s["cfg"])
        cp = checkpoint_path_for(cfg)
        sig = checkpoint_signature(cfg)
        if sig_counts.get(sig, 0) >= 2 and (force or not cp.exists()):
            if sig not in missing_ckpts:
                missing_ckpts[sig] = (s["cfg"], str(cp))

    if missing_ckpts:
        ckpt_workers = min(2, len(missing_ckpts), max(1, workers))
        ckpt_threads = max(1, min(4, max(threads, 4 // ckpt_workers)))
        print(
            f"[phase3] pre-settling {len(missing_ckpts)} checkpoint(s) "
            f"(ckpt_workers={ckpt_workers}, ckpt_threads={ckpt_threads})...",
            flush=True,
        )
        tasks = [(cfg_d, cp_s, ckpt_threads) for cfg_d, cp_s in missing_ckpts.values()]
        with ProcessPoolExecutor(max_workers=ckpt_workers) as pool:
            for res in pool.map(_worker_settle_checkpoint, tasks):
                print(
                    f"[phase3] checkpoint {Path(res['ckpt']).name} "
                    f"cached={res['cached']} wall={res['wall_s']}s",
                    flush=True,
                )

    run_tasks = [(s, threads, force) for s in pending]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = {pool.submit(_worker_execute_run, t): t[0]["id"] for t in run_tasks}
        for fut in as_completed(futs):
            rid = futs[fut]
            rec = fut.result()
            ev = rec.get("events", {}) or {}
            print(
                f"[phase3] done {rid}: outcome={rec['outcome']} "
                f"G1={ev.get('G1')} G2={ev.get('G2')} G3={ev.get('G3')} "
                f"G4={ev.get('G4')} G5={ev.get('G5')} "
                f"err={100*rec.get('max_energy_rel_err', 0):.2f}% "
                f"wall={rec.get('wall_s')}s free={_disk_free_gb(OUT_DIR):.2f}GB",
                flush=True,
            )


def main() -> None:
    ap = argparse.ArgumentParser(description="Run pre-registered Phase 3 WTC 7 collapse matrix.")
    ap.add_argument(
        "--set",
        choices=["pilot", "checks", "removal", "sweeps", "sweeps_d0", "sweeps_rc", "combined", "core", "all"],
        default="pilot",
    )
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    free_gb = _disk_free_gb(ROOT)
    print(f"[phase3] free disk before run: {free_gb:.2f} GB", flush=True)
    if free_gb < 2.0:
        raise RuntimeError(f"Refusing to run with {free_gb:.2f} GB free (< 2.0 GB safety floor)")

    if args.set == "all":
        # Run base specs first so combined runs inspect finished D0 sweep JSONs
        base_specs = [s for s in build_base_specs()]
        _run_specs_parallel(base_specs, args.workers, args.threads, args.force)
        comb_specs = build_combined_specs()
        _run_specs_parallel(comb_specs, args.workers, args.threads, args.force)
    else:
        specs = select_specs(args.set, args.force)
        _run_specs_parallel(specs, args.workers, args.threads, args.force)

    summary = write_summary()
    print(
        f"[phase3] summary written: completed={summary['n_runs_completed']} "
        f"verdict={summary['verdict']} free={_disk_free_gb(OUT_DIR):.2f}GB",
        flush=True,
    )


if __name__ == "__main__":
    main()

