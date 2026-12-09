"""Export Phase 3 WTC 7 verification, 50-run matrix summary, kinematic traces,
and 3D collapse wireframe animations into a `file://`-compatible JS bundle
(`reports/forensic/viewer/phase3_data/phase3_bundle.js`) for `reports/forensic/index.html`.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from phase3.building_model import (  # noqa: E402
    INTERIOR_COLS_24,
    PERIMETER_RING_UPPER,
    BuildingConfig,
    build_wtc7_model,
)

OUT_DIR = ROOT / "results" / "phase3"
RUNS_DIR = OUT_DIR / "runs"
FRAMES_DIR = OUT_DIR / "frames"
VIEWER_DIR = ROOT / "reports" / "forensic" / "viewer" / "phase3_data"


def _build_wireframe_layout() -> dict:
    """Build compact node-index list and static topological segment pairs on the baseline model."""
    bldg = build_wtc7_model(BuildingConfig(east_subdiv=2, col79_bow_over_L=0.001))

    sample_floors = [2, 5, 7, 10, 14, 18, 22, 26, 30, 34, 38, 42, 46, 48]

    # Sample all 24 interior columns + perimeter ring (every 2nd col plus key East/North/corner cols)
    key_perim = {
        "1", "3", "5", "7", "9", "11", "13", "14", "14A", "15", "17", "19", "21", "23", "25",
        "26", "27", "28", "29", "31", "33", "35", "37", "39", "41", "42", "43", "44", "45",
        "46", "47", "49", "51", "53", "55", "57",
    }
    sample_perim = [c for c in PERIMETER_RING_UPPER if c in key_perim]

    node_to_local: dict[int, int] = {}
    node_ids: list[int] = []

    def reg(nid: int) -> int:
        idx = node_to_local.get(nid)
        if idx is None:
            idx = len(node_ids)
            node_ids.append(int(nid))
            node_to_local[nid] = idx
        return idx

    def col_nid(cid: str, fl: int) -> int | None:
        if (cid, fl) in bldg.col_nodes_bot:
            return bldg.col_nodes_bot[(cid, fl)]
        if fl < 7 and cid.isdigit() and 47 <= int(cid) <= 53:
            return bldg.col_nodes_bot.get((f"{cid}A", fl))
        if fl < 7:
            rep = {"58": "58C", "59": "58B", "61": "61A", "76": "E3", "78": "78A"}
            if cid in rep:
                return bldg.col_nodes_bot.get((rep[cid], fl))
        return None

    perim_segs: list[int] = []
    core_segs: list[int] = []
    col79_segs: list[int] = []
    pent_segs: list[int] = []

    # 1. Columns (vertical segments across sampled floors) & horizontal spandrel rings
    for fl_idx, fl in enumerate(sample_floors):
        ring_idxs = []
        for c in sample_perim:
            nid = col_nid(c, fl)
            ring_idxs.append(reg(nid) if nid is not None else None)
        for k in range(len(sample_perim)):
            a, b = ring_idxs[k], ring_idxs[(k + 1) % len(sample_perim)]
            if a is not None and b is not None:
                perim_segs.extend((a, b))

        # Horizontal tie rings along interior rows/cols (subset at Fl 5, 7, 14, 22, 30, 38, 48 for crisp readability)
        if fl in (5, 7, 14, 22, 30, 38, 48):
            for c_a, c_b in (
                ("44", "79"), ("79", "80"), ("80", "81"), ("81", "26"),
                ("76", "79"), ("77", "80"), ("78", "81"),
                ("73", "76"), ("70", "73"), ("67", "70"), ("64", "67"), ("61", "64"), ("58", "61"),
                ("76", "46"), ("79", "37"), ("80", "35"), ("81", "31"),
                ("58", "60"), ("61", "63"), ("64", "66"), ("67", "69"), ("70", "72"), ("73", "75"), ("76", "78"),
            ):
                na, nb = col_nid(c_a, fl), col_nid(c_b, fl)
                if na is not None and nb is not None:
                    core_segs.extend((reg(na), reg(nb)))

        if fl_idx + 1 < len(sample_floors):
            fl_next = sample_floors[fl_idx + 1]
            for c in sample_perim:
                na, nb = col_nid(c, fl), col_nid(c, fl_next)
                if na is not None and nb is not None:
                    perim_segs.extend((reg(na), reg(nb)))
            for c in INTERIOR_COLS_24:
                na, nb = col_nid(c, fl), col_nid(c, fl_next)
                if na is not None and nb is not None:
                    target = col79_segs if c == "79" else core_segs
                    target.extend((reg(na), reg(nb)))

    # 2. East & West Penthouse columns + roof grid (from Model Roof Fl 48 up to Penthouse top)
    ep_nodes = bldg.east_pent_nodes
    wp_nodes = bldg.west_pent_nodes
    # Connect penthouse nodes sequentially & down to roof cols matching `building_model.py`
    ep_cols = ["76", "77", "79", "80", "81", "44", "43", "41", "39", "37", "35"]
    wp_cols = ["58", "59", "61", "62", "64", "65", "67", "68", "70", "71", "73", "74"]
    ep_map = {c: reg(int(ep_nodes[i])) for i, c in enumerate(ep_cols)}
    if len(ep_nodes) > len(ep_cols):
        ep_map["P17"] = reg(int(ep_nodes[-1]))
    wp_map = {c: reg(int(wp_nodes[i])) for i, c in enumerate(wp_cols)}

    for c in ep_cols:
        nr = col_nid(c, 48)
        if nr is not None:
            pent_segs.extend((reg(nr), ep_map[c]))
    for a, b in (
        ("44", "P17"), ("P17", "79"), ("79", "80"), ("80", "81"), ("76", "77"),
        ("76", "79"), ("77", "80"), ("44", "43"), ("43", "41"), ("41", "39"), ("39", "37"), ("37", "35"),
        ("79", "39"), ("80", "35"), ("P17", "41"),
    ):
        if a in ep_map and b in ep_map:
            pent_segs.extend((ep_map[a], ep_map[b]))

    for c in wp_cols:
        nr = col_nid(c, 48)
        if nr is not None:
            pent_segs.extend((reg(nr), wp_map[c]))
    for a, b in (
        ("58", "61"), ("61", "64"), ("64", "67"), ("67", "70"), ("70", "73"),
        ("59", "62"), ("62", "65"), ("65", "68"), ("68", "71"), ("71", "74"),
        ("58", "59"), ("61", "62"), ("64", "65"), ("67", "68"), ("70", "71"), ("73", "74"),
    ):
        pent_segs.extend((wp_map[a], wp_map[b]))

    return {
        "node_ids": np.asarray(node_ids, dtype=np.int32),
        "perim_segs": perim_segs,
        "core_segs": core_segs,
        "col79_segs": col79_segs,
        "pent_segs": pent_segs,
    }


def main() -> None:
    VIEWER_DIR.mkdir(parents=True, exist_ok=True)
    mod_sum = json.loads((OUT_DIR / "model_summary.json").read_text()) if (OUT_DIR / "model_summary.json").exists() else {}
    mat_sum = json.loads((OUT_DIR / "matrix_summary.json").read_text()) if (OUT_DIR / "matrix_summary.json").exists() else {}
    bench_sum = json.loads((OUT_DIR / "benchmark.json").read_text()) if (OUT_DIR / "benchmark.json").exists() else {}

    wf = _build_wireframe_layout()
    idx_arr = wf["node_ids"]

    pilot_meta = {
        "D0": "D0: NIST 9-Storey Col 79 Damage State (Baseline)",
        "RC": "RC: NIST Classic Col 79 Fl 11–13 Removal (20 °C)",
        "RU": "RU: UAF Benchmark Cols 79,80,81 Fl 6–13 Removal",
        "RU_debris": "RU_debris: UAF Benchmark + T8 WTC 1 Debris",
    }

    keyframes = {}
    traces = {}
    for rid, label in pilot_meta.items():
        rpath = RUNS_DIR / f"{rid}.json"
        fpath = FRAMES_DIR / f"{rid}.npz"
        if rpath.exists():
            rj = json.loads(rpath.read_text())
            traces[rid] = {
                "id": rid,
                "label": label,
                "outcome": rj["outcome"],
                "events": rj["events"],
                "g3_first_col": rj.get("g3_first_col"),
                "t_north_onset_1in": rj.get("t_north_onset_1in"),
                "peak_east_tilt_before_g5_in": rj.get("peak_east_tilt_before_g5_in"),
                "max_energy_rel_err": rj.get("max_energy_rel_err"),
                "observational": rj.get("observational", {}),
                "history": rj.get("history", {}),
            }
        if fpath.exists():
            arr = np.load(fpath)
            t_vec = arr["t"]
            xyz = arr["xyz"][:, idx_arr, :]  # (nf, n_pts, 3) in inches
            # Subsample frames slightly if long so total bundle stays compact
            frames = []
            for fi in range(len(t_vec)):
                pts_flat = np.rint(xyz[fi].ravel()).astype(int).tolist()
                frames.append({"t": round(float(t_vec[fi]), 3), "pts": pts_flat})
            keyframes[rid] = {
                "id": rid,
                "label": label,
                "outcome": traces.get(rid, {}).get("outcome", "TOTAL"),
                "n_pts": int(len(idx_arr)),
                "perim_segs": wf["perim_segs"],
                "core_segs": wf["core_segs"],
                "col79_segs": wf["col79_segs"],
                "pent_segs": wf["pent_segs"],
                "frames": frames,
            }

    # Also include kinematic traces (without 3D frames) for key threshold / sensitivity runs
    for rid in ("R1", "R5", "R9", "D0_T1_ll0", "D0_T3_splice150", "D0_T7_bowL2000", "D0_comb_arrest", "D0_comb_collapse"):
        rp = RUNS_DIR / f"{rid}.json"
        if rp.exists():
            rj = json.loads(rp.read_text())
            traces[rid] = {
                "id": rid,
                "label": rid,
                "outcome": rj["outcome"],
                "events": rj["events"],
                "g3_first_col": rj.get("g3_first_col"),
                "t_north_onset_1in": rj.get("t_north_onset_1in"),
                "peak_east_tilt_before_g5_in": rj.get("peak_east_tilt_before_g5_in"),
                "max_energy_rel_err": rj.get("max_energy_rel_err"),
                "observational": rj.get("observational", {}),
                "history": rj.get("history", {}),
            }

    bundle = {
        "model_summary": mod_sum,
        "matrix_summary": mat_sum,
        "benchmark": bench_sum,
        "traces": traces,
        "keyframes": keyframes,
    }
    js_path = VIEWER_DIR / "phase3_bundle.js"
    js_path.write_text("window.WTC7_P3_DATA = " + json.dumps(bundle, separators=(",", ":")) + ";\n")
    size_kb = js_path.stat().st_size / 1024.0
    print(f"Wrote {js_path.relative_to(ROOT)} ({size_kb:.1f} KB, {len(traces)} traces, {len(keyframes)} 3D runs).")


if __name__ == "__main__":
    main()

