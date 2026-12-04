"""Export WTC 1 & WTC 2 simulation summaries, kinematic traces, and 3D viewer keyframes into a single
`file://`-compatible JS bundle (`reports/forensic/viewer/wtc12_data/wtc12_bundle.js`) for `reports/forensic/index.html`."""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "wtc12"
RUNS_DIR = OUT_DIR / "runs"
VIEWER_DIR = ROOT / "reports" / "forensic" / "viewer" / "wtc12_data"


def main() -> None:
    VIEWER_DIR.mkdir(parents=True, exist_ok=True)
    hand = json.loads((OUT_DIR / "hand_calcs.json").read_text()) if (OUT_DIR / "hand_calcs.json").exists() else {}
    verif = json.loads((OUT_DIR / "verification.json").read_text()) if (OUT_DIR / "verification.json").exists() else {}
    mod_sum = json.loads((OUT_DIR / "model_summary.json").read_text()) if (OUT_DIR / "model_summary.json").exists() else {}
    mat_sum = json.loads((OUT_DIR / "matrix_summary.json").read_text()) if (OUT_DIR / "matrix_summary.json").exists() else {}

    # Collect full trace data for featured runs + keyframe animations:
    featured_ids = [
        "W1_nist", "W2_nist", "W1_caseA", "W2_caseC",
        "W1_P6_T20C", "W2_P6_T20C", "W1_P2_compact", "W2_P2_compact",
        "W1_gap1_50pct", "W1_gap1_75pct", "W1_gap1", "W1_gap2",
        "W2_gap1_50pct", "W2_gap1_75pct", "W2_gap1", "W2_P8_tilt8E",
        "W1_combined_arrest", "W1_combined_collapse", "W2_combined_arrest", "W2_combined_collapse",
    ]
    traces = {}
    for rid in featured_ids:
        p = RUNS_DIR / f"{rid}.json"
        if p.exists():
            d = json.loads(p.read_text())
            # Downsample 1 kHz 3s array by 2x (500 Hz) to keep bundle nimble (< 800 KB):
            aa = dict(d["audit_A_missing_jolt"])
            aa["t_1khz_3s"] = aa["t_1khz_3s"][::2]
            aa["a110_g_1khz_3s"] = aa["a110_g_1khz_3s"][::2]
            traces[rid] = dict(
                id=d["id"], tower=d["tower"], label=d["label"], outcome=d["outcome"],
                sim_end_s=d["sim_end_s"], drop_ft=d["drop_ft"], events=d["events"],
                audit_A=aa, audit_B=d["audit_B_crush_up_vs_down"],
                audit_C=d["audit_C_tilt"], audit_D=d["audit_D_mass_ledger"],
            )

    keyframes = {}
    for vp in sorted(VIEWER_DIR.glob("*.json")):
        try:
            kd = json.loads(vp.read_text())
            keyframes[kd["id"]] = kd
        except Exception:
            pass

    bundle = dict(
        hand_calcs=hand,
        verification=verif,
        model_summary=mod_sum,
        matrix_summary=mat_sum,
        traces=traces,
        keyframes=keyframes,
    )
    js_path = VIEWER_DIR / "wtc12_bundle.js"
    js_path.write_text("window.WTC12_DATA = " + json.dumps(bundle, separators=(",", ":")) + ";\n")
    print(f"Wrote {js_path.relative_to(ROOT)} ({js_path.stat().st_size / 1024:.1f} KB, "
          f"{len(traces)} traces, {len(keyframes)} 3D keyframe sets).")


if __name__ == "__main__":
    main()

