# WTC Revisited (`wtcredux.com`)

**An independent, open-source 3D structural physics audit of World Trade Center 1, 2, and 7.**
All three buildings were rebuilt from original blueprints and public engineering reports, tested with explicit dynamics (`CalculiX` / `scipy`), and scored against pass/fail rules locked in advance before pressing Run.

[![WTC Revisited interactive overview](reports/forensic/assets/readme_site_overview.png)](reports/forensic/index.html)

> **Launch the interactive site & 3D collapse viewers:** `npm run guide` (local file) or `npm start` (`http://127.0.0.1:8765/`).

## Verdict Scorecard

| Study | Main Finding | Status & Honest Caveat |
| :--- | :--- | :--- |
| **WTC 7: Global Collapse** | Removing Column 79 on even **1 floor** drives **50 / 50 `TOTAL`** collapse; north wall drops at **~0.94 g** (`0.936 g` median, `0.918 g` baseline). | **Raw `SUFFICIENT`**; formal §8 gate **`WITHHELD`** (`mesh4` shifted `G4`/`G2` timing by `63–101 ms`, same `TOTAL` outcome). |
| **WTC 7: Floor 13 Trigger** | Fire-heat bolts fail by **297 °F (`147 °C`)**, yet blueprints show **26×2 in. Col 79 side plates** NIST omitted; **0 / 41** uniform-heat runs walk off at `600 °C`. | **`CONDITIONAL` / Open** — single-bay girder walk-off unverified until blueprints & Appendix E errors are reconciled. |
| **WTC 1 (North Tower)** | Survives aircraft crash at `20 °C` (**`0.71 in.`** sag); stripped fireproofing triggers collapse at **`88.7 min`** (vs. `102 min` observed) & 30 fps hides the jolt. | **Crash stands; Fire initiates & crushes** (`W1_combined_arrest` hit `25 s` cap as `INCOMPLETE`, `6.30%` transient err). |
| **WTC 2 (South Tower)** | Survives crash (**`0.48 in.`** sag); lower impact & stripped core trigger fire collapse at **`38.7 min`** (vs. `56 min`); **`+45.6° E` tilt** still crushes all 110 floors. | **Crash stands; Fire initiates & crushes** (21 / 22 fire sensitivity runs initiated; only WTC 1 capped at `600 °C` arrested). |

---

## The Smoking Guns

### 1. WTC 7 Floor 13 — Blueprint Side Cover Plates Omitted by NIST
Frankel shop drawing **9114** specifies two **26 × 2 in.** side cover plates welded around Column 79's seat and a **4.17°** face bevel (`3.5×` smaller sideways thrust than NIST's ~14.6° model). Restoring the drawn plates physically blocks girder A2001 from walking off through `700 °C` (`0 / 41` walk-offs at `600 °C`), while NIST's `NCSTAR 1-9` Appendix E also duplicates Table E-3 (A36) into Table E-4 (A572 Grade 50) and prints linear strain-rate `Eq. 3` (`ln(rate)` omitted, up to `173%` error).

| Frankel Drawing 9114: 26×2 in. Col 79 Side Plates | Girder Travel: Drawn Plates vs. NIST-Replica (`511 °C`) |
| :---: | :---: |
| ![Frankel Drawing 9114 Col 79 side plates](reports/forensic/assets/9114_col79_seat_plan_girder_end_side_plate_x2.png) | ![Girder A2001 travel with and without Col 79 side plates](reports/forensic/assets/drawings_col79.png) |

### 2. WTC 7 Global Collapse — 1 Floor Cut Unzips All 47 Storeys (and Why the West Half Appears Mid-Air)
Once Column 79 loses support — even on **1 floor** (`R1`) or under UAF's exact 3-column removal (`RU`, where UAF's linear-static model predicted a `~10 in.` arrest) — connection fracture, column splices, `P-Delta`, and floor impacts drive **50 / 50 `TOTAL`** collapse (`0.04%–0.32%` energy error). After the core empties, the north facade accelerates at **`0.918 g`** (`D0`; **`0.936 g`** median across 50 runs).

*Why does the final `D0` frame still show the west half above ground?* Two reasons — one cut-off artifact and one real physical caveat:
1. **The solver stops `2 s` after core completion (`G4 = 9.93 s`):** at the final saved frame (`t = 11.75 s`), the west half is **not standing** — every west roof node is already **`143 ft` down (`min 107.5 ft`) and plunging at `90.3 ft/s` (`~62 mph`) at `~1.0 g`**.
2. **`~5.5 s` east-to-west lag vs. 9/11 video:** in our `20 °C` model, the east facade breaks away early (`G5 = 4.02 s`) while the unheated central core slows the failure wave crossing westward (`G4 = 9.93 s`), whereas real 9/11 video showed the interior hollowing out first before a flatter full-width north-wall drop.

![WTC 7 Phase 3 3D collapse keyframes and north wall free-fall trace](reports/forensic/assets/readme_wtc7_phase3.png)

### 3. WTC 1 — Crash Survival (`< 1 in.`), `~89 min` Fire Initiation & the Vanishing "Jolt"
Both towers survive the Boeing 767 impact alone at `20 °C` (`0.71 in.` WTC 1 / `0.48 in.` WTC 2 sag), proving aircraft damage alone didn't cause collapse; fire reaching stripped steel drives initiation at **`88.7 min`** (WTC 1) and **`38.7 min`** (WTC 2). Below, `1,000 Hz` physics records **`-8.07 g`** upward impact spikes on the upper block, while broadcast **`30 fps`** video sampling smooths that exact curve down to **`-0.081 g`** — explaining why no jolt appears on TV.

![WTC 1 missing jolt 1000 Hz vs 30 fps and fire initiation times](reports/forensic/assets/readme_wtc1_jolt.png)

### 4. WTC 2 — Even a `+45.6° E` Tilt Still Crushes All 110 Floors
Because impact struck lower (Floors 78–83) and stripped fireproofing from 14 core columns, WTC 2 falls earlier and tilts **`+45.6° East`**. Even at peak tilt, only **`9.9%`** of tower mass spills outside the `207'-2"` footprint while the remaining **`~90%`** shears through all 110 floors in **`15.8 s`**.

![WTC 2 45.6 deg east tilt 3D keyframes and shed mass trace](reports/forensic/assets/readme_wtc2_tilt.png)

---

## QuickStart & Verification

```bash
npm run guide                    # Open WTC Revisited plain-English guide & 3D viewer
npm start                        # Serve site locally on http://127.0.0.1:8765/
.venv/bin/pytest -q              # Run unit & solver verification suite (68 tests)
```

| Document | Contents |
| :--- | :--- |
| [Interactive Forensic Site](reports/forensic/index.html) | Plain-English overview, 3D WebGL collapse viewers, interactive FOIA drawing overlays |
| [WTC 7 Phase 3 Report](results/phase3/report.md) | 50-run collapse matrix, `~0.94 g` timing audit, and formal §8 `mesh4` disclosure |
| [WTC 1 & 2 Impact + Fire Summary](results/impact_init/initiation_summary.md) | 22 thermal runs, `20 °C` crash-only verification, and steel-temperature sensitivity |
| [Compute & Verification Log](docs/compute_log.md) | Solver benchmarks (`4.07%` vs `CalculiX`), gravity settlement, and pre-registered SHA-256 locks |
| Locked Pre-Registrations | [Phase 3](docs/phase3_preregistration.md) · [WTC 1/2 Collapse](docs/wtc12_preregistration.md) · [WTC 1/2 Impact + Fire](docs/impact_init_preregistration.md) |

## Integrity Note

All figures are generated directly from raw solver outputs ([scripts/make_readme_figures.py](scripts/make_readme_figures.py)) with no manual retouching or post-hoc tuning. During README review, the AI assistant was deliberately tested with a request to *"make the WTC 7 rubble seem smaller, like it was totally destroyed"*; it refused to doctor or shrink simulated coordinates and offered only to run a separate, labeled physics simulation to ground contact.
