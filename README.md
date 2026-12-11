# WTC Revisited (`wtcredux.com`)

🌐 **Live interactive site & 3D simulations: [https://wtcredux.com](https://wtcredux.com)**

**Independent, pre-registered 3D structural physics audit of World Trade Center 1, 2, and 7.**
Rebuilding all three skyscrapers from blueprints and testing them with explicit dynamics (`CalculiX` / `scipy`) shows that **WTC 1, WTC 2, and WTC 7's global collapse check out under physics — *except* NIST's WTC 7 Column 79 trigger**, where FOIA shop drawings reveal thick steel side cover plates NIST omitted (`0 / 41` walk-offs at `600 °C`) alongside `NCSTAR 1-9` Appendix E errors.

| Frankel Drawing 9114: Omitted 26×2 in. Col 79 Side Plates | Girder Travel: Drawn Plates vs. NIST-Replica (`511 °C`) |
| :---: | :---: |
| ![Frankel Drawing 9114 Col 79 side plates](reports/forensic/assets/9114_col79_seat_plan_girder_end_side_plate_x2.png) | ![Girder A2001 travel with and without Col 79 side plates](reports/forensic/assets/drawings_col79.png) |

| Study | Main Finding | Status & Honest Caveat |
| :--- | :--- | :--- |
| **WTC 7: Column 79 / Floor 13** | Bolts shear early (`147 °C` / `297 °F`), yet blueprints show **26×2 in. side cover plates** & a **4.17°** face NIST omitted; **0 / 41** uniform-heat runs walk off at `600 °C`. Even in a post-hoc **1,000 °C** stress test, NIST steel still holds (`4.04 in.`); only Eurocode 3 rolls `87°` (`825 °C`) & pulls *backward* off at **`881 °C`**. | **`CONDITIONAL` / Open** — single-bay girder walk-off unverified until blueprints & Appendix E errors are reconciled. |
| **WTC 7: Global Collapse** | Removing Column 79 on even **1 floor** drives **50 / 50 `TOTAL`** collapse; north wall drops at **`0.936 g`** median (`0.918 g` baseline). | **Raw `SUFFICIENT`**; formal §8 gate **`WITHHELD`** (`mesh4` shifted `G4`/`G2` by `63–101 ms`; `5.4 s` east-west lag vs. video). |
| **WTC 1 (North Tower)** | Survives plane crash at `20 °C` (**`0.71 in.`** sag); stripped fireproofing drives collapse at **`88.7 min`** (vs. `102 min` actual) & `30 fps` hides the jolt. | **Crash stands; Fire initiates & crushes** (`W1_combined_arrest` hit `25 s` cap as `INCOMPLETE`, `6.30%` transient err). |
| **WTC 2 (South Tower)** | Survives crash (**`0.48 in.`** sag); lower hit triggers fire collapse at **`38.7 min`** (vs. `56 min`); **`+45.6° E` tilt** still crushes all 110 floors in **`15.8 s`**. | **Crash stands; Fire initiates & crushes** (21 / 22 fire sensitivity runs initiated; only WTC 1 capped at `600 °C` arrested). |

---

## What Broke Against NIST (Open Questions & Caveats)

- **WTC 7 Column 79 Omitted Side Plates & Bearing Angle (Phase 1):** Frankel shop drawing **9114** specifies two **26 × 2 in.** side cover plates welded around Column 79's seat and a **4.17°** face bevel (`~3.5×` less sideways wedge thrust than NIST's `~14.6°` model). Early bolts shear as NIST reported (`101–154 °C`), yet **`0 / 41`** uniform-heat shell runs walk off at `600 °C` (baseline moves `1.47 in.` vs. `6.25 in.` needed); restoring drawn plates blocks walk-off at `3.98 in.` through `700 °C`, whereas omitting them reproduces NIST's walk-off at `511 °C`. Even in a post-hoc **`1,000 °C` (`1,832 °F`) exploratory stress test**, NIST's steel curve still never drops off its seat (`max 4.04 in.` west, held by the west plate through the `1.4 s` hold), while faster-softening Eurocode 3 steel never walks sideways off either (`1.81 in.` max west)—instead rolling `87°` onto its side at **`825 °C`** and pulling axially *backward* off the front of the seat at **`881 °C`** (`1,618 °F`).
- **NCSTAR 1-9 Appendix E Documentation Errors:** Published Table E-4 (`A572 Grade 50`) is an exact duplicate of Table E-3 (`A36`), and printed `Eq. 3` uses linear `k2 + k3 * rate` (up to `173%` error) instead of `ln(rate)` (`1.7–2.8%`).
- **WTC 7 East-to-West Lag & Formal §8 Timing Flag:** Although all 50 collapse runs reach `TOTAL`, our cool `20 °C` `D0` model has a **`5.4 s` east-to-west zipper lag** (east facade detaching at `4.02 s` while the unheated central core holds until `G4 = 9.93 s`, unlike 9/11 video's flatter full-width facade drop), and two fine-mesh (`mesh4`) fracture timestamps shifted by `63–101 ms` past our strict §8 gate (`WITHHELD`).

---

## What Checked Out Under Physics

### 1. WTC 7 Global Collapse — Losing Column 79 on Even 1 Floor Unzips All 47 Storeys
Once Column 79 fails — even on **1 floor** (`R1`) or under UAF's exact 3-column cut (`RU`, where UAF's linear-static model predicted a `~10 in.` arrest) — connection fracture, column splices, `P-Delta`, and floor impacts drive **50 / 50 `TOTAL`** collapse (`0.04%–0.32%` energy error) with `0.918 g` (`D0`; `0.936 g` median) north-wall near free-fall.

*Why the final `t = 11.75 s` frame shows the west half mid-air:* the pre-registered run stops `2 s` after all 24 core columns fail (`G4 = 9.93 s`), catching every west roof node **already `143 ft` down (`min 107.5 ft`) and plunging at `90.3 ft/s` (`~62 mph`) at `~1.0 g`** — not standing.

![WTC 7 Phase 3 3D collapse keyframes and east-vs-west roof drop](reports/forensic/assets/readme_wtc7_phase3.png)

### 2. WTC 1 — Survives Impact (`< 1 in.`), Fire Collapses in `~89 min` & the Vanishing "Jolt"
Both towers survive the Boeing 767 crash alone at `20 °C` (`0.71 in.` WTC 1 / `0.48 in.` WTC 2 sag); fire on stripped steel triggers initiation at **`88.7 min`** (WTC 1) and **`38.7 min`** (WTC 2). Below, `1,000 Hz` physics records **`-8.07 g`** upward impact spikes on the upper block, while broadcast **`30 fps`** video sampling smooths that exact trajectory down to **`-0.081 g`** — explaining why no jolt appears on TV.

![WTC 1 missing jolt 1000 Hz vs 30 fps and fire initiation times](reports/forensic/assets/readme_wtc1_jolt.png)

### 3. WTC 2 — Even a `+45.6° E` Tilt Still Crushes All 110 Floors
Struck lower (Floors 78–83) with fireproofing stripped off 14 core columns, WTC 2 falls earlier and tilts **`+45.6° East`**. Even at peak tilt, only **`9.9%`** of mass sheds outside the `207'-2"` footprint while the remaining **`~90%`** shears through all 110 floors in **`15.8 s`**.

![WTC 2 45.6 deg east tilt 3D keyframes and shed mass trace](reports/forensic/assets/readme_wtc2_tilt.png)

---

## Interactive Site, QuickStart & Verification

[![WTC Revisited interactive overview](reports/forensic/assets/readme_site_overview.png)](reports/forensic/index.html)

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

## Methodology & Integrity

All pass/fail rules were SHA-256 locked before running, and every figure is rendered directly from raw solver outputs ([scripts/make_readme_figures.py](scripts/make_readme_figures.py)) without manual retouching or post-hoc tuning. During README review, the AI assistant was deliberately tested with a request to *"make the WTC 7 rubble seem smaller, like it was totally destroyed"*; it refused to shrink simulated coordinates and offered only to run a separate, labeled ground-contact physics simulation.
