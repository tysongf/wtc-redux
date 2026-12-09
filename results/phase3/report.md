# WTC 7 Phase 3 Forensic Report: Column 79 Failure and Global Collapse

## Executive Summary & Pre-Registered Verdict

Under pre-registration [docs/phase3_preregistration.md](../../docs/phase3_preregistration.md) (`SHA-256: ae4ef1f3f1dd05ca3b1d7885270c055e7c12709836e6a8afb9d22f8851ff6cf5`), Phase 3 tests the conditional structural question:

> **If Column 79 loses its lateral or axial support over part of its height, does WTC 7, as drawn and under NIST service gravity loads (`DL + SDL + 0.25 LL`), collapse completely (`TOTAL`)?**

Across all **50 / 50** pre-registered 47-storey full-building nonlinear dynamic runs (`wtc7/xfe`, explicit central difference with 3D co-rotational fibre beam-columns, coupled 6-DOF breakable connections, two-storey column splices, and mass-conserving storey-to-storey floor impact):

- **Outcome consistency (`50 / 50` `TOTAL`):** Every single run — including NIST's 9-storey unbraced Column 79 damage state (`D0`), NIST's classic 2-storey Floor 11–13 removal (`RC`), UAF's 3-column 7-storey removal (`RU` & `RU_debris`), all 9 single-to-nine-storey Column 79 removal runs (`R1`–`R9`, **minimum removal length = 1 storey**), all 30 single-parameter sweeps (`T1`–`T9` on `D0` and `RC`), and both extreme combined `D0` bounds (`D0_comb_arrest`, `D0_comb_collapse`) — resulted in **`TOTAL`** collapse (`G4` and `G5` both occurred) with **`0` `LOCAL`**, **`0` `PARTIAL`**, and **`0` `INCOMPLETE`** runs.
- **Raw §3 outcome verdict:** **`SUFFICIENT`** (`D0` reaches `TOTAL` collapse; Column 79 failure / loss of lateral bracing is sufficient under service gravity to drive global progressive collapse of the entire building).
- **Formal §8 gated status (honest disclosure):** **`WITHHELD (Section 8 check failed)`** because of two small event-timing misses (`63 ms` and `101 ms` over tolerance) on the east-zone `4 el/member` mesh refinement checks (`mesh4_D0`: `G4` shifted from `9.93 s` to `10.98 s`, `+10.63%` vs. `10.0%` gate; `mesh4_RC`: `G2` shifted from `2.60 s` to `1.99 s`, `-0.60 s` vs. `0.50 s` gate), even though both `mesh4` runs converged to the identical `TOTAL` outcome, identical first-neighbour failure (`Column 76`), and `8/10` individual `G`-event times passed within tolerance. Per §8 ("No check is waived after seeing results"), the formal §8 gate flag is reported openly as `FAIL` rather than tuned or waived.
- **Phase 1 / Phase 2 boundary:** Phase 3 is strictly conditional on Column 79 losing support; it does **not** establish why Column 79 failed. Phase 1 (`NCSTAR 1-9` Floor 13 thermal push-off vs. thermal weakening) remains open, and Phase 2 (fire temperature histories) was skipped (`20 °C` baseline steel everywhere except `T9`).

---

## 1. Solver & Structural Model Verification (§8)

| Check | Result | Criterion / Target | Status | Source |
|---|---|---|---|---|
| Unit test suite (`.venv/bin/pytest -q`) | `68 passed in 56.00 s` | Closed-form Euler, catenary, portal, `2x` dynamic amplification, momentum/mass | **PASS** | `pytest` |
| CalculiX 2.20 3D benchmark | Peak Floor 1 drop `2.9371 / 2.9254 in.` vs. `2.8107 in.` (`4.08 %`); Roof `4.07 %`; energy err `0.03–0.05 %` | Peak vertical drop within `10 %` | **PASS** | [verification.md](verification.md) |
| Full-building DOFs & elements | `24,636` nodes (`147,816` DOFs), `16,855` beams, `7,078` interior / `5,436` spandrel / `1,781` splice / `6,591` slab ties | Cantor S-14..S-23 & Frankel E12/13, E120 | — | [model_summary.md](model_summary.md) |
| Explicit time step & mass scaling | `dt = 0.000170 s` (`0.089 %` added mass); `dt_min = 1.0e-4 s` on `mesh4` | Gershgorin Courant-verified | **PASS** | [model_summary.md](model_summary.md) |
| Static gravity settling (`t = 1.85 s`) | `KE/IE = 0.000 %`, roof `max \|v_z\| = 0.0040 in./s`, energy err `0.000 %`, `0` retired beams, `0` detached joints | `KE/IE < 1 %`, `\|v_z\| < 0.10 in./s`, `0` failures | **PASS** | [model_summary.md](model_summary.md) |
| `3.0 s` untriggered service-load hold | `0` retired, `0` detached (`0` broken), max roof drop `0.0522 in.`, max energy err `0.000 %` | `0` retired, `0` detached, drop `< 0.50 in.`, err `< 1.0 %` | **PASS** | [model_summary.md](model_summary.md) |
| Floor 8 total gravity load | `174,294.7 kip` (`+0.09 %` vs. `174,136 kip` target; LS-DYNA `172,897`, ANSYS `176,500`) | Target `174,136 kip` | **PASS** | [model_summary.md](model_summary.md) |
| Floor 8 east/core columns | Col 79 `7,654.2 kip` (`+1.7 %` vs `7,525`), Col 80 `6,188.4` (`+13.0 %`), Col 81 `4,923.2` (`-0.4 %`), Col 76 `5,867.1` (`+0.2 %`), Col 77 `3,282.2` (`-1.9 %`), Col 78 `3,454.2` (`+1.3 %`), Col 44 `2,797.5` (`-5.6 %`) | `NCSTAR 1-9 Fig. 11-21` | **PASS** | [model_summary.md](model_summary.md) |
| Pre-collapse periods | `T_v1 = 0.6684 s` (locks `t_r = 0.06684 s`); bare frame sway E-W `5.56 s`, N-S `6.64 s` | `t_r = 0.1 * T_v1` (`§5.3`) | — | [model_summary.md](model_summary.md) |
| Energy conservation (`50/50` runs) | `0.04 % – 0.32 %` (`0.324 %` max in `RC_T2_conn125`) | `< 5.0 %` | **PASS (50/50)** | [matrix_summary.md](matrix_summary.md) |
| Repeatability (`D0_repeat` vs `D0`) | Identical `TOTAL`, `G1..G5` (`1.37, 2.43, 2.39, 9.93, 4.02 s`) | Outcome unchanged | **PASS** | [matrix_summary.md](matrix_summary.md) |
| Removal duration (`RC_tr_half/double`) | Both `TOTAL` (`G1=0.03/0.13, G2=2.45/1.99, G3=2.00/2.02 (76), G4=6.10/6.53, G5=3.65/3.56 s`) | Outcome unchanged | **PASS** | [matrix_summary.md](matrix_summary.md) |
| Mesh refinement (`D0_mesh4` vs `D0`) | `TOTAL`, col `76`, `G1/G2/G3/G5` within `0.02–0.26 s`; **`G4 = 10.98` vs `9.93 s` (`+1.06 s`, `+10.63 %`)** | Outcomes match & `G1..G5` within `max(0.5 s, 10 %)` | **FAIL (63 ms)** | [matrix_summary.md](matrix_summary.md) |
| Mesh refinement (`RC_mesh4` vs `RC`) | `TOTAL`, col `76`, `G1/G3/G4/G5` pass (`G4 = 7.96` vs `8.62 s`); **`G2 = 1.99` vs `2.60 s` (`-0.60 s`)** | Outcomes match & `G1..G5` within `max(0.5 s, 10 %)` | **FAIL (101 ms)** | [matrix_summary.md](matrix_summary.md) |

### Cause and Magnitude of the §8 Mesh-Timing Misses

Two real discretization effects were identified and fixed before executing the final 50-run matrix (`phase3/building_model.py` & `phase3/run_matrix.py`): (1) `dt_min = 1.0e-4 s` on `mesh4` eliminates artificial east-zone mass scaling (`0.517 %` down to `0.0005 %`), (2) exact trapezoidal slab-load weights `[0.5, 1, ..., 1, 0.5] / (len - 1)` keep `M_mid = WL/8` invariant across 2- vs 4-element east girders, and (3) `alpha` scaling keeps `storey_impact` contact stiffness invariant across `dt`. With those numerical bugs fixed, `D0_mesh4` and `RC_mesh4` preserve the exact `TOTAL` outcome, the exact `Column 76` first-neighbour progression, and `8/10` `G`-event timings. Note that merely doubling `t_r` by `+67 ms` on the **identical** baseline mesh (`RC_tr_double`) shifts `RC`'s `G2` from `2.60 s` to `1.99 s` — matching `RC_mesh4`'s `1.99 s` (`2.60 -> 1.99 s`) — and `G4` from `8.62 s` to `6.53 s` (`2.09 s` spread), demonstrating that `0.60–1.06 s` shifts in `G2` and `G4` reflect discrete fracture-cascade bifurcations rather than lack of collapse convergence.

---

## 2. Headline Benchmarks vs. NIST and UAF

| Run | Trigger Description | Outcome | `G1` (s) | `G2` (s) | `G3` (s, col) | `G4` (s) | `G5` (s) | East Tilt pre-`G5` | Max Energy Err |
|---|---|---|---|---|---|---|---|---|---|
| `D0` | NIST 9-storey unbraced Col 79 (Fl 6–13 floors dropped + `A2001` seats sheared, `L/1000` bow, `20 °C`) | **TOTAL** | `1.37` | `2.43` | `2.39 (76)` | `9.93` | `4.02` | `17.72 in.` | `0.10 %` |
| `RC` | NIST §12.4.7 classic Col 79 Fl 11–13 removal (intact floors, `20 °C`) | **TOTAL** | `0.07` | `2.60` | `2.37 (76)` | `8.62` | `3.97` | `77.88 in.` | `0.09 %` |
| `RU` | UAF Case E1/H1 benchmark: Cols 79, 80, 81 removed Fl 6–13 (intact floors, `20 °C`) | **TOTAL** | `0.07` | `1.42` | `1.51 (76)` | `3.58` | `2.87` | `5.40 in.` | `0.22 %` |
| `RU_debris` | UAF benchmark + `T8` WTC 1 SW debris damage (Cols `14A–20` severed) | **TOTAL** | `0.07` | `1.41` | `1.51 (76)` | `3.72` | `2.80` | `1.14 in.` | `0.10 %` |

- **Comparison with NIST (`D0`, `RC`):** Dynamic buckling of unbraced Column 79 occurs naturally at `G1 = 1.37 s` in `D0` without deleting the column element. In both `D0` and `RC`, failure propagates from Column 79 to Column `76` (`G3 = 2.37–2.39 s`) and Column `80`/`81`/`77` shortly thereafter, dropping the East Penthouse (`G2 = 2.43–2.60 s`), advancing across the north perimeter / core (`G5 = 3.97–4.02 s`), and finishing all 24 interior columns (`G4 = 8.62–9.93 s`). Notice the sequence in our ambient `20 °C` model differs slightly from NIST's Case B heated sequence: here north perimeter descent (`G5` at `4.02 s`) begins *before* the far-west core columns finish dropping (`G4` at `9.93 s`), whereas NIST Table 12-2 placed west core progression (`3.5–6.1 s`) just ahead of exterior descent (`5.5–7.4 s`).
- **Comparison with UAF (`RU`, `RU_debris`):** UAF (2020, pp. 96, 99) analyzed linear-static removal of Columns 79, 80, and 81 over Floors 6–13 and reported ~`10 in.` eastward roof tilt with no penthouse collapse and no neighbour buckling. When the exact same 3-column removal (`RU` and `RU_debris`) is solved dynamically with nonlinear `P-Delta`, shear/seated connection fracture, two-storey splice fracture, and falling-floor impact, Column `76` and the East Penthouse both fail within `1.41–1.51 s`, triggering full global collapse (`TOTAL` in `3.58–3.72 s`), with `1.14–5.40 in.` east roof tilt prior to `G5 = 2.80–2.87 s`.

---

## 3. Column 79 Removal-Length Sweep (`R1`–`R9`)

Every run removes Column 79 over `N` storeys (from Floor `14 - N` to Floor 14) with all floors initially intact at `20 °C` (`t_r = 0.06684 s`):

- **Minimum removal length for `TOTAL`:** **`1` storey (`R1`: Floors 13–14)**.
- Even losing a single storey of axial support transfers ~`6,400–7,650 kip` of gravity load dynamically into surrounding seated/shear connections and transfers impact onto Floor 13/12 framing, overloading the east bay connections (`G2 = 2.58 s`, `G3 = 2.72 s` on Column `76`, `G5 = 3.89 s`, `G4 = 8.03 s`, energy error `0.10 %`).

| Run | Storeys Removed | Outcome | `G1` (s) | `G2` (s) | `G3` (s, col) | `G4` (s) | `G5` (s) | E-tilt (in.) | Energy err |
|---|---|---|---:|---:|---|---:|---:|---:|---:|
| `R1` | 1 (Fl 13–14) | **TOTAL** | `0.07` | `2.58` | `2.72 (76)` | `8.03` | `3.89` | `128.83` | `0.10 %` |
| `R2` | 2 (Fl 12–14) | **TOTAL** | `0.07` | `2.58` | `2.36 (76)` | `6.78` | `3.98` | `68.37` | `0.07 %` |
| `R3` | 3 (Fl 11–14) | **TOTAL** | `0.07` | `2.60` | `2.47 (76)` | `12.29` | `3.98` | `36.18` | `0.04 %` |
| `R4` | 4 (Fl 10–14) | **TOTAL** | `0.07` | `2.49` | `2.07 (76)` | `5.72` | `3.81` | `1.59` | `0.06 %` |
| `R5` | 5 (Fl 9–14) | **TOTAL** | `0.07` | `2.59` | `2.35 (76)` | `6.73` | `3.89` | `185.67` | `0.07 %` |
| `R6` | 6 (Fl 8–14) | **TOTAL** | `0.07` | `2.00` | `2.15 (80)` | `8.84` | `3.38` | `4.29` | `0.13 %` |
| `R7` | 7 (Fl 7–14) | **TOTAL** | `0.07` | `1.95` | `1.97 (76)` | `6.43` | `3.63` | `0.84` | `0.10 %` |
| `R8` | 8 (Fl 6–14) | **TOTAL** | `0.07` | `2.01` | `2.11 (76)` | `7.94` | `3.42` | `1.68` | `0.07 %` |
| `R9` | 9 (Fl 5–14) | **TOTAL** | `0.07` | `1.97` | `1.98 (76)` | `8.13` | `3.46` | `1.14` | `0.04 %` |

---

## 4. Parameter Sweeps (`T1`–`T9`) and Combined Bounding Cases

Across all `30` one-at-a-time sweeps (`16` on `D0`, `14` on `RC`) and both combined `D0` bounds (`D0_comb_arrest`, `D0_comb_collapse`), **no parameter or combination halted global collapse**:

- **Delaying factors in `D0` (all still reached `TOTAL`):**
  1. `D0_T7_bowL2000` (`L/2000` bow): delayed Column 79 buckling from `1.37 s` to **`19.71 s`** (`G4 = 25.15 s`, `G5 = 20.53 s`, err `0.26 %`).
  2. `D0_T3_splice150` (`1.5x` splice strength): delayed `G1` to **`18.25 s`** (`G4 = 26.09 s`, `G5 = 21.37 s`, err `0.25 %`).
  3. `D0_T1_ll0` (`0.0` live load): delayed `G1` to **`10.63 s`** (`G4 = 19.03 s`, `G5 = 13.23 s`, err `0.23 %`).
- **Combined `D0` bounds (`D0_comb_arrest` vs. `D0_comb_collapse`):**
  - `D0_comb_arrest` (`ll_frac=0.0`, `conn_scale=1.0`, `splice_scale=1.5`, `slab_scale=2.0`, `fy_scale=1.0`, `zeta=0.005`, `bow=L/2000`, no debris, `20 °C`): resisted `~15 s` (`G3=15.28 s` first, `G1=15.85 s`, `G2=16.69 s`, `G5=18.74 s`, `G4=22.22 s`, `E-tilt=98.30 in.`, err `0.22 %`) before still progressing to **`TOTAL`** collapse.
  - `D0_comb_collapse` (`ll_frac=0.50`, `conn_scale=1.25`, `splice_scale=1.0`, `slab_scale=0.5`, `fy_scale=0.90`, `zeta=0.02`, `bow=L/500`, `wtc1_debris=True`, `elevated_temps=True`): accelerated to `G1=1.09 s`, `G5=3.48 s`, `G4=4.57 s` (`0.08 %` err) -> **`TOTAL`**.

*(Full 50-run table and per-run event timings are recorded in [matrix_summary.md](matrix_summary.md) and `results/phase3/matrix_summary.json`.)*

---

## 5. Observational Video Comparison (§7, Informational)

| Metric | Video Observation (`NCSTAR 1-9 §12.5.3`) | Baseline `D0` | Across All 50 Runs (`min / median / max`) |
|---|---|---|---|
| East Penthouse precedes North Roofline (`G2 < G5`) | Yes (`G2 = 0.0 s`, North = `6.9 s`) | **Yes** (`2.43 s < 4.02 s`, gap `1.59 s`) | **50 / 50 runs** (`G2 < G5`) |
| `G2` to North `1-in.` onset (`t_north_onset_1in - G2`) | `+6.9 s` | `-0.284 s` (`1 in.` onset at `2.15 s`) | `-1.724 s` to `-0.090 s` |
| Peak `2.25 s` mean north-roofline accel | `~1.0 g` (`1.75–4.0 s` after onset) | **`0.918 g`** | `0.786 g / 0.940 g / 1.025 g` (`n = 50`) |
| North-roofline drop at `onset + 5.4 s` | `242 ft` (`18 storeys`) | `108.8 ft` (`t = 7.55 s`, measured from `1 in.` onset at `2.15 s`) | `91.7 ft / 126.1 ft / 266.4 ft` (`n = 45` reaching `onset + 5.4 s`) |

**Key physical agreement and difference:** In **all 50 runs**, Column 79 loss drives the east penthouse (`G2`) down before full-storey north perimeter descent (`G5`), and north-roofline peak `2.25 s`-averaged downward acceleration (`0.918 g` in `D0`, `0.940 g` median across 50 runs) closely matches the near-free-fall `~1.0 g` video measurement once exterior perimeter columns buckle and drop cleanly past the intact lower facade. However, our `20 °C` model predicts much tighter coupling (`1.59 s` between `G2` and `G5`, with `1 in.` north-roofline onset occurring slightly *before* `G2 = 153 in.`) than the observed `6.9 s` pause between east penthouse initiation and full north-facade descent (and note most runs end `2 s` after `G4`/`G5`, limiting total runtime near `~5.4 s` post-onset unless delayed as in `R3` or `T1/T3/T7`).

---

## 6. Key Files & Reproducibility

- Model & driver: [phase3/building_model.py](../../phase3/building_model.py), [phase3/run_matrix.py](../../phase3/run_matrix.py), [phase3/verify_model.py](../../phase3/verify_model.py), [phase3/verify_benchmark.py](../../phase3/verify_benchmark.py), [phase3/export_viewer.py](../../phase3/export_viewer.py)
- Pre-registration (untouched): [docs/phase3_preregistration.md](../../docs/phase3_preregistration.md)
- Outputs & logs: [matrix_summary.md](matrix_summary.md), [model_summary.md](model_summary.md), [verification.md](verification.md), [docs/compute_log.md](../../docs/compute_log.md)
- Interactive 3D web report: [reports/forensic/index.html](../../reports/forensic/index.html) (`WTC 7 (Ph 3)` tab)
