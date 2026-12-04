# Project Plan: WTC 1 & WTC 2 Aircraft Impact Damage (`Part A`) and Fire Collapse Initiation (`Part B`)

Created 2026-12-03 alongside `docs/impact_init_preregistration.md`. Lives in dedicated package `wtc_impact/` so existing Milestone 1 WTC 1/2 propagation code (`wtc12/`) and WTC 7 phases (`phase1/`, `phase3/`, `wtc7/`) remain untouched (only importing read-only geometry/checkpoint helpers from `wtc12/`).

---

## Architecture

1. **`wtc_impact/aircraft_data.py`**:
   - Parameterized 3D Boeing 767-200ER structural & mass distribution (`AA 11 = 283,600 lb`, `UAL 175 = 277,600 lb` per `NCSTAR 1-2B` Table 4-4): wing spanwise ribs 1–35 (`37,000 lb` + integral main fuel tanks Rib 3–31 holding `66,100` / `62,000 lb` pooled inboard of Rib 18), fuselage + ULDs + seats (`103,050 + 12,400/21,650 + 28,200/17,050 lb`), `2×` PW4000/JT9D engines (`20,100 lb` incl. cowlings), landing gear (`8,400 lb`), empennage (`8,350 lb`), plus exact `Low / Baseline / High` trajectory & constitutive uncertainty brackets (`NCSTAR 1-2B` Tables 9-2, 9-7, 9-10).
   - Generates `docs/impact_init_assumptions.md` (`C1`–`C12`).
2. **`wtc_impact/penetration_physics.py`**:
   - First-principles 3D rigid-plastic + hydrodynamic-ram penetration engine (`2024-T3` / `7075-T6` aluminum vs. Cowper–Symonds strain-rate strengthened `14-in.` box columns, `52-in.` spandrels, `4-in.` slabs + `29-in.` trusses, office contents drag, and exact `W14` vs. 4-plate welded box core columns from `wtc12.data`).
   - Outputs floor-by-floor severed/heavy/moderate/intact exterior & core column lists, destroyed floor polygons, far-wall exits, and SFRM dislodgement zones without consulting NIST Case A/B/C/D.
3. **`wtc_impact/verify_impact_components.py`**:
   - High-resolution explicit 3D `wtc7.xfe` benchmark tests: (a) wing-box + fuel slug striking a 3-column × 3-storey `14-in.` exterior panel (`443` / `546 mph`), (b) `9,400–10,050 lb` engine core striking a WTC 1 `W14` vs. WTC 2 welded-box core column — calibrating/verifying analytical cutting threshold & residual velocities.
4. **`wtc_impact/run_impact.py`**:
   - Generates `results/impact_init/impact_maps.json` and `impact_report.md` (`Low / Baseline / High` for WTC 1 & WTC 2) and benchmarks against photographic entry holes & far-wall exits.
5. **`wtc_impact/initiation_model.py` & `wtc_impact/verify_post_impact_20c.py`** (`Part B Gate 1`):
   - Applies exact floor-by-floor diagonal impact gash over `0.65 s` (WTC 1) / `0.60 s` (WTC 2) on settled 110-storey `wtc12` models; verifies `STANDS` stably at `20 °C`, checks deflection/DCRs vs. observations, and saves post-impact equilibria (`results/impact_init/wtc{1,2}_post_impact.npz`, gitignored).
6. **`[Plan Review Gate -> Part B Gate 2]`**:
   - After committing and pushing Steps 1–5, pause for plan review before building/running `wtc_impact/thermal_creep.py` + `wtc_impact/run_initiation_matrix.py` (coupled SFRM/bare heat transfer, staggered travelling fire curves, emergent thermal expansion/creep/floor sagging, and full sensitivity matrix).

---

## Ordered Steps

1. Extract & verify primary Boeing 767 & thermal/SFRM/creep specs into `docs/impact_init_sources/`.
2. Lock & hash `docs/impact_init_preregistration.md` + `docs/impact_init_plan.md`.
3. Build `wtc_impact/aircraft_data.py`, `penetration_physics.py`, `verify_impact_components.py`, and `run_impact.py`; verify component FEM vs. analytical physics and blind entry-hole match.
4. Build `wtc_impact/initiation_model.py` and `verify_post_impact_20c.py`; verify `W1_diag_20C` & `W2_diag_20C` pass the `20 °C` survival gate cleanly.
5. Write `tests/test_wtc_impact.py`, run full `pytest`, commit and push Steps 1–5, and hand back for plan review prior to Part B Gate 2.

