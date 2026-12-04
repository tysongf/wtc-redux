# Pre-Registration: WTC 1 & WTC 2 Aircraft Impact Damage (`Part A`) and Post-Impact Fire Collapse Initiation (`Part B`)

Finalized and SHA-256-locked 2026-12-03 before any impact-penetration or fire-initiation calculation. Its SHA-256 hash is recorded verbatim in `docs/compute_log.md`. Governance follows `docs/wtc12_preregistration.md` and `docs/phase3_preregistration.md`: once hashed, no criterion, outcome definition, or sweep range is modified after results exist; any later addendum is logged with its reason in a dated Change Log at the bottom.

Primary facts and parameter citations are archived in:
- `docs/impact_init_sources/aircraft_impact_facts.md` (`NCSTAR 1`, `1-2B`)
- `docs/impact_init_sources/fire_thermal_facts.md` (`NCSTAR 1-3D`, `1-6v1`, `1-6v2`, `1-6C`)
- `docs/wtc12_sources/nist_facts.md` (tower geometry, 283-column schedules, steel grades, truss seats, splices).

---

## 1. Research Questions & Zero-Circularity Rules

1. **Q1 — Aircraft Impact Damage (`Part A`):** From Boeing 767-200ER structural mass, integral fuel tank distribution, engine/landing-gear inertias, 3D trajectory (`NCSTAR 1-2B` Table 9-2 & uncertainty brackets Tables 9-7 / 9-10), and tower steel/concrete mechanics (`14-in.` box columns, `52-in.` spandrels, `4-in.` slabs + `29-in.` trusses, 47 `W14`/box core columns), what floor-by-floor **exterior column cuts**, **destroyed floor bays**, **core column damage**, **far-wall exits**, and **SFRM insulation dislodgement** result in **WTC 1** and **WTC 2**?
2. **Q2 — Post-Impact Ambient (`20 °C`) Survival Gate (`Part B Gate 1`):** When our Part A floor-by-floor **diagonal** impact damage map is applied over a physical **`0.6–0.7 s`** aircraft transit duration to our settled 110-storey, 283-column 3D models (`wtc12`), do both **WTC 1** and **WTC 2** **STAND STABLY at `20 °C`** (matching reality and verifying whether the earlier `W1_P6_T20C` / `W2_P6_T20C` collapses were caused by flat rectangular damage cutting + `0.05 s` shock)?
3. **Q3 — Fire-Driven Collapse Initiation (`Part B Gate 2`):** Starting from the stably standing `20 °C` post-impact equilibria, can physically modeled transient heat transfer (through intact vs. debris-stripped SFRM), thermal expansion, high-temperature steel degradation (`E(T)`, `Fy(T)`), Norton–Fields thermal creep, and **emergent** composite-floor sagging / seat walk-off initiate sustained global collapse within observed timelines (`<= 102 min` WTC 1, `<= 56 min` WTC 2)?

**Zero-Circularity Rules:**
- **Part A** MUST NOT read or fit to `NCSTAR 1-2B / 1-6` Case A/B/C/D core column damage lists. Photographic exterior entry holes (`WTC 1 North`, `WTC 2 South`) and far-wall exit observables are reserved strictly for post-hoc validation comparisons.
- **Part B** MUST NOT impose NIST's trial-and-error wall pull-in forces (`_configure_fire_and_pullin` `18 kip` pull-in), NIST's artificial WTC 1 Hat Truss strengthening, or an elastic WTC 2 super-element above Floor 86. Any inward wall pull-in or Hat Truss redistribution MUST emerge from modeled floor/truss thermal expansion, sagging, seat forces, and 110-storey 3D equilibrium.

---

## 2. Pre-Registered Outcome Classes

Applied identically to every Part B full-tower simulation (evaluated at the `Floor 110` perimeter roofline `z_110(t)` relative to pre-impact settled equilibrium):

| Outcome Class | Definition |
|---|---|
| `STANDS` | Survives impact and/or fire exposure to `t_end` with mean `Floor 110` downward drop `< 10 ft`, `KE / IE < 2 %`, and final roofline velocity `|v_z,110| < 6.0 in./s` (bounded elastic/plastic sag, no global collapse initiation). |
| `LOCAL_FAILURE_ARREST` | One or more local floor bays, truss seats, or single column groups fail (`> 10 %` plastic strain or seat loss), but the surrounding framed tube & Hat Truss redistribute loads and arrest global descent (`drop < 12 ft`, `|v_z,110| < 6.0 in./s`, `KE / IE < 2 %`). |
| `INITIATED_COLLAPSE` | Sustained global downward and/or tilting instability: mean `Floor 110` drop exceeds `12.0 ft` (`1` full storey) with monotonically growing downward velocity (`v_z < -24 in./s` downward) or tilt exceeding `8°` with falling upper block. |
| `IMMEDIATE_IMPACT_COLLAPSE` | Fails `Part B Gate 1` (`20 °C` diagonal-gash survival): enters sustained runaway (`drop >= 12 ft` or growing `|v_z|`) at ambient `20 °C` without fire — falsifying either the Part A damage severity or the static/post-impact structural stiffness model. |

---

## 3. Pre-Registered Verification Gates

1. **Component Ballistic Verification (`wtc_impact/verify_impact_components.py`):**
   - Analytical rigid-plastic shear/tearing + hydrodynamic fuel-slug penetration equations (`penetration_physics.py`) cross-checked against high-resolution 3D `wtc7.xfe` explicit dynamic simulations of:
     - (a) Wing-box + fuel slug impacting a 3-column × 3-storey `14-in.` perimeter panel (`Col 131`, `0.25–0.3125 in.` plates) at `443 mph` and `546 mph`;
     - (b) `9,400–10,050 lb` `PW4000/JT9D` engine core impacting a WTC 1 rolled `W14` core column vs. a WTC 2 heavy 4-plate welded box core column at post-facade residual velocity.
2. **Entry-Hole Blind Validation (`Part A`):**
   - Derived baseline exterior wall cut width/column count must match photographic entry holes (`35–37` WTC 1 North; `33–34` WTC 2 South) within **`±15 %`** without tuning to core damage.
3. **Heat-Transfer Analytical Benchmark (`Part B Gate 2`):**
   - 1D/lumped-capacitance steel+SFRM heating solver must match closed-form insulated and bare radiation+convection heating curves within `< 1 %` RMS temperature error.
4. **`20 °C` Diagonal-Gash Survival Gate (`Part B Gate 1`):**
   - Baseline `W1_diag_20C` and `W2_diag_20C` runs MUST achieve outcome `STANDS` (`drop < 2 ft`, `|v_roof| -> 0`, `KE/IE < 1 %`, energy error `< 2 %`) before scoring fire-initiation runs. If either collapses at `20 °C`, re-plan immediately with full first-failure trace.
5. **Solver Integrity & Conservation:**
   - All dynamic simulations must maintain global energy balance error `< 5.0 %`, exact deterministic repeatability on repeated seeds, and zero unphysical model overrides.

---

## 4. Pre-Registered Run Matrix

### Part A — Aircraft Impact Penetration Bracket (`6` Global Maps + `4` Component Tests)
- `Low`, `Baseline`, `High` brackets per `NCSTAR 1-2B` Tables 9-2, 9-7, 9-10 for both **WTC 1 (`AA 11`)** and **WTC 2 (`UAL 175`)**:
  - **Low:** minimum velocity (`414` / `521 mph`), steeper downward angle (`13.6°` / `8.0°`), `95 %` aircraft weight, `75 %` aircraft failure strain (breaks earlier), stiffer/tougher tower steel (`120 %` WTC 2 tower failure strain / `100 %` contents).
  - **Baseline:** NIST Table 9-2 nominal (`443` / `546 mph`, `10.6°` / `6.0°`, `25°` / `38°` roll, `100 %` weights & strains).
  - **High:** maximum velocity (`472` / `570 mph`), shallower angle (`7.6°` / `5.0°`), `105 %` aircraft weight, `125 %` (`115 %` WTC 2) aircraft failure strain (cuts deeper), `90 %` tower failure strain / `80 %` contents strength (WTC 2).

### Part B Gate 1 — Post-Impact `20 °C` Survival Matrix (`6` 110-Storey 3D Runs)
- `W1_diag_20C_Low`, `W1_diag_20C_Base`, `W1_diag_20C_High` (`0.65 s` impact ramp)
- `W2_diag_20C_Low`, `W2_diag_20C_Base`, `W2_diag_20C_High` (`0.60 s` impact ramp)

### Part B Gate 2 — Fire & Thermal-Creep Collapse Initiation Matrix (WTC 1 & WTC 2)
Core scenarios for each tower (`t_end = 105 min` WTC 1; `t_end = 60 min` WTC 2 thermal-mechanical horizon):
1. `FireOnly_IntactSFRM` — Undamaged tower (`0` columns/SFRM removed), full `1,000 °C` travelling fire across 5–6 floors.
2. `FireOnly_Bare` — Undamaged tower with SFRM stripped in fire zone (isolates impact damage vs. fireproofing loss).
3. `ImpactBase_IntactSFRM` — Part A Baseline structural damage, intact SFRM (`Blaze-Shield DC/F` & upgraded truss `Blaze-Shield II` where applicable).
4. `ImpactBase_StrippedSFRM` — Part A Baseline structural + SFRM dislodgement damage, `900–1,000 °C` travelling gas, thermal expansion + `E(T)/Fy(T)` + creep ON.
5. `ImpactLow_StrippedSFRM` & `ImpactHigh_StrippedSFRM` — Part A Low/High structural + SFRM brackets.
6. **Mechanistic Sensitivity Matrix** (on `ImpactBase_StrippedSFRM` to bracket collapse thresholds):
   - Peak gas temperature: `600 °C`, `800 °C`, `1,000 °C`;
   - Thermal creep: `OFF` vs. `ON` (`NCSTAR 1-6C Eqs. 7–9`);
   - Room-temperature steel strength: `Nominal` vs. `Measured NCSTAR 1-3D` (`Table 6-9`);
   - `CoreIntact` (exterior + floor + SFRM damage applied, all 47 core columns retained at `100 %` pre-fire section).

---

## 5. Change Log
- *(None yet — locked prior to first Part A calculation.)*
