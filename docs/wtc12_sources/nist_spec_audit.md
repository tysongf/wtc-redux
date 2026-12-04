# Audit of NIST Published Structural Specifications & `20 °C` Post-Impact Collapse Diagnosis

Compiled 2026-12-03 from the SHA-256-verified primary NIST NCSTAR texts (`sources/text/*.txt`) and Milestone 1 110-storey WTC 1 & WTC 2 diagnostic replays (`results/wtc12/`).

---

## 1. Root Cause of Unexpected `20 °C` Collapses (`W1_P6_T20C`, `W2_P6_T20C`, `W2_combined_arrest`)

Direct millisecond-by-millisecond replay of the first `0.50 s` of `W1_P6_T20C` and `W2_P6_T20C` from our settled pre-impact state confirms the `20 °C` collapses were **not** caused by under-designed steel columns or excess building gravity loads:

- **Pre-impact Demand-to-Capacity Ratios (DCRs):**
  - **WTC 1 Floor 95 (settled):** Perimeter total axial `P = 49,292 kip` vs. `Q·Py = 215,724 kip` (**avg DCR = `0.228`**, max `0.288` at `Col 237`); Core `P = 36,620 kip` vs. `141,704 kip` (**avg DCR = `0.258`**, max `0.409` at `Col 703`).
  - **WTC 2 Floor 80 (settled):** Perimeter `P = 77,275 kip` vs. `297,811 kip` (**avg DCR = `0.259`**, max `0.306` at `Col 328`); Core `P = 65,842 kip` vs. `225,390 kip` (**avg DCR = `0.292`**, max `0.415` at `Col 906`).
- **Observed first failure sequence at `20 °C`:**
  - **WTC 1 (`W1_P6_T20C`):** At `t = 0.15 s` (`drop = 0.29 in.`, **`0` splice failures, `0` seat failures, `0` core plastic elements**), the two intact perimeter columns bounding the North opening (`Col 110` and `Col 152` at Floor 97) hit `2.1 %` plastic strain, reaching `12.2%–13.6%` at `t = 0.30 s` and unzipping outward (`109, 153, 154, 155` → `507` perimeter elements yielded by `t = 0.50 s`).
  - **WTC 2 (`W2_P6_T20C`):** At `t = 0.15 s` (`drop = 0.33 in.`, **`0` splice failures, `0` seat failures**), the two intact perimeter columns bounding the South opening (`Col 441` and `Col 406` at Floor 83) hit `1.9%–2.4%` strain, reaching `12.4%–13.0%` at `t = 0.30 s` and unzipping outward (`405, 442, 404`).

Three modeling/specification factors combined to drive that `20 °C` zipper:

1. **Flat rectangular 4–6 storey cut instead of the banked diagonal wing slit:** NIST summarized WTC 1 Case B as *"41 north exterior columns (Columns 112 to 151) ... between Floors 93 and 98"* (`ncstar1-6v2.txt#L2297-L2300`) and WTC 2 Case D as *"34 severed columns on the south wall (Columns 407 to 440) ... between Floors 78 to 84"* (`ncstar1-6v2.txt#L3104-L3107`) without releasing a machine-readable floor-by-floor damage matrix. In `wtc12/data.py#L392-L433`, applying those summary lists as a flat rectangle removed all `41` WTC 1 columns across all `4` storeys (`Fl 94–97`) and all `34` WTC 2 columns across all `6` storeys (`Fl 78–83`) simultaneously, whereas in reality the banked wings severed only `~12–18` perimeter columns per individual storey (`ncstar1.txt#L3695-L3735`, `#L4710-L4762`).
2. **`0.05 s` shock removal (`~2×` dynamic load factor):** `wtc12/run_matrix.py#L222` deleted the damaged zone over `0.05 s` (1/12th of the `0.6–0.7 s` actual impact duration, `ncstar1.txt#L3730`, `#L4757`), whereas NIST `NCSTAR 1-6` ran a purely static post-impact gravity step (`ncstar1-6v2.txt#L2202-L2207`).
3. **Thin-walled box post-buckling plate folding:** Once `Col 110/152` or `Col 406/441` yielded under the `2×` shock, `wtc7.xfe`'s Wierzbicki–Abramowicz box-folding softening dropped their capacity toward `~0.20 Py`, propagating a horizontal buckle wave. NIST's exterior wall and global models explicitly omitted local plate buckling and kinking (`ncstar1-6c.txt#L11435-L11437`, `#L2661`).

---

## 2. Verified Published Mistakes, Contradictions & Hidden Overrides in NIST NCSTAR Reports

### A. WTC 1 & WTC 2 (`NCSTAR 1`, `1-1`, `1-2A`, `1-3A`, `1-3D`, `1-6v1`, `1-6v2`, `1-6C`)

1. **Contradictory & miscounted WTC 1 severed exterior column totals:**
   - `NCSTAR 1` Ch. 2 p. 22 reports **`35` exterior columns severed, `2` heavily damaged** (`= 37` total, `ncstar1.txt#L3733`).
   - `NCSTAR 1-6` Vol. 2 §8.4.1 p. 237 states **`41` north exterior columns (`Columns 112 to 151`)** (`ncstar1-6v2.txt#L2297`) — contradicting `NCSTAR 1` and containing an arithmetic error (`112..151` inclusive is `40`, not `41`).
2. **Wrong building named in `NCSTAR 1-6v1` Finding 29:**
   - `Finding 29` (p. 113) attributes the `20 in. ± 1 in.` inward bowing at Floor 80 on the east face to **"WTC 1"** (`ncstar1-6v1.txt#L4646-L4649`); this observation occurred on **WTC 2** (WTC 1 bowed `55 ± 6 in.` on the south face at Floor 97).
3. **Six errors in original Port Authority drawing books (`NCSTAR 1-2A §2.5.5`, pp. 18–20):**
   - Documented in `ncstar1-2a.txt#L2807-L2870`: core column `1008B` (Fl 63–66) listed **`Fy = 6 ksi`** (corrected to `36 ksi`) with splice `"01G"` (corrected to `"301G"`); core columns `601A/B` (Fl 86–92) listed as reinforced Type 213 with missing plate data (reclassified to Type 111); core column `508B` (Fl 21–24) listed `W1 = 11.25 in.` while `B - 2*t2 = 22 - 2*(5.5) = 11.0 in.` (corrected to `11 in.`); brace `G311A` printed as `3-1/18 in.` (`3-1/8 in.`); and column types `1024, 1025, 5024, 6025` lacked explicit detail drawings and had to be assumed.
4. **Specified vs. supplied grades and measured yield variability (`NCSTAR 1-3A`, `1-3D`):**
   - `14` perimeter steel grades (`36–100 ksi`) were specified on drawings, but only `12` were supplied (`ncstar1-3a.txt#L1153-L1160`).
   - **`2 of 24`** tested perimeter column samples measured **below** specified minimum yield, whereas other samples tested **`10%–35%` above nominal** (e.g., `50 ksi` steel at `61.7 ksi`, `70 ksi` steel at `95.7 ksi`; micro-alloyed `A36` floor trusses significantly stronger than `36 ksi`) (`ncstar1-3d.txt#L1880-L1885`, `#L4278-L4426`).
5. **Hidden overrides & disabled physics inside `NCSTAR 1-6` global models:**
   - **Artificially strengthened WTC 1 Hat Truss outriggers:** Omitting construction sequence shifted **`+7% to +15%`** extra load onto the exterior walls and **`-10%`** off the core; to compensate, NIST **artificially increased WTC 1 outrigger yield strengths** (`ncstar1-6v2.txt#L2133-L2145`, `#L2176-L2189`).
   - **WTC 2 elastic "super-element" above Floor 86:** Condensed everything above Floor 86 into a purely linear elastic block that could not model splice breaks or outrigger buckling (`ncstar1-6v2.txt#L2148-L2173`), even though NIST's iterative post-check (`Fig. 8-57`, `Table 8-9`) showed **`2` core splices failed right after impact (`7` with fire)** and **Outrigger L exceeded buckling (`DCR = 1.12–1.30`)** (`ncstar1-6v2.txt#L4006-L4141`).
   - **Disabled spandrel/floor thermal expansion & creep workarounds:** NIST set spandrel and office-floor CTE to zero, released spandrel axial DOF (`ncstar1-6v2.txt#L2105-L2130`), omitted creep from full-floor models due to ANSYS 8.0 crashes (`ncstar1-6c.txt#L2317-L2408`), and applied **trial-and-error** inward pull-in forces (`ncstar1-6v2.txt#L1091`, `#L2458-L2465`).

### B. WTC 7 (`NCSTAR 1-9`, verified in earlier project phases)
- `Table E-4` duplicates `Table E-3` (`docs/assumptions.md#L42`).
- June 2012 errata corrected Column 79 seat bearing width from `11 in.` to `12 in.` and swapped axial vs. lateral walk-off distances (`5.5 in.` vs. `6.25 in.`) (`sources/text/ncstar1-9_errata.txt#L82-L112`; `docs/assumptions.md#L23-L25`).
- April 2012 errata corrected `Fig. 8-16` drawing source; `Fig. 8-22` mislabeled the northernmost `W21x44` floor beam as `W24x55` (`sources/text/ncstar1-9_errata.txt#L60-L78`; `docs/assumptions.md#L8`).
- Omitted `26×2 in.` Column 79 side cover plates / web stiffeners (`docs/assumptions.md#L75`) and modeled a `14.6°` girder skew vs. `4.17°` Column 79 face-to-girder angle from Frankel erection drawings (`docs/assumptions.md#L78-L81`).
