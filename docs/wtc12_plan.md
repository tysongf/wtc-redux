# WTC 1 & WTC 2 plan: conditional 3D global propagation, "missing jolt", and tilt-vs-crush audit

Finalized 2026-11-29 after architectural alignment. Pre-registered criteria: `docs/wtc12_preregistration.md`.
Primary source fact sheets: `docs/wtc12_sources/nist_facts.md` and `docs/wtc12_sources/literature_notes.md`.

## Scope and relationship to WTC 7

WTC 7 Phase 3 Steps 1–5 are committed (`49ab733`) and Steps 6–8 are paused while WTC 1 and WTC 2 are
designed and built in the same monorepo (`wtc12/`), sharing the `wtc7.xfe` C/OpenMP explicit 3D
solver and unified forensic website (`reports/forensic/index.html`).

NIST (`NCSTAR 1-6`) terminated its finite-element analyses of both WTC 1 and WTC 2 at **collapse
initiation** (onset of upper-block descent at `102 min` in WTC 1 and `56 min` in WTC 2) and never
simulated whether the descending 12-storey (WTC 1) or 29-storey tilted (WTC 2) upper block crushes,
arrests on, or topples off the intact 77-to-92-storey framed tube below. Subsequent literature split
sharply between 1D continuum runaway models (Bažant & Verdure 2007; Bažant et al. 2008; Seffen 2008)
and forensic critiques arguing for arrest, mutual crush-up, a "missing jolt" at the `Floor 110`
roofline (`~0.64 g` smooth acceleration on 30-fps video), or lateral toppling of WTC 2's `20°–25°`
tilted upper block (MacQueen & Szamboti 2009; Chandler 2010; Szuladzinski et al. 2013).

This study models **conditional global propagation** in full 3D across all **283 explicit columns**
(`236` welded `14-in.` perimeter box columns + `47` rectangular core box/WF columns) and **110 storeys**
of both WTC 1 and WTC 2.

## Architecture decisions

1. **Full 283-column, 110-storey 3D resolution (`~115k` elements):**
   - `236` continuous perimeter `14-in.` box columns (`101..459` at `40-in.` spacing, 12 supplied steel
     grades `36–100 ksi`, `52-in.` spandrel belts, staggered 3-column × 3-storey bolted butt-plate
     splices, lobby trident trees `Floors 1–9`) + `47` core box/WF columns (`501..1008`, with WTC 2's
     exact `90°` CCW plan rotation relative to WTC 1), `2` elements/storey, plus the **Floors 107–110
     Outrigger Hat Truss** (`16` box outriggers `A..P` + core trusses) and MERs (`7–8, 41–42, 75–76`).
2. **Thin-walled box local plate crippling (`wtc7.xfe`):**
   - Add `box_beam_section` + AISC E7 effective-width `Q`-factor and Wierzbicki–Abramowicz post-buckling
     thin-walled folding softening to `wtc7/xfe/kernel.c`, verified against `NCSTAR 1-6C Fig. 6-14`
     (`Col 151` 3D ANSYS shell crush curve) and an independent `wtc7.xfe` 3D BLT shell box-column crush
     test, and swept `±25 %` (`P2`) alongside an unsoftened compact-fibre bound.
3. **Composite floor trusses & seats:**
   - Equivalent 3D composite beam per `6'-8"` double-truss line (`~60` lines/floor + core framing)
     with coupled 6-DOF breakable exterior gusset/bolt seats (`4.625 in.` walk-off, `NCSTAR 1-6C
     Tables 5-2 & 5-4`) and core channel seats (`4.0 in.` walk-off, `Tables 5-3 & 5-5`), plus in-plane
     lightweight-concrete slab membrane ties carrying 100 % of slab mass upon detachment.
4. **Multi-storey dynamic impact & natural overboard debris shedding:**
   - Dynamic vertical storey-search 3D `ImpactContact` enforcing exact Newton's-3rd-law simultaneous
     **crush-up vs. crush-down**, where detached facade panels and floor rubble pushed outside the
     `207'-2" × 207'-2"` footprint shed overboard naturally rather than artificially loading lower floors.
5. **Storage & compute:**
   - Primary NIST reports archived and SHA-256-verified in `sources/` (`< 200 MB` added; `< 2 GB` total
     project ceiling on `/dev/sda5`), with compressed `.npz` checkpoints and portable batch scripts
     ready for local or multi-core remote execution.

## Ordered steps

1. **Lock and hash pre-registration** (`docs/wtc12_preregistration.md`, recorded in
   `docs/compute_log.md`) before any WTC 1 or WTC 2 calculation.
2. **Tower structural schedules & provenance** (`wtc12/data.py` -> `data/wtc12/*.json` &
   `docs/wtc12_assumptions.md`, `B1` onward): 110-storey elevations, 283-column coordinates (WTC 1 &
   WTC 2 `90°` core rotation), perimeter & core tier schedules across all 12 steel grades, hat truss
   (`A..P`), truss-seat capacities, and `NCSTAR 1-2B` Case A/B (WTC 1) & Case C/D (WTC 2) damage maps.
3. **Closed-form & 1D hand calculations** (`wtc12/hand_calcs.py` -> `results/wtc12/hand_calcs.md`):
   - Gravity schedules vs. NIST (`Fl 98 = 73,144 kip`, `Fl 91 = 106,450 kip` WTC 1; `Fl 83 = 124,857 kip`,
     `Fl 77 = 180,360 kip` WTC 2; base `53 % / 47 %` core/perimeter split);
   - Wierzbicki–Abramowicz thin-walled box-column folding energy vs. compact squashing energy vs. `1`-to-`4`
     storey upper-block gravitational drop energy (bracketing Bažant 2008 vs. Szuladzinski 2013);
   - Floor-truss seat pancake cascade demand (`4,410 kip/storey` vs. `~60` seat capacities);
   - Elastic wave transit time (`~0.035 s` across 12 storeys) & compliant framed-tube filtering bound on
     `30 fps` `Floor 110` roofline deceleration ("missing jolt" analytical bound);
   - WTC 2 `29`-storey tilted-block overturning moment vs. NW-core restoring / crushing moment.
4. **Solver extensions & verification** (`wtc7/xfe/`, `tests/test_wtc12_xfe.py`,
   `wtc12/verify_box_crush.py` -> `results/wtc12/verification.md`):
   - `box_beam_section` + thin-walled local plate crippling softening verified against a 3D BLT shell
     `Col 151` (`14 × 13.5 × 0.25 in.`) crush model and `NCSTAR 1-6C Fig. 6-14`;
   - Multi-storey dynamic `ImpactContact` with geometric footprint overboard shedding verified for
     exact momentum conservation, 100 % mass accounting (`intact + rubble + shed = M_0`), and two-block
     Newton's-3rd-law crush symmetry.
5. **110-storey WTC 1 & WTC 2 3D assembly & static verification** (`wtc12/tower_model.py`,
   `wtc12/verify_towers.py` -> `results/wtc12/model_summary.md` & `tests/test_wtc12_towers.py`):
   - Static gravity settle (`KE / IE < 1 %`, roof `|v_z| < 0.1 in./s`), column gravity shares vs.
     NIST (`Fl 98`, `Fl 91`, `Fl 83`, `Fl 77`, base), and elastic sway periods $T_1, T_2$ vs. `11.4 s` / `10.7 s`.
6. **Pilot & verification checks** on `W1_nist` and `W2_nist` (energy balance, crush-zone mesh
   refinement, repeatability).
7. **Full run matrix**: `W1_nist` (`Case B`), `W1_caseA`, `W2_nist` (`Case D`), `W2_caseC`, ambient
   `20 °C` gap & partial-loss sweeps (`G1`–`G4`), and parameter sweeps (`P1`–`P8`) + combined bounds.
8. **Unified website integration**: add `WTC 1` and `WTC 2` Plain-English Audit tabs, "Missing Jolt"
   `30 fps` vs. `1,000 Hz` kinematic charts, Crush-Up/Crush-Down diagrams, and interactive 3D collapse
   & tilt viewer to `reports/forensic/index.html`.

