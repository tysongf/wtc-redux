# Pre-registration: WTC 1 & WTC 2 (conditional), upper-block release, global propagation, "missing jolt", and tilt-vs-crush

Finalized and hashed 2026-11-29 before any WTC 1 or WTC 2 calculation, hand or finite-element. Its
SHA-256 is recorded in `docs/compute_log.md` prior to the first WTC 1/2 calculation; later edits
follow the same governance rule as `docs/preregistration.md` and `docs/phase3_preregistration.md`:
every edit is recorded in the change log at the bottom with its reason, and no criterion, outcome
definition, or sweep range changes after results for it exist.

Primary structural and impact inputs carry exact citations in `docs/wtc12_sources/nist_facts.md`;
competing peer-reviewed and forensic-critique claims are documented in
`docs/wtc12_sources/literature_notes.md` (used only to define head-to-head benchmarks and parameter
ranges, never as unverified structural inputs).

---

## 1. Question and conditional status

**Question.** Given aircraft-impact structural damage and fire-zone pre-collapse loss across the
impacted storeys (or a stated `N`-storey / partial-section column removal at `20 °C`), does the intact
lower 283-column framed-tube structure of **WTC 1** (below Floor 93) and **WTC 2** (below Floor 77,
including asymmetric `~8°–25°` southeast tilt) arrest the descending upper block, shed it laterally by
toppling, or undergo total progressive collapse to the ground?

**Why conditional (starting where NIST stopped).** NIST (`NCSTAR 1-6`) terminated its finite-element
analyses of both towers at the onset of upper-block descent (`102 min` in WTC 1; `56 min` in WTC 2) and
ran no structural calculation of global propagation below the impact zones. Separating post-initiation
global propagation from multi-hour fire/initiation modelling directly tests the open mechanical
questions debated after `NCSTAR 1-6`:
1. Whether intact lower box and wide-flange columns arrest the upper block once thin-walled local plate
   crippling (`b/t`), 3-storey splice fracture, floor-seat stripping, and overboard debris shedding are
   resolved in 3D;
2. Whether a deformable 12-storey or 29-storey upper framed tube exhibits mutual **crush-up** or
   stalls crush-up in favour of **crush-down** under exact Newton's-3rd-law contact;
3. Whether `30 fps` video tracking of the `Floor 110` roofline (`a ≈ 0.64 g` on WTC 1) requires a
   macroscopic upward velocity-reversal "jolt" ($a < 0$) upon lower-tower impact, or whether sequential
   column buckling and elastic/plastic wave transit across the upper block filter high-frequency impact
   spikes before they reach `Floor 110`;
4. Whether WTC 2's eccentric southeast damage and `20°–25°` eastward tilt cause the 29-storey upper
   block to topple laterally off the intact northwest core (`TOPPLE_SHED`) or crush vertically down the
   tower (`TOTAL`).

**What this study can and cannot show.**
- It can show whether post-initiation gravitational energy release is mechanically sufficient in a
  nonlinear 3D explicit model of all 283 columns and 110 storeys for total collapse of WTC 1 and WTC 2,
  what minimum storey gap / column-loss fraction is required at `20 °C`, and how the computed `Floor 110`
  kinematics, crush-up/crush-down ratio, shed mass, and WTC 2 tilt compare with video observations.
- It cannot establish how the pre-collapse fire temperatures evolved prior to initiation (which belongs
  to a separate fire-structure initiation study). No non-gravitational energy source is modelled; an
  arrest or topple result under NIST's pre-collapse state would refute post-initiation gravity-alone
  propagation from that state without establishing an alternative cause.

---

## 2. Events

All vertical positions $z$ are measured relative to Concourse Floor 1 (`EL. 310 ft`, $z = 0$);
typical tenant storey height is $h = 144\text{ in.}$ (`12 ft 0 in.`). The "upper-block roofline" means
the intact perimeter column nodes at `Floor 110` (`z ≈ 16,164 in.` WTC 1; `16,092 in.` WTC 2). The
base of the initial damage band is $F_{\text{base}} = 93$ for WTC 1 (`z = 11,424 in.`) and
$F_{\text{base}} = 77$ for WTC 2 (`z = 9,504 in.`).

| ID | Event | Definition |
|---|---|---|
| E1 | Upper-block descent onset | Mean downward displacement of `Floor 110` roofline nodes from settled static equilibrium exceeds `0.5 h` (`72 in.`) |
| E2 | Lower-tower impact | Peak dynamic compressive force across columns immediately below $F_{\text{base}}$ exceeds `1.25 ×` pre-trigger static gravity OR upper-zone falling floor/column nodes make contact at or below $F_{\text{base}}$ |
| E3 | Multi-storey lower crush | At least `3` intact storeys below $F_{\text{base}}$ (`Floors 90–92` in WTC 1; `Floors 74–76` in WTC 2) have lost `> 50 %` of their storey height or detached `> 50 %` of their floor seats |
| E4 | Significant crush-up | At least `2` storeys inside the descending upper block (above `Floor 98` in WTC 1; above `Floor 83` in WTC 2) shorten vertically by `> 0.5 h` (`72 in.`) |
| E5 | Lateral topple / shed | Upper-block rigid-body inclination $\theta_{\text{tilt}}$ exceeds `35°` from vertical OR horizontal center of mass of the upper block (`Floors > F_piv`) exits `50 %` of the tower plan width (`> 1,243 in.` from tower center) while > 50 % of columns below `Floor 50` remain standing |
| E6 | Total progressive collapse | Crush front passes `Floor 15` (`> 80 %` of columns at `Floor 15` buckled/shortened by `> 0.5 h` or detached) AND mean `Floor 110` roofline elevation drops below `Floor 20` (`z < 2,664 in.`) |

---

## 3. Outcome classes and primary verdicts

Each run is classified at its termination time (Section 6):
- **`TOTAL`** if `E6` occurs.
- **`TOPPLE_SHED`** if `E5` occurs without `E6`, and the remaining standing lower tower below `Floor 50`
  retains `>= 50 %` of its height with settling kinetic energy.
- **`ARRESTED_CRUSH`** if neither `E6` nor `E5` occurs, and the upper block comes to rest on the lower
  tower (`mean downward speed of Floor 110 < 2.0 in./s` over a continuous `0.5 s` window and
  `KE < 1 %` of cumulative internal + dissipated energy).
- **`INCOMPLETE`** if the simulation stops for numerical reasons or reaches the `25 s` run-time cap
  before satisfying `TOTAL`, `TOPPLE_SHED`, or `ARRESTED_CRUSH`. An `INCOMPLETE` run is never reported
  as arrest or collapse.

Primary verdicts (reported separately for **WTC 1** and **WTC 2**):
- **`PROPAGATION SUFFICIENT`** if the baseline NIST pre-collapse run (`W1_nist` or `W2_nist`) is `TOTAL`.
- **`PROPAGATION NOT SUFFICIENT`** if neither the baseline run, the ambient `1`–`4` storey gap runs,
  nor any single-parameter sweep within Section 5.4 is `TOTAL`.
- **`CONDITIONAL`** in every other case, listing each trigger and parameter threshold at which the
  outcome transitions between `ARRESTED_CRUSH` / `TOPPLE_SHED` and `TOTAL`.

---

## 4. Reference values and forensic audits (compared with, never tuned to)

| Quantity | Published / observed value | Source |
|---|---|---|
| WTC 1 gravity load at Fl 98 / Fl 91 | `73,144 kip` (`53.5 %` perim) / `106,450 kip` (SAP2000) | NCSTAR 1-6v2 Table 8-2; 1-6C Table 4-4 |
| WTC 2 gravity load at Fl 83 / Fl 77 | `124,857 kip` (`50.5 %` perim) / `180,360 kip` (SAP2000) | NCSTAR 1-6v2 Table 8-5; 1-6C Table 4-5 |
| Base core / perimeter gravity share | `53 %` core / `47 %` perimeter (`> 500,000 kip` total) | NCSTAR 1-2A §5.3.1; NCSTAR 1 §2.8 |
| Natural periods $T_1, T_2, T_3$ (no $P$-$\Delta$ / with $P$-$\Delta$ / WTC 1 wind) | `11.4 / 12.1 / 11.4 s`; `10.7 / 11.3 / 10.6 s`; `5.2 / 5.3 / 4.9 s` | NCSTAR 1-2A Tables 3-2, 3-3, 3-4 |
| `Col 151` 1-storey box shell crush (`20 °C`) | Peak `1,030 kip` at `0.35 in.`, `~230 kip` at `2.0 in.` | NCSTAR 1-6C Fig. 6-14 |
| WTC 1 early roofline kinematics & duration | Initial tilt `>= 8°` S (`0°` E–W); `a ≈ 0.64 g` over first `~2.5 s` (`30 fps` video); total collapse `~12 s` | NCSTAR 1-6v1 Table 6-1; Chandler (2010); NCSTAR 1 §2.9 |
| WTC 2 tilt progression | `7°–8°` E + `3°–4°` S at initiation; East tilt grows to `20°–25°` during vertical descent | NCSTAR 1-6v1 Table 6-2; 1-6v2 Fig. 9-14 |

**Mandatory Forensic Audits logged on every baseline and sweep run (informational; do not alter outcome classes):**
1. **Audit A — "Missing Jolt" (`1,000 Hz` raw vs. `30 fps` camera-sampled `Floor 110` roofline):**
   Log `Floor 110` mean and per-corner vertical displacement $z(t)$ at `1,000 Hz`; compute both exact
   instantaneous acceleration and `30 fps` (`Δt = 1/30 s` central-difference, matching broadcast video)
   velocity $v_{30}(t)$ and downward acceleration $a_{30}(t)$ over `0..4.0 s`. Record minimum downward
   acceleration $a_{30,\min}$ after `E2` (whether $a_{30,\min} < 0$, i.e. upward deceleration "jolt",
   occurs or is filtered out) and mean acceleration over the first `100 ft` of drop vs. `0.64 g`.
2. **Audit B — Simultaneous Crush-Up vs. Crush-Down Ratio:**
   Record time histories of crushed upper-block storeys $N_{\text{up}}(t)$ and crushed lower-tower
   storeys $N_{\text{down}}(t)$ (`> 50 %` storey-height loss) and their ratio $N_{\text{up}} / N_{\text{down}}$
   at `t = 2 s, 4 s` and end of run (testing Bažant et al. 2008 vs. Szuladzinski et al. 2013).
3. **Audit C — WTC 2 Tilt & Angular Trajectory:**
   Record East–West and North–South tilt angles $(\theta_E(t), \theta_S(t))$ of the `Floors 85–110`
   upper block and horizontal CG offset relative to the core footprint prior to dust/crush completion.
4. **Audit D — Overboard Shed Mass Fraction:**
   Record exact mass ledger $M_{\text{intact}}(t) + M_{\text{confined\_rubble}}(t) + M_{\text{shed\_overboard}}(t) = M_{\text{total}}$
   throughout every run.

---

## 5. Solver, model, triggers, and sweeps

### 5.1 Solver extensions (`wtc7/xfe`)
1. **3D welded box & wide-flange fibre beam-columns with thin-walled local plate crippling:**
   `box_beam_section` reproduces exact $A, I_x, I_y, J, Z_x, Z_y$ of 4-plate rectangular box columns;
   compressive fibre/element stress incorporates AISC E7 slender-plate effective-width reduction $Q(b/t, T)$
   at peak and Wierzbicki–Abramowicz post-local-buckling plastic folding softening toward
   $P_m / (A \sigma_0) = s_{\text{fold}} \cdot 3.26 (t/b)^{2/3}$ (`s_fold = 1.0` baseline, swept in `P2`)
   over plastic axial shortening exceeding critical local buckling strain.
2. **Coupled 6-DOF breakable connections & 3-storey staggered splices:**
   Exterior truss seats (`4.625 in.` walk-off, `NCSTAR 1-6C Tables 5-2, 5-4`), core channel seats
   (`4.0 in.` walk-off, `Tables 5-3, 5-5`), perimeter column bolted butt-plate splices (`4` or `6`
   `A325`/`A490` bolts, milled compression bearing + tension/shear disconnect), spandrel moment/shear
   joints, core milled compression splices, and composite slab membrane ties.
3. **Multi-storey dynamic impact contact with natural geometric overboard shedding:**
   Dynamic vertical column-line and floor-bay impact contact transfers two-way Newton's-3rd-law normal
   and frictional forces across arbitrary multi-storey fall distances; detached nodes whose horizontal
   position $(X, Y)$ moves beyond the tower footprint (`207'-2" × 207'-2"` plus margin $\delta_{\text{shed}}$,
   baseline `24 in.` architectural curtain-wall overhang, swept in `P5`) shed overboard without deleting
   nodal mass.

### 5.2 Baseline 110-storey WTC 1 & WTC 2 models
- **Geometry & columns:** All `236` continuous perimeter columns (`101..459`) + `47` core columns
  (`501..1008`), `2` elements/storey (`Floors 1–110`), lobby trees (`Floors 1–9`), `52-in.` spandrels,
  MER framing (`7–8, 41–42, 75–76, 108–109`), and **Floors 107–110 Outrigger Hat Truss** (`16` box
  outriggers `A..P` + core trusses), with WTC 2 rotated `90°` CCW in plan per `NCSTAR 1 Fig. 1-3`.
- **Base boundary & service gravity:** Fixed column bases at Concourse Floor 1 (`z = 0`); unfactored
  `DL + SDL + 0.25 LL` matching `NCSTAR 1-2A` / `1-2B Table 3-1` (`~4,410 kip/storey` typical).

### 5.3 Triggers
- **`W1_nist` (WTC 1 NIST Case B pre-collapse state — primary WTC 1 baseline):**
  `NCSTAR 1-2B` Case B severed/heavily damaged columns (`Cols 112..151` North, `329..331` South, core
  `503, 504, 505, 506, 604, 704, 706, 805, 904` on `Floors 93–98`) + destroyed North floor bays (`94–97`)
  + Case B fire-zone temperatures (`600 °C` South/central floors & bowed South wall `Floors 95–98` with
  pulled-in/sheared truss seats releasing remaining weakened `Floor 98` perimeter/core support).
- **`W1_caseA` (WTC 1 NIST Case A central-impact state):** Same with `Case A` (`7` core cols removed).
- **`W2_nist` (WTC 2 NIST Case D pre-collapse state — primary WTC 2 baseline):**
  `NCSTAR 1-2B` Case D severed/heavily damaged columns (`Cols 407..440` South, `253, 254, 257, 258`
  North, `11` SE/East core cols `701, 702, 801, 802, 803, 901, 903, 1001, 1002, 1003, 1004` on
  `Floors 77–84`) + severed SE/East floor bays (`Floors 79–83`) + Case D fire-zone temperatures (`600 °C`
  East/SE zone `Floors 79–83`, releasing buckled East wall `Cols 305..355` at `Floor 81–82` to initiate
  asymmetric southeastward pivot).
- **`W2_caseC` (WTC 2 NIST Case C central-impact state):** Same with `Case C` (`9` core cols removed).
- **`W1_gap1..4` & `W2_gap1..4` (Ambient `20 °C` storey-removal & partial-section threshold sweep):**
  All steel at `20 °C`, no fire; remove `N = 1, 2, 3, 4` storeys (`Floors 98 - N .. 98` in WTC 1;
  `Floors 83 - N .. 83` in WTC 2) across `100 %` of columns (plus partial-section `50 %` and `75 %`
  asymmetric column removal at `N = 1, 2`) over ramp `t_r = 0.05 s` to locate the exact physical
  arrest-vs-runaway boundary.

### 5.4 One-at-a-time parameter sweeps (on `W1_nist` and `W2_nist`, plus `W1_gap1`)

| ID | Parameter | Baseline | Sweep values |
|---|---|---|---|
| P1 | Service live-load fraction | `0.25` | `0.0`; `0.50` |
| P2 | Box-column post-buckling folding factor `s_fold` | `1.0` (Wierzbicki–Abramowicz) | `× 0.75`; `× 1.25`; `compact` (no local plate softening) |
| P3 | Truss-seat vertical & horizontal failure capacities | `NCSTAR 1-6C Tables 5-2..5-5` | `× 0.75`; `× 1.25` |
| P4 | Perimeter & core column splice tension/shear capacity | as drawn / tested (`67.7 kip/bolt`) | `× 0.50`; `× 1.50` |
| P5 | Overboard debris shedding footprint margin $\delta_{\text{shed}}$ | `+24 in.` beyond ECRL | `+96 in.`; `infinite` (100 % confined Bažant upper bound) |
| P6 | Fire-zone steel temperature at trigger onset | `600 °C` in fire band | `20 °C` (ambient steel); `700 °C` |
| P7 | Mass-proportional collapse damping | `0.5 %` critical at $f_1$ | `0 %`; `2.0 %` |
| P8 | WTC 2 initial pre-release upper-block tilt (`W2` only) | computed dynamically from Case D | `0°` imposed; `+8° E, +3.5° S` pre-tilted |

Followed by two combined runs on `W1_nist` and `W2_nist`: all parameters at their arrest-favouring end,
and all at their collapse-favouring end.

---

## 6. Run length

Each run continues to **`25.0 s`** after trigger onset, or to `TOTAL` + `1.5 s`, or to confirmed
`ARRESTED_CRUSH` / `TOPPLE_SHED` + `2.0 s`, whichever comes first.

---

## 7. Model verification checks (must pass before full-tower verdicts are stated)

| Check | Criterion |
|---|---|
| Box-column shell crush benchmark (`wtc12/verify_box_crush.py`) | `14 × 13.5 × 0.25 in.` `Col 151` 1-storey strut (`wtc7.xfe` `box_beam_section` with crippling vs. `wtc7.xfe` 3D BLT shell model & `NCSTAR 1-6C Fig. 6-14`): peak load within `10 %` and cumulative crush energy from `0` to `2.0 in.` (and `0` to `36 in.`) within `15 %` |
| Multi-storey impact & shedding unit tests (`tests/test_wtc12_xfe.py`) | (1) Two-block elastic/plastic vertical collision satisfies Newton's-3rd-law linear momentum conservation within `1 %`; (2) Overboard footprint shedding conserves 100 % of nodal mass (`intact + confined + shed == M_0`); (3) Tilted block past `45°` CG overhang topples freely (`TOPPLE_SHED`) without artificial vertical guide forces |
| Gravity settled (`wtc12/verify_towers.py`) | At trigger onset on both WTC 1 and WTC 2: `KE / IE < 1 %`, roof `|v_z| < 0.1 in./s`, `0` detached connections, total gravity at `Fl 98`/`91` (WTC 1) and `Fl 83`/`77` (WTC 2) within `5 %` of `NCSTAR 1-6` reference tables, and elastic fundamental periods $T_1, T_2$ within `15 %` of `NCSTAR 1-2A Table 3-2` |
| Energy balance | External + thermal work equals `KE + IE + dissipated energy` (plastic, folding, damping, impact restitution/friction, broken-joint lost energy) within `5 %` throughout |
| Crush-zone mesh refinement | Doubling column subdivision (`4` el/storey vs. `2` el/storey across `±10` storeys around the impact zone) on `W1_nist` and `W2_nist`: outcome class unchanged |
| Repeatability | `W1_nist` repeated with identical settings: outcome class and `E1`–`E6` times unchanged |

If any check fails, the WTC 1 / WTC 2 verdict is withheld until resolved and the discrepancy is
reported openly. No check is waived after seeing results.

---

## Change log

| Date | Change | Reason |
|---|---|---|
| 2026-11-29 | Initial version finalized and hashed in `docs/compute_log.md` before any WTC 1 or WTC 2 hand or FE calculation. | Study scope aligned to audit post-initiation global propagation of both WTC 1 and WTC 2 across all 283 explicit columns and 110 storeys. |

