# Compute log

Hardware for all runs below unless stated: 8 logical CPUs (Intel(R) Core(TM) i5-8365U CPU @ 1.60GHz), 15 GB RAM, Linux 6.1.0-54-amd64.

## Pre-registration hash

| Time (UTC) | File | SHA-256 |
|------------|------|---------|
| 2026-10-22T06:56Z | docs/preregistration.md | 8732aee0e240e548d8a61a95614644d6ee7b7438caebd623eee1a07a8afb9335 |
| 2026-10-22T07:02Z | docs/preregistration.md (amended: S15 added) | 26c283764387fda59ca62aeb93b427a2eed4312c58cccb2c041186d010e9f2b8 |
| 2026-10-22T07:20Z | docs/preregistration.md (change log: A48 geometry correction; no criterion changed) | dc163303c816f19b3ac03a101259df556cf66b4eef56d69aa4fda7194e087486 |
| 2026-10-22T09:25Z | docs/preregistration.md (change log: follow-up runs recorded; no criterion changed) | a5af34e3868ffa4f3ee0f95eabe9f5024f1ff30c360d38fc3da46c6f93d7f2bd |
| 2026-10-23T09:29Z | docs/preregistration.md (Section 9 added: detailed model; before any thermal run of it) | e82ed1730ab327835debb6ad36bbd919f8d049bf07369b66b9bf4ed3f0a74a88 |
| 2026-10-25T20:54Z | docs/preregistration.md (change log: Section 9.4 rate rule applied; 0.9 in. mesh run at half rate; quarter-rate diagnostic added; before any of those runs) | 68ced1e6022e3fe03aa7437fc56970bf2e0849cd49b4227a1665770351bad7e4 |
| 2026-10-25T20:57Z | docs/preregistration.md (change log: priority 2 at half rate; before any priority-2 run) | 00615045e1c4c5acf9cd32d1f4bfcd7341b08849d567124bdf95640401338e0c |
| 2026-10-31T16:56Z | docs/preregistration.md (change log: Section 6 repeat of the combined run and the divergence diagnostic; before either run) | 597ca147847bb51f997327b8fa253f41dadd140c44985c4bdcfea0741d3b8bb5 |
| 2026-11-01T06:52Z | docs/preregistration.md (change log: NIST-replica diagnostic for gate item 5; before any of its runs) | 9d4a8db1f39dba5abaefd55a4f5d9827d4de69bc68dbe6e67205a3774876004c |
| 2026-11-26T06:16Z | docs/preregistration.md (change log: conditional Phase 3 start recorded) | d0e104390c165922a533327bf069b4deeb35f30538184df42600a7ffeec57ed7 |
| 2026-11-26T06:16Z | docs/phase3_preregistration.md (Phase 3 finalized; before any Phase 3 calculation) | ae4ef1f3f1dd05ca3b1d7885270c055e7c12709836e6a8afb9d22f8851ff6cf5 |
| 2026-11-29T19:58Z | docs/wtc12_preregistration.md (WTC 1 & WTC 2 finalized; before any WTC 1 or WTC 2 calculation) | 7b891d3d274e50a026ba9c417f84b779a09a28d554e9a228b1f50a0659c27908 |

No finite-element run had been made when the first two hashes were recorded. The third was recorded after the first (superseded) baseline run and the fourth after all reported runs; each adds a change-log entry only. The fifth was recorded after all priority-2 runs and before the two follow-up runs it describes; the sixth after those and before any NIST-replica run.

## Runs

### Solver and settings (Phase 1 beam-element model)

`wtc7/fe2d.py`: 2D corotational Euler-Bernoulli beams (3 Gauss points, 13 fibres per section:
12 flange strips + 1 web), temperature-dependent elastoplastic steel with isotropic hardening on
the NIST or EC3 flow curve, thermal strain. Connections are zero-length springs. Implicit Newmark
(beta 0.3025, gamma 0.6) in pseudo-time with lumped mass scaled by 100 and mass-proportional
damping 2 /s; step 2 s (2 °C), halved on non-convergence down to 2/4096 s; Newton with up to 25
iterations and a 3-step backtracking line search; after each converged step every breakable
spring is checked and the step re-solved with failed springs removed (the NIST §11.2.9 approach).
Contact penalties: normal 5.0e4 kip/in., tangential 2.0e4 kip/in. Quasi-static checks: kinetic over
stored strain energy, and a run at half the heating rate.

### Run history before the reported set

| Run | Code state | Outcome | Wall time | Use |
|---|---|---|---|---|
| baseline, first attempt | contact force sign error | diverged at 124 °C | 45 s | none (bug found, unit tests added) |
| baseline, second attempt | square bearing faces (normal to girder), contact penalties 5,000 / 1,000 kip/in., no line search | girder end snapped 6.1 in. east at 368 °C beam, solver stopped (INCOMPLETE) | 280 s | superseded; led to the A48 geometry correction (preregistration change log) |
| baseline, third attempt | grid bearing faces, soft penalties | stopped by hand at about 130 °C to stiffen contact (penetration about 0.2 in. at 1,000 kip) | n/a | none |
| check_solver_nolinesearch | grid faces, stiff penalties, no line search, no flow-table cache | see summary | see summary | solver cross-check against the reported baseline |

### Reported runs (2026-10-22)

67 runs: 31 primary (baseline, S1 to S15, the preregistered most-favourable combination,
mesh, rate and solver checks, square-face diagnostic) and 36 follow-up (friction scan,
skew, mesh checks of the walk-off runs, every parameter at friction 0.20, half-rate checks,
NIST-like idealization, corrected most-favourable combination). Total wall time 5.7 h on the
hardware above, 3 or 4 runs at a time, one core each. Median run 268 s (range 77 s to 1,303 s;
runs with the released slab are the slowest because of the extra slab nodes).

| Mesh | Elements | DOF | Wall time, baseline configuration |
|---|---|---|---|
| Baseline (2 elements per girder segment, 1 per stud spacing) | 153 | 498 | 326 s |
| x2 | 306 | 957 | 372 s |
| x4 | 612 | 1,875 | 458 s |

Per-run element counts, steps, wall times and statuses: `results/phase1/summary.md`, section
"Compute". Raw histories: `results/phase1/runs/*.json`.

To budget a rerun of all 67 runs: about 6 core-hours with this code and hardware.

## 2026-10-23: drawings, screening re-run, detailed model

### Screening model with the drawings geometry

`phase1/plan_model.py` with `geometry=drawings` (assumptions A90 to A99), same solver and settings as
above. Output in `results/phase1/runs_drawings/` (`WTC7_RUNS=runs_drawings phase1/run_one.py ...`).
One core per run, three or four at a time; about 350 to 470 s per run.

### Detailed (shell) model

Solver `wtc7/xfe` (C kernel `wtc7/xfe/kernel.c`, compiled on first use with
`gcc -O3 -march=native -fopenmp`; gcc 12, Debian 12). Belytschko-Lin-Tsay shells with five Gauss
points through the thickness. Stiffness hourglass control with coefficient 0.1. Central differences
at 0.9 of the smallest stable element step; elements below the per-part median step get added mass,
which is reported for each run. Mass-proportional damping 1.26 /s. Penalty contact at 0.1 m/dt^2.

| Item | Value |
|---|---|
| Speed on a 44k-shell test model, 4 s of simulated time | 1 thread 2.5 h; 2 threads 1.4 h; 4 threads 1.0 h (4.8 ms/cycle) |
| CalculiX for the verification cross-check | 2.20 from the Debian packages, unpacked locally (`scripts/get_calculix.sh`) |

Gravity-only pilots (no heating) were run on the coarse mesh to check the load path. They are
not results. The first pilots found the exterior-seat clamping that led to A99.

### 2026-10-24: wall times and where the runs were made

The full-mesh baseline took 14.7 h of wall time on the laptop (four cores, two runs at a time),
against about 2.5 h predicted from a short timing pilot. The cause was not the CPU: the laptop was
suspending (37 suspends since boot by 2026-10-25), and the run's process had about 15 % of the wall
time on the CPU. Suspend was disabled at about 2026-10-25T02:50Z; after that a full-rate 1.8 in. run
took 2.9 to 3.1 h with two threads (about 13.4 ms per cycle). The plan to move the runs to a faster
machine (`docs/running_elsewhere.md`) was dropped on 2026-10-25, and all runs are made on the laptop.
Wall times recorded before that (`wall_s` in the run JSONs of baseline, mu0, mu0.1, mu0.2 and mu0.22)
include sleep. The suspend count reached 40 by 2026-10-26T22:00Z, so a few later runs include short
sleeps as well (the half-rate runs took 3.7 to 4.7 h). No result depends on wall time.

### 2026-10-25 to 2026-10-27: rate check, half-rate set and the 0.9 in. mesh

- The full-rate priority-1 set (17 runs) was completed on 2026-10-25. The half-rate baseline moved
  T_E3 by 411 C, so the Section 9.4 rule applies (change log and hashes above). The half-rate set
  (`--set p1_half`, 15 runs and a quarter-rate baseline) ran from 2026-10-25T21:00Z to
  2026-10-27T07:12Z.
- The 0.9 in. half-rate mesh run (`check_mesh_fine_r0.5`) first diverged after 30 cycles. The cause was
  a mesh-generation fault, not the solver. Each beam's skewed end cut (flange-tip offset up to 1.04 in.)
  was tapered over the first station interval only; at 0.9 in. that interval is shorter than the offset,
  so the corner elements at the flange tips folded nearly flat (smallest edge 0.057 in., characteristic
  length 0.003 in.). The taper now runs to the first station at least 1.5 times the offset
  (`phase1/shell_model.py`). The 1.8 and 3.6 in. meshes are unchanged: their node coordinates and
  connectivity hash the same before and after the change. At 0.9 in. the smallest edge is now 0.387 in.,
  and 2,000 cycles step stably. The diverged attempt is kept in `results/phase1/shell/superseded/`, and
  the run was restarted on 2026-10-27, beside the priority-2 queue.

### 2026-11-01 to 2026-11-02: NIST-replica diagnostic

- `nist_replica` (`--set nist`, one job on 4 threads) started 2026-11-01T06:53Z, after the change-log
  hash above, and finished 2026-11-01T08:50Z (7,068 s). It walked off, so the four restore runs
  (`--set nist_restore`, two jobs on 2 threads each) ran from 2026-11-02T02:10Z to 2026-11-02T09:41Z,
  3.2 to 4.1 h each. The laptop was rebooted between the two sets; no run was in progress.

## Phase 3: hand calculations and solver verification

### 2026-11-26 to 2026-11-28: Steps 1 to 3

- `docs/phase3_preregistration.md` (`ae4ef1f3f1dd...`) and `docs/phase3_plan.md` were locked and hashed
  above at `2026-11-26T06:16Z` prior to any Phase 3 calculation.
- `phase3/hand_calcs.py` ran after the hash was recorded and wrote `results/phase3/hand_calcs.md` and
  `results/phase3/hand_calcs.json` (tributary loads within 1 to 2 % of NIST Floor-8 ANSYS loads; double-span
  bridging and falling-floor impact energy bounds; AISC 360 E3 critical unbraced storey counts for Columns
  79, 80, 81, 76, 77, 78; Truss 2 east-support loss check).
- `wtc7/xfe` (`wtc7/xfe/kernel.c`, `wtc7/xfe/__init__.py`) was extended with 3D co-rotational elastoplastic
  fibre beam-columns (3-point Gauss-Lobatto x 32-fibre sections, exact Rodrigues nodal orientation tracking,
  smooth removal multiplier `bfac`), coupled 6-DOF breakable connections and two-storey column splices, and
  mass-conserving node-to-floor impact contact.
- All 8 closed-form Phase 3 checks (`tests/test_phase3_xfe.py`) and all 41 Phase 1 tests pass (`49 passed`).
- Independent 3D frame sudden center-column removal benchmark (`phase3/verify_benchmark.py` ->
  `results/phase3/verification.md`): `wtc7.xfe` (1.45 s wall time, energy balance error `0.03 %`) matches
  CalculiX 2.20 (`B31`, `*DYNAMIC`) within **4.08 %** at Floor 1 and **4.07 %** at the roof (inside the
  pre-registered `10 %` gate).

### 2026-11-28: Steps 4 and 5 (FOIA drawing extraction and 47-storey 3D model verification)

- Extracted storey elevations, 82 main column + 15 transfer sub-column plan coordinates, built-up column and
  two-storey splice schedules, perimeter wind-girder schedules (`WG-1..58`), Transfer Trusses 1 to 3 and plate
  girders (`MG-21, 22, 23, 27, 53`), east/west penthouses, and coupled connection rules (`phase3/data.py` ->
  `data/phase3/*.json`, `docs/phase3_assumptions.md` `A100` to `A112`) from Frankel `E12/13`, `E120` and
  Cantor `S-14`, `S-15`, `S-16`, `S-17`, `S-17A`, `S-18`, `S-22`, `S-23`.
- Assembled the 47-storey + penthouse 3D model (`phase3/building_model.py`: `24,762` 6-DOF nodes = `148,572`
  DOFs, `16,939` 16-fibre co-rotational beam-columns, `17,736` breakable interior/spandrel/splice/slab-tie
  joints, `dt = 1.70e-4 s`, `0.337 %` added mass, `~2.68 ms/step` on 4 physical threads with L3-cached exact
  elastic resultant tracking, lock-free sparse CSR joint gather, fused single-pass central-difference update,
  and `.npz` settled-state checkpointing).
- Static gravity verification (`phase3/verify_model.py` -> `results/phase3/model_summary.md` & `.json`):
  settled at `t = 1.85 s` (`29.9 s` wall time) with `KE / IE = 0.065 %` (`< 1 %`), roof `|v_z| = 0.080 in./s`
  (`< 0.10 in./s`), energy balance error `0.061 %` (`< 5 %`), zero prematurely detached joints under `1.0x`
  service gravity, total Floor-8 gravity `173,637 kip` (`-0.29 %` vs NIST `174,136 kip` target), and East/Core
  column axial loads matching `NCSTAR 1-9 Fig. 11-21` (`Col 79 = 7,632 kip` vs `7,525 kip`, `+1.4 %`;
  `Col 80 = +0.2 %`; `Col 81 = -0.5 %`; `Col 76 = +0.3 %`; `Col 78 = +1.2 %`). First vertical superstructure
  period `T_v1 = 0.649 s` fixes pre-registered removal duration `t_r = 0.0649 s` prior to any removal run.
- Full test suite: `53 passed` (`41` Phase 1 + `8` Phase 3 solver + `4` Phase 3 47-storey building tests).

## WTC 1 & WTC 2: pre-registration, hand calculations, solver verification, and 110-storey 3D model scaffold

### 2026-11-29: Steps 1 to 5 (milestone locked in)

- Archived and SHA-256 verified 10 primary NIST NCSTAR WTC 1 & 2 volumes (`ncstar1.pdf`, `ncstar1-1.pdf`,
  `ncstar1-1av1.pdf`, `ncstar1-2a.pdf`, `ncstar1-2bv1.pdf`, `ncstar1-2bv2.pdf`, `ncstar1-3a.pdf`, `ncstar1-6v1.pdf`,
  `ncstar1-6v2.pdf`, `ncstar1-6c.pdf` in `sources/SHA256SUMS`; reproducible fetch script `scripts/fetch_sources.sh`)
  and compiled page-cited primary fact sheets (`docs/wtc12_sources/nist_facts.md`,
  `docs/wtc12_sources/literature_notes.md`).
- Locked `docs/wtc12_preregistration.md` (`7b891d3d274e50a026ba9c417f84b779a09a28d554e9a228b1f50a0659c27908`) and
  `docs/wtc12_plan.md` at `2026-11-29T19:58Z` above prior to any WTC 1 or WTC 2 calculation.
- Executed `wtc12/data.py` -> `data/wtc12/{wtc1_geometry,wtc2_geometry,schedules}.json` and
  `docs/wtc12_assumptions.md` (`B1` to `B12`): exact 110-storey + roof elevations (`1,368'-0"` WTC 1, `1,362'-0"`
  WTC 2, `0.0 in.` closure error), all 283 continuous columns (`236` perimeter `14-in.` boxes + `47` core box/W14
  columns with WTC 2's exact `90 deg` CCW plan rotation), 12 steel grades (`36` to `100 ksi`), Outrigger Hat Truss
  (`A..P`), truss-seat capacities, and `NCSTAR 1-2B` / `1-6` `Case A/B` (WTC 1) & `Case C/D` (WTC 2) impact maps.
- Executed `wtc12/hand_calcs.py` -> `results/wtc12/hand_calcs.{md,json}`: cumulative service gravity within `0.4` to
  `4.8 %` of NIST global targets (`WTC 1 Fl 105 = -0.61 %, Fl 91 = +3.09 %`; `WTC 2 Fl 105 = -0.39 %, Fl 77 = -4.76 %`;
  base `585,150 kip`); whole-storey 283-column folding vs. compact squashing vs. 1-storey drop energy bounds; floor-seat
  pancake margin (`141.9x` impact-over-seat weld energy); `1.5 ms` column-buckling spike vs. `109.2 ms` block axial wave
  period & `33.3 ms` camera-frame "missing jolt" filter; WTC 2 `13.2 deg` (core edge) to `29.0 deg` (outer wall) static
  topple overhang bounds.
- Extended `wtc7/xfe` (`wtc7/xfe/kernel.c`, `wtc7/xfe/__init__.py`) with `box_beam_section` (exact `A, Ix, Iy`, Bredt
  closed-cell `J`, local plate crippling `q_cripple`, and Wierzbicki-Abramowicz post-buckling folding `pm_fold`),
  exact prescribed-actuator work accounting in `integrate()`, and `TowerContact` (`contact_tower`: `128 x 32 x 32` 3D
  spatial-grid multi-storey dynamic impact with two-body reduced-mass stability and natural geometric `207'-2" x 207'-2"`
  footprint overboard debris shedding, zero mass deletion).
- Executed `wtc12/verify_box_crush.py` -> `results/wtc12/verification.{md,json}`: `Col 151` `box_beam_section` (`2 el/storey`,
  energy error `0.13 %`) matches both the `1,248`-element 3D BLT J2 shell crush model (`peak -8.81 %`, `0-2 in.` crush
  energy `-9.94 %`, shell energy error `0.023 %`) and NIST `NCSTAR 1-6C Fig. 6-14` (`peak -6.21 %`, `0-2 in.` crush
  energy `-5.49 %`), passing all pre-registered `10 %` peak / `15 %` crush-energy gates.
- Scaffolded and verified `wtc12/tower_model.py` (`build_tower_model`, `apply_impact_damage`, `apply_column_gap`,
  `JoltAndPropagationAudit`) and `tests/test_wtc12_towers.py` + `tests/test_wtc12_xfe.py`: `60 passed` across the entire
  WTC 7 + WTC 1/2 repository test suite.

### 2026-12-03: Steps 5b, 6, 7 (Milestone 1 core runs), and Step 8 (unified website + 3D viewer)

- **Step 5b — Full 110-storey WTC 1 & WTC 2 static gravity & elastic sway verification (`wtc12/verify_towers.py` ->
  `results/wtc12/model_summary.{md,json}`):**
  - Applied `NCSTAR 1-2A §3.2.6` rigid spandrel-column panel-zone stiffness (`1.22x` perimeter column modulus and clear-span
    Timoshenko spandrels), exact centroidal `box_beam_section` flange inertia distribution (`b_plastic0 = 0` at initialization),
    and top MER `108–109` SDL adjustments (`wtc12/data.py`).
  - **WTC 1** (`65,636` nodes / `393,816` DOFs / `104,836` beams, `dt = 0.221 ms`, `added_mass = 1.846 %`, settle wall time
    `78.8 s`): `KE/IE = 0.0018 %`, roof `max|v_z| = 0.0232 in./s`, `0` detached joints, energy error `0.0001 %`; gravity
    checks vs. NIST: `Fl 105 = -2.83 %`, `Fl 98 = +1.91 %`, `Fl 91 = -4.94 %`, `Fl 89 = +2.27 %`, base `526,002.8 kip`
    (`50.67 %` core); sway periods `T1 = 10.61 s` (`-6.93 %` vs. `11.4 s`), `T2 = 9.59 s` (`-10.37 %` vs. `10.7 s`).
  - **WTC 2** (`65,540` nodes / `393,240` DOFs / `104,836` beams, `dt = 0.221 ms`, `added_mass = 1.838 %`, settle wall time
    `84.1 s`): `KE/IE = 0.0005 %`, roof `max|v_z| = 0.0277 in./s`, `0` detached joints, energy error `0.0001 %`; gravity
    checks vs. NIST: `Fl 105 = -2.67 %`, `Fl 83 = +5.20 %`, `Fl 77 = -2.32 %`, `Fl 73 (below MER 75-76) = +3.96 %`, base
    `525,002.7 kip` (`50.84 %` core); sway periods `T1 = 10.54 s` (`-7.54 %` vs. `11.4 s`), `T2 = 9.53 s` (`-10.93 %` vs. `10.7 s`).
- **Solver & Energy-Ledger Refinements (`wtc7/xfe/kernel.c`, `wtc7/xfe/__init__.py`, `wtc12/run_matrix.py`):**
  - Fixed premature `pm_fold` plasticity trigger (`ep == 0` now uses initial crippling threshold `q_sec`), Taylor `rel_rot`
    branch, retired-beam fast-skip, and continuous `ground_catch` + Pass 3 post-integration exact contact work + `s_bend`
    energy consistency (cutting `beam_forces` `3.7x` to `14.66 ms/step` uncontended and dropping `Fl 85..111` `mesh4`
    energy error from `1.83 %` to `0.601 %`).
  - Fixed `0.5 s` rolling-mean arrest window, `0..4.0 s` pre-registered `Audit A` jolt window, `TOPPLE_SHED` lower-tower
    settling kinetic-energy check, and exact orthogonal `Rnode`-consistent `_impose_initial_upper_tilt()` (`P8`).
- **Steps 6–7 Milestone 1 Verification Gates & Core Matrix (`17 / 59` core runs completed ->
  `results/wtc12/matrix_summary.{md,json}`, `results/wtc12/runs/*.json`):**
  - **Primary Verdicts:** **`WTC 1: PROPAGATION SUFFICIENT`** (`W1_nist` `TOTAL` in `19.25 s`, drop `1,282.2 ft`, `a_30,min = -0.081 g`,
    `a_100ft = +0.83 g`, `N_up/N_down = 10/75`, `9.1 %` shed, energy err `4.30 %`, `wall = 7,093 s`); **`WTC 2: PROPAGATION SUFFICIENT`**
    (`W2_nist` `TOTAL` in `15.75 s`, drop `1,247.5 ft`, `a_30,min = +0.245 g` no reversal, `a_100ft = +0.88 g`, `N_up/N_down = 22/69`,
    peak tilt `+45.6 E / +24.4 S deg`, `9.9 %` shed, energy err `4.75 %`, `wall = 6,330 s`).
  - **§7 Gates Passed:** `W1_nist_repeat` bit-exact (`repeatability_exact = true`); `W1_nist_mesh4` `TOTAL` (`1,248.1 ft`,
    `10/85`, `1.03 %` err); `W2_nist_mesh4` `TOTAL` (`1,239.5 ft`, `22/67`, `1.02 %` err); `W1_caseA` `TOTAL` (`1,274.5 ft`,
    `1.16 %` err); `W2_caseC` `TOTAL` (`1,213.8 ft`, `1.26 %` err).
  - **Thresholds & Bounds Completed (`11/12` `TOTAL` at `0.95 %–3.76 %` energy err):** `W1_gap1` (`TOTAL`, `1,247.6 ft`,
    `a_100ft = +0.63 g`, `1.36 %` err), `W2_gap1_75pct` (`TOTAL`, `1,272.0 ft`, `1.26 %` err), `W1_P2_compact` (`TOTAL`,
    `1,314.9 ft`, `1.76 %` err), `W1_P6_T20C` (`TOTAL`, `1,266.2 ft`, `1.61 %` err), `W2_P6_T20C` (`TOTAL`, `1,292.9 ft`,
    `1.39 %` err), `W2_P8_tilt8E` (`TOTAL`, `1,305.4 ft`, `18.0 %` shed, `1.34 %` err), `W1_combined_collapse` (`TOTAL`,
    `1,250.2 ft`, `0.95 %` err), `W2_combined_collapse` (`TOTAL`, `1,185.2 ft`, `1.05 %` err), and `W2_combined_arrest`
    (`TOTAL`, `1,319.2 ft`, `19.5 %` shed, `3.76 %` err).
  - **Honest Disclosure (`W1_combined_arrest`):** Reached `t_cap = 25.0 s` at `drop = 1,165.9 ft` (`N_up/N_down = 10/69`) as
    `INCOMPLETE` (just short of `80 %` Floor-15 crush), with a transient `6.30 %` energy-error peak at `t = 16 s` (decaying to
    `3.64 %` at `t = 24 s`), leaving `all_energy_errors_under_5pct = false` per §7 without waiver. Remaining `42` single-parameter
    sweeps (`W1/W2_P1..P7` individual variants & `gap2..4`) remain resumable via `wtc12/run_matrix.py --workers 4 --threads 1`.
- **Step 8 — Unified Website & 3D Viewer Integration (`wtc12/export_viewer.py`, `reports/forensic/viewer/wtc12_viewer.js`, `reports/forensic/index.html`):**
  - Packed summaries, `14` kinematic trace sets, and `8` 110-storey 3D keyframe sets into `reports/forensic/viewer/wtc12_data/wtc12_bundle.js`
    (`6.6 MB`, `file://`-compatible). Integrated `WTC 7 | WTC 1 | WTC 2` switcher, Plain-English Audit Cards, dynamic matrix
    tables, and Three.js r147 3D collapse/tilt/shedding viewer + SVG scrubber into `reports/forensic/index.html` while keeping
    all WTC 7 content untouched.
- **Verification:** `60 passed` in `pytest -q tests`; pre-registration SHA-256 hashes unchanged; all JS/HTML scripts syntax-checked cleanly.

### 2026-12-03 (late): NIST Structural Spec Audit & `20 °C` Collapse Root-Cause Diagnosis

- **Audit (`docs/wtc12_sources/nist_spec_audit.md`):** Archived exact line-cited findings from `sources/text/ncstar1*.txt` and a `0.50 s` dynamic replay of `W1_P6_T20C` and `W2_P6_T20C`:
  - Pre-impact static DCRs in both towers were low (`22.8 %–25.9 %` perimeter, `25.8 %–29.2 %` core), ruling out insufficient column sizing or excess gravity weight.
  - Both `20 °C` runs failed via perimeter zippering at the edge of the opening at `t = 0.15 s` (`Col 110/152 @ Fl 97` on WTC 1; `Col 406/441 @ Fl 83` on WTC 2) due to three compounded factors: applying NIST's summary hole as a flat `4–6` storey rectangle rather than the real banked diagonal wing gash, a `0.05 s` shock removal (`~2×` DLF vs. real `0.6–0.7 s` impact / NIST static step), and Wierzbicki–Abramowicz thin-walled plate-folding softening (omitted by NIST in `NCSTAR 1-6C`).
  - Documented verified NIST spec contradictions/errata/overrides (`NCSTAR 1` `35+2` vs `1-6v2` `"41 (112..151)"`, `1-6v1` Finding 29 `"WTC 1"` typo, `1-2A §2.5.5` drawing errors, `1-3A/D` grade/yield scatter, `1-6v2` artificial WTC 1 Hat Truss strengthening, WTC 2 elastic super-element, zero spandrel/floor CTE, and WTC 7 `NCSTAR 1-9` errata).

### 2026-12-03 (night): Lock Pre-Registration for WTC 1/2 Impact Damage (`Part A`) & Fire Initiation (`Part B`)

- **Pre-registration locked & hashed prior to any `wtc_impact` calculation:**
  - `docs/impact_init_preregistration.md` SHA-256: `7f29c426a64e24ece714db7a847cab8615365c87ac346e519afdddfab03aa3b5`
  - Prior locked hashes verified untouched: `docs/wtc12_preregistration.md` (`7b891d3d...`), `docs/phase3_preregistration.md` (`ae4ef1f3...`).
  - Fact sheets compiled in `docs/impact_init_sources/aircraft_impact_facts.md` and `docs/impact_init_sources/fire_thermal_facts.md`; architecture & ordered steps in `docs/impact_init_plan.md`.

### 2026-12-04: Part A First-Principles Impact Maps & Part B Gate 1 (`20 °C` Survival)

- **Component Ballistic Verification (`.venv/bin/python wtc_impact/verify_impact_components.py` -> `results/impact_init/impact_verification.{json,md}`):**
  - `4 / 4 MATCH` between analytical rigid-plastic/hydrodynamic cutting physics (`penetration_physics.py`) and 3D dynamic `wtc7.xfe` benchmarks: `WTC1_InboardWingFuel_vs_Col130_443mph` (`SEVERED`), `WTC1_DryWingtip_vs_Col108_443mph` (`INTACT`), `WTC1_EngineCore_vs_Core504_W14_360mph` (`SEVERED`), `WTC2_EngineCore_vs_Core1001_Box_440mph` (`SEVERED`).
- **Part A Blind Impact Penetration Maps (`.venv/bin/python wtc_impact/run_impact.py` -> `results/impact_init/impact_maps.json`, `impact_report.md`, `docs/impact_init_assumptions.md`):**
  - `WTC1_Baseline`: `33` entry+exit perimeter columns severed (within `5.7 %` of `NCSTAR 1` `35–37`, `Fl 94–98` diagonal slit + South exit `Cols 330–332`), `1` core severed (`503`; `1–4` across `Low`–`High`), `18/47` SFRM core columns stripped.
  - `WTC2_Baseline`: `31` entry+exit perimeter columns severed+heavy (within `6.1 %` of `NCSTAR 1` `33–34`, `Fl 78–83` diagonal slit + NE exit `Cols 251–254`), `2` severed + `1` heavy core (`1002, 1003, 902`; `2–4` across `Low`–`High`), `14/47` SFRM core columns stripped.
- **Part B Gate 1 — Post-Impact `20 °C` Diagonal-Gash Survival (`.venv/bin/python wtc_impact/verify_post_impact_20c.py` -> `results/impact_init/post_impact_20c.{json,md}`):**
  - Settled 110-storey pre-initiation checkpoints (`build_initiation_tower()`: `compact_boxes=True`, `52-in.` spandrels with shear-equivalent `SP_*` modulus, slab diaphragm + bridging + diagonal ties, seated `MER_WF_CONN`, `164.5 s` each): `WTC 1` (`added_mass = 0.0537 %`, `KE/IE = 0.00009 %`, `detached = 0`, `err = 0.00011 %`), `WTC 2` (`added_mass = 0.0426 %`, `KE/IE = 0.00010 %`, `detached = 0`, `err = 0.00013 %`).
  - `6.0 s` post-impact ambient (`20 °C`) runs with physical `0.58–0.72 s` cosine load/orphan transit ramp (`wall = 470.9–930.6 s`):
    - **`W1_diag_20C_Baseline`: `STANDS`** (`drop = 0.71 in.`, `v_z = -2.71 in./s`, `tilt = (-0.00° E, -0.01° S)`, `KE/IE = 0.441 %`, `err = 0.350 %`, `DCR = (0.717, 0.567)` -> saved `wtc1_Baseline_post_impact.npz`).
    - **`W2_diag_20C_Baseline`: `STANDS`** (`drop = 0.48 in.`, `v_z = +0.01 in./s`, `tilt = (+0.02° E, +0.02° S)`, `KE/IE = 0.303 %`, `err = 0.015 %`, `DCR = (0.651, 0.588)` -> saved `wtc2_Baseline_post_impact.npz`).
    - Brackets: `W1_diag_20C_Low` **`STANDS`** (`0.66 in.`, `0.331 %`), `W1_diag_20C_High` **`STANDS`** (`0.83 in.`, `0.728 %`), `W2_diag_20C_Low` **`STANDS`** (`0.47 in.`, `1.081 %`), `W2_diag_20C_High` **`LOCAL_FAILURE_ARREST`** (`0.51 in.`, `+0.24 in./s`, `2.105 %`).
  - **Root-cause confirmation (`Q2`):** Both towers stand stably at `20 °C` with under `1 in.` roof settlement once the physical diagonal slit, true `52-in.` spandrel `Mp`, intact-floor slab continuity, `compact_boxes=True`, and `0.6–0.7 s` impact ramp replace the flat rectangle + `0.05 s` shock + fibre box-folding trigger.

### 2026-12-04 (cont.): Part B Gate #3 Verification & Gate 2 Complete 22-Case Fire-Initiation Matrix

- **Gate #3 Thermal & Creep Benchmarks (`.venv/bin/python wtc_impact/thermal_creep.py` -> `results/impact_init/thermal_verification.{json,md}`):**
  - Closed-form insulated SFRM ODE (`dt = 1.0 s`): **`0.000000 %` RMS** (`< 1.0 %` PASS).
  - Bare steel radiation+convection ODE (`1.0 s` vs `0.01 s` ref): **`0.001384 %` RMS** (`< 1.0 %` PASS).
  - SFRM stripping contrast: stripped floor truss reaches `600 °C` in `2.0 min`; upgraded `2.2-in. BS_II` truss stays at `319.59 °C` max under travelling fire (`428.4 °C` after `60 min` constant `1000 °C`).
  - `NCSTAR 1-6C Eqs. 7–9` creep (`600 °C, 15 ksi, 30 min`): `16.0496 %` (`0.0000 %` error vs Eq. 7 closed-form; `0.0 %` at `T <= 350 °C`).
- **Part B Gate 2 — Pre-Registered `22`-Case Fire & Creep Matrix (`.venv/bin/python wtc_impact/run_initiation_matrix.py --workers 4 --threads 1` -> `results/impact_init/initiation_summary.{json,md}`, `results/impact_init/runs/*.json`):**
  - Modeled with `midspan_trusses=True` composite floor framing (each `20 °C` post-impact checkpoint re-verified `STANDS` before heating), `33` thermal groups (`max(btg) = 32 < 64`), smooth sub-stepped trapezoidal `NCSTAR 1-6C` creep every `20` cycles, **zero** imposed pull-in forces, **zero** artificial Hat Truss `Fy` boosts, and **zero** WTC 2 elastic super-element.
  - Energy conservation across all `22 / 22` full-tower runs: **`0.17 % – 0.55 %`** max error (`<< 5.0 %`).
  - **WTC 1 (`10 / 11` `INITIATED_COLLAPSE`, `1 / 11` `LOCAL_FAILURE_ARREST`):**
    - `W1_ImpactBase_StrippedSFRM`: **`INITIATED_COLLAPSE`** at **`88.7 min`** (obs. `102 min`), `drop = 12.77 ft`, `tilt = (+1.0° E, -4.5° S)`, `max_bow = 146.1 in.` South, `err = 0.35 %`. Bracket `Low/High`: `88.7 / 84.0 min` (`0.36 % / 0.31 %`).
    - `W1_Sens_T600` (`600 °C` peak, stripped): **`LOCAL_FAILURE_ARREST`** (`0.58 ft` drop, `0.0°` tilt, `bow = 30.0 in.`, `err = 0.55 %`); `W1_Sens_T800`: `105.0 min` (`0.48 %`).
    - `W1_FireOnly_IntactSFRM`: `105.0 min` (`0.37 %`); `W1_FireOnly_Bare`: `46.7 min` (`0.33 %`); `W1_ImpactBase_IntactSFRM`: `105.0 min` (`0.38 %`); `W1_Sens_CreepOFF`: `88.7 min` (`0.43 %`); `W1_Sens_FyNominal`: `86.3 min` (`0.33 %`); `W1_Sens_CoreIntact`: `91.0 min` (`0.36 %`).
  - **WTC 2 (`11 / 11` `INITIATED_COLLAPSE`):**
    - `W2_ImpactBase_StrippedSFRM`: **`INITIATED_COLLAPSE`** at **`38.7 min`** (obs. `56 min`), `drop = 12.15 ft`, `tilt = (+4.6° E, +2.2° S)`, `max_bow = 51.7 in.` East, `err = 0.19 %`. Bracket `Low/High`: `40.0 / 37.3 min` (`0.17 % / 0.23 %`).
    - `W2_Sens_T600`: `60.0 min` (`0.42 %`); `W2_Sens_T800`: `45.3 min` (`0.27 %`); `W2_FireOnly_IntactSFRM`: `60.0 min` (`0.26 %`); `W2_FireOnly_Bare`: `28.0 min` (`0.26 %`); `W2_ImpactBase_IntactSFRM`: `60.0 min` (`0.33 %`); `W2_Sens_CreepOFF`: `40.0 min` (`0.26 %`); `W2_Sens_FyNominal`: `37.3 min` (`0.17 %`); `W2_Sens_CoreIntact`: `40.0 min` (`0.17 %`).

## WTC 7 Phase 3: Full-Building 50-Run Collapse Matrix, §8 Verification & 3D Integration

### 2026-12-07: Solver/Model Stabilization, Complete 50/50 Matrix, Report & 3D Viewer

- **Pre-registration SHA-256 verified untouched:**
  - `docs/phase3_preregistration.md`: `ae4ef1f3f1dd05ca3b1d7885270c055e7c12709836e6a8afb9d22f8851ff6cf5`
  - `docs/wtc12_preregistration.md`: `7b891d3d274e50a026ba9c417f84b779a09a28d554e9a228b1f50a0659c27908`
  - `docs/impact_init_preregistration.md`: `7f29c426a64e24ece714db7a847cab8615365c87ac346e519afdddfab03aa3b5`
- **Solver & model fixes (`wtc7/xfe/kernel.c`, `phase3/building_model.py`, `phase3/verify_model.py`, `phase3/run_matrix.py`):**
  - Enabled `rot_fail` + rotational lift-off (`|th| > 0.50`) on `kind == 3` splices and removed duplicate `state == 1` splice elastic torsion; added optional in-plane concrete slab compression (`kc > 0` for `dl < 0`) to `kind == 4` ties (`0.0%` tension change).
  - Stabilized 47-storey lateral/composite floor behavior (`composite_floor_section`, `kr_roll = kr_s = 2500.0`, Floor-2 Con Edison cutout, X-brace diaphragm ties, exact trapezoidal `[0.5, 1, ..., 1, 0.5] / (len - 1)` slab load weights, `dt`-invariant `storey_impact` `alpha` penalty scaling, lower-floor Fl 2–5/7 heavy girders + `A2001`, and `dt_min = 1.0e-4 s` for `east_subdiv=4`).
- **Verification checks (`phase3/verify_model.py`, `phase3/verify_benchmark.py`, `pytest -q`):**
  - `pytest -q`: **`68 passed in 56.00 s`**.
  - CalculiX 2.20 3D benchmark (`phase3/verify_benchmark.py` -> `results/phase3/verification.md`): **`4.08 %`** Floor 1 peak drop diff (`2.9371 / 2.9254 in.` vs. `2.8107 in.`, `<= 10 %` **PASS**), Roof `4.07 %`, energy err `0.03–0.05 %`.
  - Full 47-storey model (`results/phase3/model_summary.{md,json}`): `24,636` nodes (`147,816` DOFs), `16,855` beams, `dt = 0.000170 s` (`0.089 %` added mass), `KE/IE = 0.000 %`, roof `max|v_z| = 0.0040 in./s`, Fl 8 load `174,294.7 kip` (`+0.09 %` vs `174,136`), Col 79 `7,654.2 kip` (`+1.7 %` vs `7,525`), `T_v1 = 0.6684 s` (`t_r = 0.06684 s`), **3.0 s untriggered hold PASS** (`0` retired, `0` detached, `0` broken, `0.0522 in.` max drop, `0.000 %` err).
- **Complete 50 / 50 Matrix Results (`phase3/run_matrix.py` -> `results/phase3/matrix_summary.{md,json}`, `results/phase3/runs/*.json`):**
  - **Outcomes:** **`50 / 50` `TOTAL`** (`0` `LOCAL`, `0` `PARTIAL`, `0` `INCOMPLETE`); raw §3 verdict **`SUFFICIENT`**; formal §8 gated status **`WITHHELD (Section 8 check failed)`** without waiver.
  - **Energy balance:** `50 / 50` PASS (`0.04 % – 0.32 %`, max `0.324 %` in `RC_T2_conn125`, gate `< 5.0 %`).
  - **Pilot triggers:** `D0` (`G1=1.37, G2=2.43, G3=2.39 (76), G4=9.93, G5=4.02 s`, `E-tilt=17.72 in.`, err `0.10 %`); `RC` (`G1=0.07, G2=2.60, G3=2.37 (76), G4=8.62, G5=3.97 s`, `E-tilt=77.88 in.`, err `0.09 %`); `RU` (`G1=0.07, G2=1.42, G3=1.51 (76), G4=3.58, G5=2.87 s`, `E-tilt=5.40 in.`, err `0.22 %`); `RU_debris` (`G1=0.07, G2=1.41, G3=1.51 (76), G4=3.72, G5=2.80 s`, `E-tilt=1.14 in.`, err `0.10 %`).
  - **Removal sweep (`R1`–`R9`):** Minimum Col 79 removal length for `TOTAL` = **`1` storey** (`R1` Fl 13–14: `TOTAL` at `G2=2.58, G3=2.72 (76), G4=8.03, G5=3.89 s`, err `0.10 %`).
  - **Parameter sweeps & bounds (`T1`–`T9`, combined):** `D0_T1_ll0` (`G1=10.63 s` -> `TOTAL`), `D0_T3_splice150` (`G1=18.25 s` -> `TOTAL`), `D0_T7_bowL2000` (`G1=19.71 s` -> `TOTAL`), and `D0_comb_arrest` (`G3=15.28, G1=15.85, G2=16.69, G5=18.74, G4=22.22 s`, `E-tilt=98.30 in.`, err `0.22 %` -> `TOTAL`); `D0_comb_collapse` (`G1=1.09, G4=4.57, G5=3.48 s`, err `0.08 %` -> `TOTAL`).
  - **Section 8 check disclosure:** `repeatability_D0` (`PASS`), `tr_sensitivity_RC` (`PASS`), `energy_*` (`50/50 PASS`), `mesh4_D0` (`FAIL`: `TOTAL`, col `76`, `8/10` pass overall across both `mesh4`, `G4` `10.98` vs `9.93 s`, `+63 ms` past `10 %` tol), `mesh4_RC` (`FAIL`: `TOTAL`, col `76`, `G2` `1.99` vs `2.60 s`, `101 ms` past `0.50 s` tol — comparable to `RC_tr_double` `G2=1.99 s` chaotic fracture timing variation).
  - **Observational (§7):** `G2 < G5` in `50 / 50` runs; peak `2.25 s` north-roofline accel `0.918 g` in `D0` (median `0.940 g`, `0.786–1.025 g`); `G2` to `1 in.` north onset `-0.284 s` in `D0` (`1.59 s` from `G2` to full-storey `G5`).
- **Deliverables (`results/phase3/report.md`, `phase3/export_viewer.py`, `reports/forensic/`):**
  - Wrote full Phase 3 forensic report in `results/phase3/report.md`.
  - Exported `reports/forensic/viewer/phase3_data/phase3_bundle.js` (`1,818.8 KB`, `12` traces, `4` 3D runs) and `reports/forensic/viewer/phase3_viewer.js` (`node --check` PASS), integrated into `reports/forensic/index.html` (`WTC 7 (Ph 3)` tab + dynamic 50-run table + Three.js viewer).

### 2026-12-09: Post-Hoc Exploratory `1,000 °C` Floor 13 Shell Stress Tests

- **Scope & Separation:** Two exploratory half-rate (`rate=0.5`) baseline runs on the drawn Floor 13 geometry (with Column 79 side cover plates) ramped beam temperature from `20 °C` to `1,000 °C` (`831.4 °C` girder) plus `1.4 s` hold into `results/phase1/shell/exploratory/` (keeping the pre-registered `results/phase1/shell/runs/` matrix and SHA-256 locks untouched):
  - **`baseline_peak1000_r0.5`** (`NIST` steel curve, `threads=2`, `19,870.8 s` / `5.52 h`, `1,472,788` cycles, **`complete`**): `first_stud = 100.9 °C`, `E3 = 135.2 °C`, `g79_seat_bolts = 146.8 °C`, `E1 = 154.0 °C`, `first_fin_bolt = 596.8 °C`, `E5_girder_buckled = 659.1 °C` (`549.2 °C` girder), `Q12_west_plate_bearing = 663.0 °C`, `all_studs = 668.3 °C`, `E2r_rocking_79 = 951.8 °C` (`791.5 °C` girder, max twist `34.78°`), `Q12_west_plate_end_bearing = 975.9 °C`. Side plate catches westward travel at `4.04 in.` (`4.01 in.` at end, `ax79 = -0.65 in.`, `dz79 = +0.90 in.`); **no walk-off or drop through `1,000 °C` and hold** (girder stays inside NIST's `20–850 °C` table).
  - **`baseline_EC3_peak1000_r0.5`** (`EC3` / EN 1993-1-2 steel curve, `threads=2`, `15,869.3 s` / `4.41 h`, `1,083,981` cycles, **`diverged`** at `t = 5.570 s`, `T_beam = 884.2 °C` / `T_girder = 735.5 °C`): `first_stud = 111.1 °C`, `E3 = 145.3 °C`, `g79_seat_bolts = 159.8 °C`, `E1 = 170.5 °C`, `E4_beam_buckled = 594.4 °C` (max beam sag `31.07 in.`), `first_fin_bolt = 638.9 °C`, `Q12_west_plate_bearing = 720.5 °C`, `E5_girder_buckled = 786.6 °C` (`654.8 °C` girder), `Q12_west_plate_end_bearing = 822.3 °C`, `E2r_rocking_79 = 825.2 °C` (`686.7 °C` girder, `87.05°` max roll), **`E2_walkoff_79` at `881.3 °C`** (`733.1 °C` girder) via **axial pull-back** (`ax79 = +5.61 in.` -> `+6.73 in.` max; `lat79` blocked at `1.81 in.` max), dropping `dz79 = -0.98 in.` right before numerical contact stop.
- **Published (`scripts/export_viewer.py`):** Exported `baseline_peak1000_r0.5` (`22` frames, `1.7 MB`) and `baseline_EC3_peak1000_r0.5` (`19` frames, `1.8 MB`) to `reports/forensic/viewer/data/`, and updated `reports/forensic/index.html` (`Overview`, `#card-4b`, and Technical Report `§6.1`) and `README.md`.
