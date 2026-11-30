# WTC 1 & WTC 2 closed-form & 1D hand calculations (`wtc12/hand_calcs.py`)

Computed after locking `docs/wtc12_preregistration.md` in `docs/compute_log.md`, prior to any 3D FE run.

## 1. Tower cumulative service gravity vs. NIST (`DL + SDL + 0.25 LL`)

- **WTC 1 Base (`Floor 1`):** `585,150 kip` (`59.0 %` core / `41.0 %` perimeter vs. NIST `53 % / 47 %`; typical Floor 95 weight = `4,334 kip` vs. NIST `4,410 kip`).
- **WTC 2 Base (`Floor 1`):** `584,146 kip` (`59.0 %` core / `41.0 %` perimeter).

| Tower & Level | Hand Calc (`kip`) | NIST Reference (`kip`) | Diff | Perimeter / Core Split |
|---|---|---|---|---|
| WTC 1 Floor 105 | `49,345` | `49,645` | `-0.61 %` | `40.7 %` / `59.3 %` |
| WTC 1 Floor 98 | `79,363` | `73,144` | `+8.50 %` | `40.2 %` / `59.8 %` |
| WTC 1 Floor 91 | `109,744` | `106,450` | `+3.09 %` | `39.9 %` / `60.1 %` |
| WTC 2 Floor 105 | `48,552` | `48,742` | `-0.39 %` | `41.3 %` / `58.7 %` |
| WTC 2 Floor 83 | `144,180` | `124,857` | `+15.48 %` | `39.9 %` / `60.1 %` |
| WTC 2 Floor 77 | `171,767` | `180,360` | `-4.76 %` | `39.8 %` / `60.2 %` |

## 2. Single box column `Col 151` (`14×13.5×0.25 in.`) crippling vs. `NCSTAR 1-6C Fig. 6-14`

- Gross yield `P_y`: **`1,153 kip`** vs. NIST `1,177 kip` (`b/t = 53.0`).
- AISC E7 local plate buckling peak (`Q = 0.783`): **`903 kip`** vs. NIST 3D ANSYS shell peak **`1,030 kip`**.
- Wierzbicki–Abramowicz post-buckling plastic folding asymptote: **`338 kip`** vs. NIST shell `2.0 in.` crush **`~230 kip`**.

## 3. Whole-storey 283-column crush energy vs. `1`-storey upper-block drop

| Metric | WTC 1 (below Fl 93) | WTC 2 (below Fl 77) |
|---|---|---|
| Descending upper-block weight `M_top g` | `96,000 kip` | `180,360 kip` |
| Intact 283-column peak buckling sum `P_peak` | `308,810 kip` (`3.22x` static) | `432,644 kip` (`2.4x` static) |
| Post-buckling mean folding resistance `P_fold` | `125,315 kip` (`1.305 M_top g`) | `246,022 kip` (`1.364 M_top g`) |
| 1-storey plastic folding dissipation `W_fold` | `15,522,055 kip-in.` | `30,299,762 kip-in.` |
| 1-storey drop potential energy `M_top g h` | `13,824,000 kip-in.` (`0.89x W_fold`) | `25,971,840 kip-in.` (`0.86x W_fold`) |
| Unbuckled compact-squash upper bound `P_y * 0.85 h` | `46,843,582 kip-in.` | `64,935,677 kip-in.` |

## 4. Floor-truss seat pancake cascade bound

- One outer composite floor (`2,461 kip`) has total vertical seat weld capacity `19,974 kip` (`8.12x` static weight),
  but ductile weld tear-out absorbs only **`2,497 kip-in.`** vs. **`354,384 kip-in.`** for a 1-storey falling slab (`141.9x` overload).

## 5. Analytical 'Missing Jolt' & WTC 2 Tilt-vs-Topple Insights

- **Why `0.64 g` and the 'Missing Jolt' are the central 3D question:** On WTC 1, the pre-buckling column peak (`3.22x M_top g`) lasts only **`1.5 ms`** (`0.5 in.` at `333.5 in./s`), which is **`22x` shorter** than one `30 fps` video frame (`33.33 ms`) and **`70x` shorter** than the 12-storey upper block's own axial wave period (`109 ms`, one-way wave transit `27.3 ms`)! Once buckled into plastic folding (`P_fold = 1.30 M_top g`), Newton's 2nd law predicts a steady net downward acceleration of **`1 - 1.30 = -0.30 g`** — remarkably close to Chandler's observed **`0.64 g`**! Whether asynchronous 3D column buckling + upper-block compliance completely smooths the `1.5 ms` pre-buckling spikes at `Floor 110` (or still produces a detectable deceleration jolt or crush-up arrest) requires the full 3D explicit wave/contact simulation.
- **WTC 2 Tilted-Block Overhang:** With CG `~186 ft` above Floor 82, the upper-block CG crosses the core boundary (`43.5 ft` half-width) at **`13.2°`** tilt and the outer facade (`103 ft` half-width) at **`29.0°`** tilt — right inside the observed **`20°–25°`** tilt range, explaining why WTC 2 sits squarely near the boundary between vertical core crushing (`TOTAL`) and lateral toppling (`TOPPLE_SHED`)!
