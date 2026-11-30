# WTC 1 & WTC 2: Primary NIST Structural & Impact Fact Sheet

Compiled 2026-11-29 from the archived NIST NCSTAR volumes in `sources/nist/` (`ncstar1.pdf`, `ncstar1-1.pdf`, `ncstar1-1av1.pdf`, `ncstar1-2a.pdf`, `ncstar1-2bv1.pdf`, `ncstar1-2bv2.pdf`, `ncstar1-3a.pdf`, `ncstar1-3d.pdf`, `ncstar1-6v1.pdf`, `ncstar1-6v2.pdf`, `ncstar1-6c.pdf`) verified against `sources/SHA256SUMS`. Every value cites `(Report, Section/Table/Figure, printed page / 1-indexed PDF page)`.

---

## 1. Plan & Elevation Geometry

### 1.1 Exterior Framed-Tube Footprint & 236 Load-Bearing Columns
- **Exterior Column Reference Line (ECRL):** Exact square **`207 ft 2 in. × 207 ft 2 in.`** (`2,486 in. × 2,486 in.`) (`ncstar1-1`, §2.2.1 p. 8 / PDF 70; `ncstar1-3a`, §2.1 p. 5 / PDF 31). Outer architectural width ~`210 ft` (`ncstar1`, §1.2.2 p. 5 / PDF 55).
- **Face Spacing & Corner Chamfers (Floors 9–107):** `59` continuous box columns per face spaced at **`3 ft 4 in.` (`40.0 in.`)** on center (`58 × 40 = 2,320 in.`), plus **`6 ft 11 in.` (`83.0 in.`)** from `x01` and `x59` to the orthogonal ECRL corner intersections (`83 + 2,320 + 83 = 2,486 in.`) (`ncstar1-1`, Fig. 2-3 p. 19 / PDF 81).
- **Exact Column Count (`236` vs. `240`):**
  - **`236` continuous gravity/wind perimeter columns:** `101..159`, `201..259`, `301..359`, `401..459` (`4 × 59 = 236`), numbered clockwise in plan (`ncstar1`, §1.2.2 p. 6 / PDF 56). Odd-numbered columns support paired floor trusses; even-numbered columns receive diagonal strap anchors (`ncstar1-6c`, §6.2 p. 158 / PDF 206).
  - **`+4` intermittent non-gravity beveled-corner box members (`100, 200, 300, 400`):** Present only on alternate storeys for panel hoisting; carry zero gravity load (`ncstar1-1`, §2.2.2 p. 10 / PDF 72; `ncstar1-2a`, §3.2.6 p. 41 / PDF 73).
- **Lobby "Trident" Trees (Floors 1–9):** Below `EL. 414 ft` (`Floor 9`), every 3 adjacent `40-in.` columns merge into 1 heavy base column at **`10 ft 0 in.` (`120 in.`)** spacing (`19` base columns per face) (`ncstar1-1`, §2.2.2 p. 10 / PDF 72 & Fig. 2-3 p. 19 / PDF 81).

### 1.2 Core Grid (`47` Columns) & `90°` Rotation Between WTC 1 and WTC 2
- **Core Dimensions & Floor Areas:** Rectangular core **`137 ft 0 in. × 87 ft 0 in.`** (`1,644 in. × 1,044 in.`) centered in the `2,486 in.` square, leaving **`60 ft 1 in.` (`721 in.`)** long-span office zones and **`35 ft 1 in.` (`421 in.`)** short-span office zones (`ncstar1`, Fig. 1-3 p. 7 / PDF 57; `ncstar1-3a`, §2.1 p. 5 / PDF 31). Modeled net slab areas per storey: Core = **`8,694 ft²`**, Outer Truss Floor = **`31,257 ft²`**, Total = **`39,951 ft²`** (`ncstar1-2bv1`, Table 3-1 p. 53 / PDF 151).
- **47 Core Column IDs:** Six rows along the `1,644 in.` long axis: `501..508` (8), `601..608` (8), `701..708` (8), `801..807` (7), `901..908` (8), `1001..1008` (8) = **`47` columns** (`ncstar1-1`, Fig. 2-12 p. 27 / PDF 89).
  - Symmetric long-axis bay spacings (`01..08`): `[0, 220, 460, 700, 944, 1184, 1424, 1644] in.` (`804` centered at `822 in.`) (`ncstar1`, Fig. 1-3 p. 7 / PDF 57).
  - Symmetric short-axis row spacings (`1000, 900, 800, 700, 600, 500`): `[0, 140, 380, 664, 904, 1044] in.` (`ncstar1`, Fig. 1-3 p. 7 / PDF 57).
- **Tower Orientation (`WTC 2` = `90°` CCW rotation of `WTC 1`, `ncstar1`, Fig. 1-3 p. 7 / PDF 57):**
  - **WTC 1 (North Tower):** Core long axis (`137 ft`) runs **East–West**; `60 ft` long-span trusses on **North (`101..159`)** & **South (`301..359`)**; `35 ft` short-span trusses on **East (`201..259`)** & **West (`401..459`)**; Core corners: `501`=NW, `508`=NE, `1001`=SW, `1008`=SE.
  - **WTC 2 (South Tower):** Core long axis (`137 ft`) runs **North–South**; `60 ft` long-span trusses on **East (`301..359`)** & **West (`101..159`)**; `35 ft` short-span trusses on **North (`201..259`)** & **South (`401..459`)**; Core corners: `508`=NW, `1008`=NE, `501`=SW, `1001`=SE.

### 1.3 110-Storey Elevation Closure (`ncstar1-1`, Fig. 2-2 p. 18 / PDF 80 & `ncstar1-2a`, Table G-1 PDF 223)
- **Floor 1 (Concourse datum):** `EL. 310 ft 0 in.` (`z = 0.0 in.`).
- **WTC 1 Storey Heights (`z = 0` to `1,368 ft 0 in.` = `16,416.0 in.`):**
  - `Fl 1→2` (Plaza): `22'-0"`; `Fl 2→7` (Lobby atrium, core slabs `3..6`): `54'-0"`; `Fl 7→8, 8→9` (MER): `2 @ 14'-0"` → `Fl 9` at `+104'-0"`;
  - `Fl 9→40`: `31 @ 12'-0" = 372'-0"` (`+476'-0"`);
  - `Fl 40→45` (MER `41–42` & Skylobby `44`): `5 @ 14'-0" = 70'-0"` (`+546'-0"`);
  - `Fl 45→67`: `22 @ 12'-0" = 264'-0"` (`+810'-0"`); `Fl 67→68`: `16'-0"` (`+826'-0"`); `Fl 68→74`: `6 @ 12'-0" = 72'-0"` (`+898'-0"`);
  - `Fl 74→77` (MER `75–76`): `3 @ 14'-0" = 42'-0"` (`+940'-0"`); `Fl 77→78`: `12'-0"`; `Fl 78→79`: `14'-0"` (`+966'-0"`);
  - `Fl 79→106`: `27 @ 12'-0" = 324'-0"` (`+1,290'-0"`);
  - `Fl 106→107`: `14'-4"`; `Fl 107→110` (Hat Truss / MER `108–109`): `42'-8"` (`+1,347'-0"`); `Fl 110→Roof (111)`: `21'-0"` → **`+1,368'-0"` (`0.0 in.` closure error)**.
- **WTC 2 Roof Height:** **`1,362'-0"` (`16,344.0 in.`)** (`Fl 67→68 = 12'-0"` instead of `16'-0"`, and top penthouse/MER band `2'-0"` shorter, `ncstar1-1`, §2.2.1 p. 7 / PDF 69).

---

## 2. Structural Members, Splices, Materials & Capacities

### 2.1 Perimeter Box Columns, `52-in.` Spandrels & Staggered Bolted Splices
- **Perimeter Box Dimensions (Floors 9–107):** `14.0 in.` outer web × `13.5 in.` side flanges (`11.0 in.` inner web at windows; `52 in.` continuous spandrel plate at floor bands). Plate thicknesses taper from `~2.5–3.0 in.` in lower trees down to **`0.25 in.`** in upper storeys (`0.25–0.5625 in.` on Floors 91–99, `ncstar1-6c`, Table 6-1a p. 160 / PDF 208). Spandrel thickness tapers from `1.375 in.` at lower/MER levels to `0.4375 in.` (Fl 79–82) and `0.375 in.` (Fl 91–99). Spandrel zones add `~25 %` effective axial column stiffness (`1.25×` multiplier in `ncstar1-2a`, §3.2.6 p. 40 / PDF 72).
- **Staggered 3-Column × 3-Storey Panel Splices:** Only `1/3` of perimeter columns splice at any typical floor (`36 in.` above slab), except at MERs (`Floors 7, 41, 75, 108`) where splices are both welded and bolted (`ncstar1-1`, §2.2.2 p. 10 / PDF 72).
  - Upper column butt-plate splices: `1.375–1.875 in.` end plates (`Fy = 50 ksi`) with **four `7/8 in.` or `1 in.` `ASTM A325` bolts** (tested `7/8 in. A325` ultimate tension = **`67.7 kip`/bolt** = **`~271 kip`/splice** at `20 °C`, `ncstar1-3d`, p. 71 / PDF 105; `ncstar1-6c`, Table 6-1b p. 160 / PDF 208). Lower stories use **six `A325` or `A490` bolts**.
- **Thin-Walled Box-Column Local Plate Buckling (`ncstar1-6c`, §6.5.3, Figs. 6-13..6-17, pp. 168–171 / PDF 216–219):**
  - `Col 151` (`14 × 13.5 in.`, `0.25–0.3125 in.` plates, `Py = 1,177 kip` at `20 °C`): 1-storey ANSYS shell model locally buckles Plates 2 & 3 at **`1,030 kip`** (`u = 0.35 in.`) and softens steeply via mid-height plastic plate folding to **`~600 kip` at `0.75 in.`**, **`~380 kip` at `1.1 in.`**, and **`~230 kip` (`0.20 Py`) at `2.0 in.`** axial crush (`Fig. 6-14`).

### 2.2 Core Columns & Outrigger Hat Truss (Floors 107–110)
- **47 Core Columns (`ncstar1-1`, Fig. 2-12 p. 27 / PDF 89; `ncstar1-3a`, Table 2-2 p. 14 / PDF 40):** Heavy 4-plate welded boxes (`12×52 in.`, `22×22 in.`, plates up to `4–7 in.`) in lower/middle stories (`Fy = 36` & `42 ksi`), transitioning at column-specific 3-storey splices (`Fig. 2-12`) to rolled `W14×730..W14×43` wide-flange shapes (`Fy = 36, 42, 45, 50 ksi`). Core splices occur every 3 storeys (`36 in.` above slab) with milled compression bearing and light splice plates (`ncstar1-2a`, §3.2.3 p. 35 / PDF 67).
- **Outrigger Hat Truss (`Floors 107–Roof`, `ncstar1-2a`, §3.2.8 p. 41 / PDF 73; `ncstar1-3a`, §2.1.4 p. 12 / PDF 38; `ncstar1-6v2`, Fig. 8-3 p. 233 / PDF 51):** 6 long-axis + 8 short-axis core truss lines (`W12/W14`) plus **16 perimeter outriggers (`A..P`, 4 per face)** connecting the core to the Floor 108 spandrel via `18×30 in.` (`60 ft` span) and `18×26 in.` (`35 ft` span) welded box diagonals (`Fy = 50 ksi`, mean `54 ksi`).

### 2.3 Steel Constitutive Properties (`ncstar1-3d`, Tables 3-13, 3-14, 6-2, 6-9; `ncstar1-6c`, Table 3-1 p. 15 / PDF 63)
- **12 Supplied Perimeter Grades (`36` to `100 ksi`):** Measured room-temperature static yield $\sigma_{y,\text{RT}}$ = `35.6, 53.1, 54.0, 60.8, 62.0, 69.6, 76.7, 82.5, 91.5, 104.8 ksi` (`Table 3-1`).
- **Core Grades (`36, 42, 45, 50 ksi`):** $\sigma_{y,\text{RT}}$ = `36.7–37.0 ksi` (`36 ksi` spec) and `42.6–53.8 ksi` (`42–50 ksi` spec by plate thickness/group).
- **Universal NIST Temperature Reduction Curves (`ncstar1-3d`, Table 6-2 PDF 170):** $E(T)$ drops `-13 %` at `400 °C` and `-35 %` at `700 °C`; $F_y(T)/F_{y,\text{RT}}$ drops `-20 %` at `400 °C`, `-46 %` at `550 °C`, and `-92 %` at `700 °C`.

### 2.4 Composite Floor Trusses & Seat Failure Capacities (`ncstar1-6c`, Tables 5-2..5-5, pp. 47–50 / PDF 95–98)
- **Paired `29-in.` Trusses (`6'-8"` spacing) + `4-in.` Lightweight Concrete Slab:**
  - **Exterior Truss Seat (`#1013..#1611`):** Walk-off travel = **`4.625 in.`** (`1.5 in.` compression gap); `20 °C` vertical weld fracture **`V_cap = 94–207 kip`** (`111–140 kip` typical; `26–41 kip` at `700 °C`); `20 °C` horizontal tension tear-out **`N_cap = 100–182 kip`** (`126 kip` typical gusset weld followed by `44 kip` bolt shear; `20–32 kip` at `700 °C`).
  - **Core Channel Seat (`#15..#226A`):** Walk-off travel = **`4.0 in.`** (`0.5 in.` compression gap); `20 °C` vertical fracture **`V_cap = 194–395 kip`** (`233 kip` typical; `39–78 kip` at `700 °C`); `20 °C` horizontal bolt shear **`N_cap = 44 kip`** (`21 kip` at `500 °C`, `4 kip` at `700 °C`).

---

## 3. Gravity Benchmarks, Natural Periods & Aircraft Impact Damage

### 3.1 Baseline Gravity & Modal Reference Values (`ncstar1-2a`, Tables 3-2..3-4; `ncstar1-6c`, Tables 4-4, 4-5; `ncstar1-6v2`, Tables 8-2..8-6)
- **Single-Storey Mass (`DL + SDL + 25 % LL`, incl. 1 storey of columns):** **`4,410 kip`** (`2,205 tons`/storey, `ncstar1-2bv1`, §3.2.4 p. 53 / PDF 151); structural floor reaction without exterior column self-weight = **`2,213 kip`** (`ncstar1-6v1`, Table 4-7 p. 92 / PDF 176).
- **Cumulative Tower Gravity Benchmarks (`DL + SDL + 25 % LL`):**
  - **WTC 1:** Floor 105 = **`49,645 kip`**; Floor 98 = **`73,144 kip`** (`53.5 %` perim / `46.5 %` core); Floor 91 = **`106,450 kip` (SAP2000) / `107,040 kip` (ANSYS)**.
  - **WTC 2:** Floor 105 = **`48,742 kip`**; Floor 83 = **`124,857 kip`** (`50.5 %` perim / `49.5 %` core); Floor 77 = **`180,360 kip` (SAP2000) / `180,250 kip` (ANSYS)**.
  - **Base (B6 / Floor 1):** **`> 500,000 kip` (`~580,000–620,000 kip` above plaza)**, split **`53 %` Core / `47 %` Exterior** (`ncstar1-2a`, §5.3.1 p. 87 / PDF 119).
- **Natural Periods (`CDL + SDL`, `ncstar1-2a`, Tables 3-2..3-4 pp. 44–46 / PDF 76–78):**
  - Mode 1 (short-core sway: N–S in WTC 1, E–W in WTC 2): **`11.4 s`** no $P$-$\Delta$, **`12.1 s`** with $P$-$\Delta$, **`11.4 s` [`10.2–12.3 s`]** wind-measured on WTC 1.
  - Mode 2 (long-core sway: E–W in WTC 1, N–S in WTC 2): **`10.7 s`** no $P$-$\Delta$, **`11.2–11.3 s`** with $P$-$\Delta$, **`10.6 s` [`9.5–11.0 s`]** wind-measured on WTC 1.
  - Mode 3 (torsion): **`5.2 s`** calculated, **`4.9 s`** measured.

### 3.2 Aircraft Impact Severed & Heavily Damaged Columns (`ncstar1-2bv2`, Tables 9-3, 9-5; `ncstar1-6v1`, Tables 5-1..5-4)
- **WTC 1 (Floors 93–98):**
  - **North Perimeter:** `Cols 112..151` (`~40–41` columns) severed across Floors `94–98`; **South Perimeter:** 1 panel (`Cols 329..331`) severed on Floors `94–96`.
  - **Core (`Case A` Base = 7 removed; `Case B` Final = 9 removed in ANSYS):**
    - `Case A`: Severed `504` (92–96), `604` (92–96), `706` (93–95); Heavy `503` (96), `505` (93–96), `506` (93–94), `704` (94).
    - `Case B`: Severed `503` (95–96), `504` (92–96), `505` (93–96), `604` (92–96), `704` (92–96), `706` (93–95); Heavy `506` (93–95), `805` (93–95), `904` (95–96).
  - **Floors Destroyed:** North office zone (`Cols 112–145`) + North `1/3` of core on Floors `94–97`.
- **WTC 2 (Floors 77–84):**
  - **South Perimeter:** `Cols 407..440` (`34` columns) severed across Floors `78–84`; **North Perimeter:** `Cols 253, 254, 257, 258` (`4` columns near NE corner) severed on Floors `80–82`.
  - **Core (`Case C` Base = 9 removed; `Case D` Final = 11 removed in ANSYS):**
    - `Case C`: Severed `901` (79–82), `903` (77–83), `1001` (77–83), `1002` (79–81), `1003` (80); Heavy `801` (79), `902` (79), `905` (79), `1004` (80).
    - `Case D`: Severed `701` (79–80), `801` (79–80), `802` (77–80), `803` (77–80), `901` (80–81), `903` (77–83), `1001` (77–83), `1002` (79–83), `1003` (79–83), `1004` (79–83); Heavy `702` (79); plus Floor 105 splice tension failures on `1001, 1002` (`701, 801, 901, 902, 1003` post-fire).
  - **Floors Destroyed / Disconnected:** South zone (`Cols 410–436`) + SE core on Floors `79–83`, plus East exterior floor seats (`Cols 310–342`) severed on Floor `83`.

### 3.3 Observed Collapse Initiation & Tilt (`ncstar1`, Tables 6-1, 6-2, 6-10, 6-11; `ncstar1-6v1`, Tables 6-1, 6-2)
- **WTC 1 (`101 min 52 s` post-impact):** South wall bowed inward `55 ± 6 in.` at Fl 97 (`10:22:59 a.m.`); collapse initiated at Floor 98 (`10:28:22 a.m.`), tilting **`>= 8°` South** (`0°` E–W) before descending vertically (`~12 s` main collapse; standing core spire fell `26–28 s` after initiation).
- **WTC 2 (`56 min 00 s` post-impact):** East wall bowed inward `20 ± 1 in.` at Fl 80 (`9:53:04 a.m.`); collapse initiated near Floor 81–82 (`9:58:59 a.m.`), tilting **`7°–8°` East** and **`3°–4°` South** initially, with East tilt growing to **`20°–25°`** (while South tilt stayed `3°–4°`) during vertical descent (`ncstar1-6v2`, Fig. 9-14 p. 307 / PDF 125).
- **Handoff Gap:** NIST terminated all `ncstar1-6` FE analyses at collapse initiation without modeling post-initiation crush-down, crush-up, lateral toppling, or roofline deceleration below the impact zone (`ncstar1`, §6.14.4 p. 146 / PDF 196).

