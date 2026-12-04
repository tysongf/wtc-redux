# Part A: First-Principles Boeing 767-200ER Impact Damage Report (`WTC 1` & `WTC 2`)

Derived strictly from `767-200ER` mass, integral wing fuel distribution, trajectory brackets (`NCSTAR 1-2B` Tables 4-4, 7-4, 7-5, 9-2, 9-7, 9-10), and 283-column tower steel schedules without consulting NIST Case A/B/C/D.

## 1. Summary Table vs. Photographic Entry Observables & NIST Case B/D

| Case | Entry+Exit Perim Sev / Hvy (Total S+H) | Obs. Photo Entry Cut | Core Sev / Hvy / Mod (Total S+H) | NIST Final S+H (Case B/D) | Destroyed Floors | SFRM Core Stripped | Far-Wall Exits |
|---|---|---|---|---|---|---|---|
| `WTC1_Low` | `33` / `1` (**`34`**) | 35-37 (`NCSTAR 1`) / 40+3 (`1-6v2`) | `0` / `1` / `2` (**`1`**) | 6 + 3 = 9 (`Case B`) | Fl 92–98 (7) | `16/47` | FUSE_Z0_Y1@Fl91; FUSE_Z1_Y1@Fl91 |
| `WTC1_Baseline` | `33` / `0` (**`33`**) | 35-37 (`NCSTAR 1`) / 40+3 (`1-6v2`) | `1` / `0` / `3` (**`1`**) | 6 + 3 = 9 (`Case B`) | Fl 92–98 (7) | `18/47` | FUSE_Z0_Y1@Fl92; FUSE_Z1_Y1@Fl92 |
| `WTC1_High` | `32` / `2` (**`34`**) | 35-37 (`NCSTAR 1`) / 40+3 (`1-6v2`) | `3` / `1` / `4` (**`4`**) | 6 + 3 = 9 (`Case B`) | Fl 93–99 (7) | `20/47` | FUSE_Z0_Y1@Fl93; FUSE_Z1_Y1@Fl93 |
| `WTC2_Low` | `30` / `1` (**`31`**) | 33-34 (`NCSTAR 1`) / 34+4 (`1-6v2`) | `2` / `0` / `2` (**`2`**) | 10 + 1 = 11 (`Case D`) | Fl 78–85 (8) | `14/47` | FUSE_Z0_Y1@Fl78; FUSE_Z1_Y1@Fl78 |
| `WTC2_Baseline` | `30` / `1` (**`31`**) | 33-34 (`NCSTAR 1`) / 34+4 (`1-6v2`) | `2` / `1` / `3` (**`3`**) | 10 + 1 = 11 (`Case D`) | Fl 78–85 (8) | `14/47` | FUSE_Z0_Y1@Fl78; FUSE_Z1_Y1@Fl78 |
| `WTC2_High` | `30` / `2` (**`32`**) | 33-34 (`NCSTAR 1`) / 34+4 (`1-6v2`) | `2` / `2` / `3` (**`4`**) | 10 + 1 = 11 (`Case D`) | Fl 78–85 (8) | `16/47` | ENG_R_CORE@Fl80; FUSE_Z0_Y1@Fl79; FUSE_Z1_Y1@Fl79 |

## 2. Floor-by-Floor Diagonal Perimeter Slit & Severed/Heavy Core Columns (Baseline)

### WTC 1 (`Baseline`)
- **Floor-by-floor exterior cut:** Fl92:330..332(3), Fl94:133..144(11), Fl95:124..137(13), Fl96:121..132(11), Fl97:116..133(9), Fl98:115..133(3)
- **Core Severed (`1`):** `503`
- **Core Heavy (`0`):** `none`
- **SFRM-stripped core cols (`18/47`):** `1003, 1004, 503, 504, 505, 506, 603, 604, 605, 606, 703, 704, 705, 803, 804, 805, 903, 904`
- **Far-wall exits:** `[{'packet': 'FUSE_Z0_Y1', 'floor': 92, 'cols': ['330', '331', '332'], 'exit_v_mph': 130.2, 'x_in': -64.9, 'y_in': -1240.5}, {'packet': 'FUSE_Z1_Y1', 'floor': 92, 'cols': ['330', '331', '332'], 'exit_v_mph': 115.1, 'x_in': -49.6, 'y_in': -1240.5}]`

### WTC 2 (`Baseline`)
- **Floor-by-floor exterior cut:** Fl78:251..435(8), Fl79:424..432(9), Fl80:421..426(6), Fl81:414..425(10), Fl82:412..426(8), Fl83:409..426(6)
- **Core Severed (`2`):** `1002, 1003`
- **Core Heavy (`1`):** `902`
- **SFRM-stripped core cols (`14/47`):** `1001, 1002, 1003, 1004, 1005, 1007, 801, 802, 803, 901, 902, 903, 904, 905`
- **Far-wall exits:** `[{'packet': 'FUSE_Z0_Y1', 'floor': 78, 'cols': ['252', '253', '254'], 'exit_v_mph': 108.4, 'x_in': 929.4, 'y_in': 1240.3}, {'packet': 'FUSE_Z1_Y1', 'floor': 78, 'cols': ['251', '252', '253'], 'exit_v_mph': 94.3, 'x_in': 906.6, 'y_in': 1240.3}]`

- **WTC 1 Blind Overlap vs. NIST `W1_nist` core columns:** `1/9` overlapping IDs (`503`), our total=`1` vs NIST=`9`.
- **WTC 2 Blind Overlap vs. NIST `W2_nist` core columns:** `2/11` overlapping IDs (`1002, 1003`), our total=`3` vs NIST=`11`.
