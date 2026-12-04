# WTC 1 & WTC 2 110-Storey 3D Model Verification (`Step 5`)

## 1. Assembly, Courant Stability & Static Gravity Settle (`t = 2.20 s`)

| Metric | WTC 1 (North Tower) | WTC 2 (South Tower) | Pre-Registered Gate |
|---|---:|---:|---|
| 6-DOF Nodes / DOFs | `65,636` / `393,816` | `65,540` / `393,240` | 283 explicit cols, 110 storeys |
| 3D Fibre Beam-Columns | `104,836` | `104,836` | `2 el/storey` + spandrels + trusses + Hat Truss |
| Breakable Seats / Splices | `1,872` / `1,221` | `1,872` / `1,125` | Coupled 6-DOF `kind=1` & `kind=3` |
| Stable Time Step `dt` | `0.221 ms` | `0.221 ms` | Explicit central difference |
| Mass Scaling (`added_mass`) | `1.846 %` | `1.838 %` | Physical mass preserved |
| Settle `KE / IE` | `0.0018 %` | `0.0005 %` | `< 1.0 %` |
| Roof `max |v_z|` | `0.0232 in./s` | `0.0277 in./s` | `< 0.10 in./s` |
| Detached Joints at `1.0g` | `0` | `0` | `0` |
| Energy Balance Error | `0.0001 %` | `0.0001 %` | `< 5.0 %` |
| Mode 1 Sway Period `T_1` | `10.61 s` (`-6.9%`) | `10.54 s` (`-7.5%`) | `11.4 s ± 15 %` (`NCSTAR 1-2A`) |
| Mode 2 Sway Period `T_2` | `9.59 s` (`-10.4%`) | `9.53 s` (`-10.9%`) | `10.7 s ± 15 %` (`NCSTAR 1-2A`) |
| Base Total Reaction (`Fl 1`) | `526,002.8 kip` (`50.7%` core) | `525,002.7 kip` (`50.8%` core) | `> 500,000 kip` (`~53-59%` core) |
| Settle Wall Time | `78.8 s` | `84.11 s` | Saved to `.npz` checkpoint |

## 2. Cumulative Column Gravity vs. NIST Reference Tables

| Tower | Floor | Reference Source | Model (kip) | Reference (kip) | Diff (%) | Perim / Core (%) |
|---|---:|---|---:|---:|---:|---:|
| WTC1 | 105 | NCSTAR 1-6v2 Fl 105 | `48,241.9` | `49,645.0` | `-2.83 %` | `68.9 / 31.1` |
| WTC1 | 98 | NCSTAR 1-6v2 Table 8-2 Fl 98 | `74,540.5` | `73,144.0` | `+1.91 %` | `60.2 / 39.8` |
| WTC1 | 91 | NCSTAR 1-6v2 Fl 91 truncation | `101,189.2` | `106,450.0` | `-4.94 %` | `54.6 / 45.4` |
| WTC1 | 89 | NCSTAR 1-6C Table 4-4/4-6 Fl 89 base | `108,867.2` | `106,450.0` | `+2.27 %` | `53.5 / 46.5` |
| WTC2 | 105 | NCSTAR 1-6v2 Fl 105 | `47,441.7` | `48,742.0` | `-2.67 %` | `68.7 / 31.4` |
| WTC2 | 83 | NCSTAR 1-6v2 Table 8-5 Fl 83 | `131,351.3` | `124,857.0` | `+5.20 %` | `55.3 / 44.7` |
| WTC2 | 77 | Above MER 75-76 (Fl 77) | `155,798.6` | `159,500.0` | `-2.32 %` | `52.8 / 47.2` |
| WTC2 | 73 | NCSTAR 1-6C Table 4-5 base (below MER 75-76, Fl 73) | `187,503.6` | `180,360.0` | `+3.96 %` | `50.8 / 49.2` |
