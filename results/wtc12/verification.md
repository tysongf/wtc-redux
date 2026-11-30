# WTC 1 & 2 Step 4 Solver Verification (`Col 151` Box Crippling & Contact)

## 1. Thin-Walled Box-Column Axial Crippling (`Col 151`: `14 × 13.5 in.`, `tf = 0.375"`, `tw = 0.25"`, `P65`)

| Model / Reference | Peak Load (kip) | Force at `2.0 in.` (kip) | `0–2.0 in.` Crush Energy (kip·in) | Energy Balance Error |
|---|---:|---:|---:|---:|
| NIST `NCSTAR 1-6C Fig. 6-14` (3D ANSYS Shell) | `1030.0` | `230.0` | `929.8` | — |
| `wtc7.xfe` 3D BLT Shell (`432` J2 quads, `w0 = b/150`) | `1059.3` | `395.6` | `975.8` | `2.2802e-04` |
| `wtc7.xfe` `box_beam_section` (`2 el/storey`, `s_fold = 1.0`) | `966.0` | `487.3` | `878.8` | `1.2550e-03` |
| Sweep `P2` low (`s_fold = 0.75`) | `961.5` | `421.8` | `755.3` | `1.0198e-03` |
| Sweep `P2` high (`s_fold = 1.25`) | `972.5` | `554.2` | `1000.6` | `1.4257e-03` |
| Sweep `P2` compact squash upper bound (`compact = True`) | `1234.0` | `1234.0` | `2162.2` | `2.0073e-03` |

- **Beam vs. `wtc7.xfe` 3D Shell:** Peak diff = **`-8.81 %`** (limit `±10 %`); `0–2 in.` crush energy diff = **`-9.94 %`** (limit `±15 %`).
- **Beam vs. NIST `Fig. 6-14`:** Peak diff = **`-6.21 %`** (limit `±10 %`); `0–2 in.` crush energy diff = **`-5.49 %`** (limit `±15 %`).
- **Pre-registration §3.1 gate:** **`PASS`**.
