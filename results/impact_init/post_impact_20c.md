# Part B Gate 1: Post-Impact `20 °C` Diagonal-Gash Survival (`WTC 1` & `WTC 2`)

Built with `build_initiation_tower()`: `compact_boxes=True` (`NCSTAR 1-6C §6.3`), true `52-in.` spandrel `Mp` with Timoshenko+panel shear-equivalent `E_spand`, intact-floor composite slab diaphragm bracing (`2.0 in²` `TR50`), `72-in.` diagonal swath floor-deletion mask, and degree-0 cavity orphan cleanup.

| Run ID | Ramp (s) | Outcome | Roof Drop | Final `|v_z|` | Roof Tilt (`E`, `S`) | `KE/IE` | Max Energy Err | Max DCR (`Perim`, `Core`) | Splices / Seats | Cavity Mass |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `W1_diag_20C_Low` | `0.72` | **STANDS** | `0.66 in.` (`0.055 ft`) | `2.25 in./s` | `-0.00°`, `-0.01°` | `0.331 %` | `0.061 %` | `0.742`, `0.555` | `26` / `72` | `0.235 %` |
| `W1_diag_20C_Baseline` | `0.70` | **STANDS** | `0.71 in.` (`0.059 ft`) | `2.71 in./s` | `-0.00°`, `-0.01°` | `0.441 %` | `0.350 %` | `0.717`, `0.567` | `37` / `72` | `0.235 %` |
| `W1_diag_20C_High` | `0.65` | **STANDS** | `0.83 in.` (`0.069 ft`) | `1.59 in./s` | `+0.00°`, `-0.01°` | `0.728 %` | `0.172 %` | `0.686`, `0.700` | `30` / `70` | `0.211 %` |
| `W2_diag_20C_Low` | `0.64` | **STANDS** | `0.47 in.` (`0.039 ft`) | `0.13 in./s` | `+0.02°`, `+0.03°` | `1.081 %` | `0.009 %` | `0.648`, `0.672` | `19` / `123` | `0.322 %` |
| `W2_diag_20C_Baseline` | `0.60` | **STANDS** | `0.48 in.` (`0.040 ft`) | `0.01 in./s` | `+0.02°`, `+0.02°` | `0.303 %` | `0.015 %` | `0.651`, `0.588` | `17` / `118` | `0.362 %` |
| `W2_diag_20C_High` | `0.58` | **LOCAL_FAILURE_ARREST** | `0.51 in.` (`0.042 ft`) | `0.24 in./s` | `+0.01°`, `+0.02°` | `2.105 %` | `0.018 %` | `0.646`, `0.606` | `23` / `165` | `0.410 %` |

## Incremental Wall Shortening at Entry/Impact Floors (`in.`, positive downward)

- **`W1_diag_20C_Low`:** {'130': 6.177, '230': 0.001, '330': 0.005, '430': 0.008}
- **`W1_diag_20C_Baseline`:** {'130': 6.413, '230': 0.031, '330': 0.033, '430': 0.06}
- **`W1_diag_20C_High`:** {'130': 7.571, '230': 0.043, '330': -0.036, '430': 0.029}
- **`W2_diag_20C_Low`:** {'130': 0.135, '230': -0.063, '330': 0.007, '430': 3.362}
- **`W2_diag_20C_Baseline`:** {'130': 0.156, '230': -0.005, '330': 0.124, '430': 3.024}
- **`W2_diag_20C_High`:** {'130': 0.18, '230': 0.011, '330': 0.21, '430': 2.987}
