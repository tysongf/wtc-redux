# Gate #3 Verification: Heat Transfer (`< 1 %` RMS) & `NCSTAR 1-6C` Thermal Creep

| Benchmark | Result | Criterion | Status |
|---|---:|---|---|
| Closed-form insulated SFRM ODE (`dt=1 s`) | `0.000000 %` RMS | `< 1.0 %` RMS | PASS |
| Bare radiation+convection ODE (`1 s` vs `0.01 s`) | `0.001384 %` RMS | `< 1.0 %` RMS | PASS |
| Stripped truss (`Hp/A=225`, `1000 C`) to `600 C` | `2.00 min` | `< 15 min` | PASS |
| Intact `2.2-in. BS_II` truss (`60m 1000 C` / travelling fire) | `428.4 C` / `319.6 C` | `< 450 C` / `< 350 C` | PASS |
| `NCSTAR 1-6C` Eq. 7 creep (`350 C` / `600 C, 15 ksi, 30m`) | `0.0` / `16.050 %` (exact `16.050 %`) | `< 2 %` vs Eq. 7 | PASS |
