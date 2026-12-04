# Component Ballistic Verification (`penetration_physics.py` vs. `wtc7.xfe` 3D FEM)

| Component Benchmark | Analytical Outcome (`d_frac`, `v_res`) | `wtc7.xfe` 3D Outcome (`eps_max`, `v_res`) | Agreement |
|---|---|---|---|
| `WTC1_InboardWingFuel_vs_Col130_443mph` | `SEVERED` (`d=2.74`, `387.5 mph`) | `SEVERED` (`eps=0.1577`, `363.9 mph`) | MATCH |
| `WTC1_DryWingtip_vs_Col108_443mph` | `INTACT` (`d=0.05`, `241.4 mph`) | `INTACT` (`eps=0.0`, `-2.8 mph`) | MATCH |
| `WTC1_EngineCore_vs_Core504_W14_360mph` | `SEVERED` (`d=3.00`, `307.2 mph`) | `SEVERED` (`eps=0.3482`, `276.3 mph`) | MATCH |
| `WTC2_EngineCore_vs_Core1001_Box_440mph` | `SEVERED` (`d=1.47`, `297.5 mph`) | `SEVERED` (`eps=0.1407`, `201.2 mph`) | MATCH |
