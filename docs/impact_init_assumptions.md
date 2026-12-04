# Impact Damage & Fire Collapse-Initiation Assumptions Ledger (`C1`–`C12`)

Generated from `wtc_impact/aircraft_data.py` under `docs/impact_init_preregistration.md`.

| ID | Input / Mechanism | Baseline Value | Units | Status | Bracket / Sweep | Source | Note |
|---|---|---|---|---|---|---|---|
| C1 | Boeing 767-200ER airframe envelope & mass breakdown | 159'-2" len, 156'-1" span, 283,600 lb (AA11) / 277,600 lb (UA175) | in., lb | report | Low/Base/High: ±5% wt | NCSTAR 1 p.21; NCSTAR 1-2Bv1 Tables 4-2..4-4 | Exact component sum across fuselage, wings, engines, gear, ULDs, seats, fuel |
| C2 | Integral wing fuel distribution | 66,100 lb (WTC1) / 62,000 lb (WTC2) in Rib 3-31 tanks, concentrated inboard of Rib 18 | lb, lb/ft^3 | report | ±5% weight | NCSTAR 1-2Bv1 §4.4, Fig. 4-34 | 48.3 lb/ft^3 Jet-A hydrodynamic ram pressure p_ram = 0.5 rho v^2 |
| C3 | Flight trajectory, orientation & roll brackets | WTC1: 443 mph, 10.6 deg dn, 180.3 deg yaw, 25 deg roll; WTC2: 546 mph, 6.0 deg dn, +13 deg yaw, 38 deg roll | mph, deg | report | Low/Base/High | NCSTAR 1-2Bv1 Tables 7-4, 7-5; 1-2Bv2 Tables 9-2, 9-7, 9-10 | Roll > 0 = left wing down; 52 in. upward cubic tip flex |
| C4 | Cowper-Symonds dynamic steel strengthening | p = 6.7824, log10(C) = -7.55 + 0.324*Fy - 0.00153*Fy^2; failure strain ~12% (plates) / 2% (weld) | 1/s, ksi | report | Tower eps ±10–20% | NCSTAR 1-2Bv1 §2.2.4 Eq. 5 & §5.2 | Matches high-rate 50/75/100 ksi NIST bar tests |
| C5 | Aluminum 2024-T3 / 7075-T6 & engine/gear properties | Fy = 47–76 ksi (Al); 110–135 ksi forged engine rotor & landing gear | ksi | report/lit | AC eps 75–125% | NCSTAR 1-2Bv1 §2.5 Figs. 2-33..2-36 & Table 4-1 | 94 in. PW4000/JT9D core = 8,200 lb dense + 1,850 lb cowling |
| C6 | Exterior wall cutting vs. dry-wingtip arrest | Rigid-plastic shear + membrane hinge rupture vs. wingtip crushing force | kip, kip*in | theory/FEM | Verified vs xfe | Verified against 3D wtc7.xfe panel & engine tests | Unfitted physics explains intact dry wingtips & panel severance |
| C7 | Floor slab, truss & office contents drag | 53 psf floor mass + 12.5 psf contents drag + 4-in. lightweight concrete crushing | psf, psi | report/theory | Contents 80–110% | NCSTAR 1-2Bv1 Table 3-1 & §2.6 | Computes destroyed floor polygons & SFRM debonding cone |
| C8 | Core column penetration (W14 vs. welded boxes) | Exact 47-col W14 / 4-plate welded box dimensions from `wtc12.data` | in., ksi | report | Bracketed | NCSTAR 1-1 Fig. 2-12; `wtc12/data.py` | Classifies Severed / Heavy (>=10" bow) / Moderate / Intact |
| C9 | Aircraft transit ramp duration (Part B Gate 1) | 0.70 s (WTC 1) / 0.60 s (WTC 2) physical floor-by-floor diagonal removal | s | report | Low/Base/High | NCSTAR 1-2Bv2 §§9.4–9.5 | Replaces 0.05 s instantaneous rectangular cut |
| C10 | SFRM insulation properties & thicknesses | Blaze-Shield DC/F & II k(T) Table 2-3; 0.6–2.2 in. equiv. thicknesses | W/(m*K), in. | report | Intact vs Stripped | NCSTAR 1-6v1 Tables 2-2 & 2-3 | No ad-hoc temperature copying onto undamaged zones |
| C11 | Fields–Fields / NIST high-temp thermal creep | Active T > 350 C per `NCSTAR 1-6C Eqs. 7–9` + `NCSTAR 1-3D` E(T), Fy(T), eth(T) | 1/s, ksi, C | report | Creep ON vs OFF | NCSTAR 1-6C §3.2.2; 1-3D §6 | Zero trial-and-error pull-in forces imposed |
| C12 | Zero global NIST overrides in initiation model | Actual 16 Hat Truss outriggers + deformable Fl 86–110 core/perim + breakable splices/seats | - | design | Direct 3D physics | docs/impact_init_preregistration.md §1 | Eliminates NIST Hat Truss Fy boost & WTC 2 super-element |
