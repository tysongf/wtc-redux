# Boeing 767-200ER Aircraft Impact Facts (`WTC 1` & `WTC 2`)

Compiled 2026-12-03 from archived SHA-256-verified NIST volumes (`sources/text/ncstar1.txt`, `ncstar1-2bv1.txt`, `ncstar1-2bv2.txt`, `ncstar1-6v1.txt`). Every figure cites `(Report, Section/Table/Figure, file line)`.

---

## 1. Boeing 767-200ER Dimensions & Mass Breakdown

- **Airframe Envelope (`ncstar1.txt#L3618-L3624`):**
  - Overall length: **`159 ft 2 in.`** (`1,910 in.`)
  - Wingspan: **`156 ft 1 in.`** (`1,873 in.`)
  - Fuselage exterior cross-section: **`198 in.` (`16 ft 6 in.`)** width (`ncstar1-2bv1.txt#L8286`)
  - Empty aircraft weight: **`183,500 lb`** (average of Jane's `185,700 lb` and Boeing `181,130–181,610 lb`, `ncstar1-2bv1.txt#L8381-L8383`).
- **Component Weights at Impact (`ncstar1-2bv1.txt`, Table 4-2 `#L8360-L8373`, Table 4-3 `#L8413-L8433`, Table 4-4 `#L8611-L8637`):**

| Component | AA 11 (`WTC 1`) | UAL 175 (`WTC 2`) | Notes |
|---|---:|---:|---|
| Wings | `37,000 lb` | `37,000 lb` | 35 ribs/wing (`~52 in.` in-flight upward wingtip deflection) |
| Empennage | `8,350 lb` | `8,350 lb` | Horizontal + vertical tail stabilizers |
| Fuselage (structural + systems) | `103,050 lb` | `103,050 lb` | Includes airframe, systems, wiring, ducts, galley |
| Landing Gear (retracted) | `8,400 lb` | `8,400 lb` | Nose + 2 main 4-wheel bogies |
| Engines (`2×` with cowlings) | `20,100 lb` | `20,100 lb` | `PW4000-94` / `JT9D-7R4` / `CF6-80C2` (`~9,400 lb` engine + rotor) |
| ULD / Cargo Containers + Cargo | `12,400 lb` | `21,650 lb` | `22` ULDs (`3,300 lb` empty) + cargo/luggage |
| Seats + Cabin Contents / Passengers | `28,200 lb` | `17,050 lb` | `~6,625 lb` empty seats + pax/crew/carry-on/catering |
| Jet Fuel (`JP-4` / `Jet A`) | `66,100 lb` | `62,000 lb` | `9,717 gal` (`AA 11`) / `9,118 gal` (`UAL 175`); ~`48.3 lb/ft³` |
| **Total Loaded Weight** | **`283,600 lb`** | **`277,600 lb`** | Matches Table 4-3 & Table 4-4 |

- **Engine Details (`ncstar1-2bv1.txt`, Table 4-1 `#L8231-L8248`; `ncstar1-2bv2.txt`, Table 10-1 `#L7218-L7226`):**
  - `PW4000-94`: `94 in.` fan diameter, `153 in.` length, `9,400 lb` dry weight (`3,500 lb` rotating rotor components; `~10,050 lb` with cowling/pylon per `20,100 lb / 2`).
  - `JT9D-7R4`: `94 in.` fan, `153 in.` length, `8,885 lb` dry; `CF6-80C2`: `93 in.` fan, `161–168 in.` length, `9,135–9,860 lb`.
  - Rotational KE at cruise/impact (`2.2×10^7 lb-ft`) was estimated to dissipate mostly (~`84 %`) via internal lock-up deformation (`ncstar1-2bv2.txt#L7228-L7245`), leaving translational KE (`~8.1×10^7 lb-ft` per engine at ~`443–546 mph`) as the primary column-penetration driver.
- **Integral Wing Fuel Tanks (`ncstar1-2bv1.txt`, §4.4 `#L9018-L9124`):**
  - Main integral tank extends **Rib 3 to Rib 31** (`6,070 gal` capacity each); baffle ribs at **Rib 5 and Rib 18** act as one-way inboard slosh gates; dry bay above engine between **Ribs 6 and 9**; auxiliary/center/surge tanks dry at impact.
  - Because each flight held ~`4,559–4,858 gal` per wing, NIST noted fuel was concentrated inboard of Rib 18 (`ncstar1-2bv1.txt#L9122-L9124`; `ncstar1.txt#L3629-L3631`).

---

## 2. Trajectory & Parameter Uncertainty Brackets (`NCSTAR 1-2B` Tables 9-2, 9-7, 9-10)

| Parameter | AA 11 (`WTC 1`) Base [`Low` – `High`] | UAL 175 (`WTC 2`) Base [`Low` – `High`] | Source |
|---|---|---|---|
| Impact speed | **`443 mph`** [`414` – `472`] | **`546 mph`** [`521` – `570`] | `ncstar1-2bv2.txt` Tables 9-2, 9-7, 9-10 |
| Vertical flight-path angle (downward) | **`10.6°`** [`13.6°` – `7.6°`] | **`6.0°`** [`8.0°` – `5.0°`] | `ncstar1-2bv2.txt#L766`, `#L3029`, `#L4250` |
| Lateral track yaw (CW from Struct. North) | **`180.3°`** (North wall normal) | **`+13.0°`** (South wall NNE) | `ncstar1-2bv2.txt#L769`, `#L4250` |
| Pitch / yaw orientation rel. to velocity | `+2°` pitch / `0°` yaw | `+1°` / `-3°` (`Table 9-2`) (`5°/10°` `Table 9-10` abs.) | `ncstar1-2bv2.txt#L772-L775`, `#L4250` |
| Roll angle (left wing down) | **`25°`** | **`38°`** | `ncstar1-2bv2.txt#L778` |
| Aircraft weight bracket | `283,600 lb` [`95%` – `105%`] | `277,600 lb` [`95%` – `105%`] | `ncstar1-2bv2.txt#L3036`, `#L4250` |
| Aircraft failure strain bracket | `100%` [`75%` – `125%`] | `100%` [`75%` – `115%`] | `ncstar1-2bv2.txt#L3038`, `#L4250` |
| Tower failure strain / contents strength | — | `100%` [`120%/100%` – `90%/80%`] | `ncstar1-2bv2.txt#L4250` |

---

## 3. Material Failure & Strain-Rate Laws (`NCSTAR 1-2Bv1` Ch. 2 & 5)

- **Tower Steels (Cowper-Symonds rate law, `ncstar1-2bv1.txt#L5582-L5614`):**
  $$\frac{\sigma_{dy}}{\sigma_{sy}} = 1 + \left(\frac{\dot{\varepsilon}}{C}\right)^{1/p}, \qquad p = 6.7824, \quad \log_{10}(C) = -7.55 + 0.324\sigma_{sy} - 0.00153\sigma_{sy}^2\;\;(\sigma_{sy}\text{ in ksi})$$
  Uniaxial coarse-shell failure strains from coupon/panel matching: **`~12 %`** base plate, **`~2 %`** weld zones (`ncstar1-2bv1.txt#L9578`).
- **Aircraft Aluminum Alloys (`2024-T3` skin/frames, `7075-T6` / `7075-T7351` spars, `ncstar1-2bv1.txt`, Figs. 2-33..2-36 `#L6681-L6822`):**
  - `2024-T3` clad sheet / extrusion: $\sigma_y \approx 45–50\text{ ksi}$, $\sigma_u \approx 65–72\text{ ksi}$, failure strain `~12–18 %`.
  - `7075-T651X` extrusion: $\sigma_y \approx 75–80\text{ ksi}$, $\sigma_u \approx 84–90\text{ ksi}$, failure strain `~8–12 %`.
  - Engine Ti/Ni/steel shaft & rotor assemblies behave effectively rigid/high-strength relative to `0.25–0.56 in.` aluminum/thin steel plates until core column collision.

---

## 4. Physical Validation Observables (Used ONLY to Check Output, Never Hardcoded as Inputs)

- **WTC 1 (`ncstar1.txt#L3688-L3745`; `ncstar1-6v1.txt#L11566-L11645`):**
  - Entry slit centered on North wall near `Col 131`, spanning Floors `93–99` (`Fl 95–96` fuselage, `Fl 93–95` left wingtip low, `Fl 97–99` right wingtip high, ~`0.7 s` total strike); `35` exterior columns severed + `2` heavily damaged (`NCSTAR 1`) vs. `Cols 112..151` envelope (`NCSTAR 1-6v2`).
  - South wall landing-gear exit: 1 panel (`Cols 329..331`) knocked out at `Fl 94–96` (`ncstar1.txt#L3692-L3696`).
- **WTC 2 (`ncstar1.txt#L4710-L4780`; `ncstar1-6v1.txt#L11619-L11653`):**
  - Entry slit angled NNE across South wall near `Col 422`, spanning Floors `78–85` (`~0.6 s` strike); `33` exterior columns severed + `1` heavily damaged (`NCSTAR 1`) / `Cols 407..440` (`NCSTAR 1-6v2`).
  - Starboard engine & landing gear exited NE corner (`Fl 81–82`, `Cols 253..258` area on East edge of North face, `ncstar1.txt#L4722-L4734`), traveling ~`1,500 ft` NE to Church St / Murray St.
- **Post-Impact Stability Observable:** Both towers swayed `~1 ft+` (`~30%–40%` of design wind sway) at nearly their intact elastic natural periods and **remained standing** (`ncstar1.txt#L4766-L4770`; `ncstar1-6v2.txt#L4184-L4200`).

