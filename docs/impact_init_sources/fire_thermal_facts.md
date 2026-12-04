# Post-Impact Fire, SFRM Insulation & Elevated-Temperature Creep Facts (`WTC 1` & `WTC 2`)

Compiled 2026-12-03 from archived SHA-256-verified NIST volumes (`sources/text/ncstar1-6v1.txt`, `ncstar1-6v2.txt`, `ncstar1-6c.txt`, `ncstar1-3d.txt`, `ncstar1.txt`). Every figure cites `(Report, Section/Table/Figure, file line)`.

---

## 1. Passive Fire Protection (SFRM) Specifications & Thermophysical Properties

- **Thickness Schedule (`ncstar1-6v1.txt`, Table 2-2 `#L6558-L6651`):**

| Component | Material | Specified (in.) | In-Place / Equivalent (in.) |
|---|---|---:|---:|
| Main & bridging floor trusses (original) | `BLAZE-SHIELD DC/F` | `1/2` | `0.75` (`0.6` equiv.; `0.38` one-way bridging) |
| Main & bridging floor trusses (upgraded bays) | `BLAZE-SHIELD II` | `1-1/2` | `2.5` (`2.2` equiv.) |
| Exterior box columns — outer/side plates (1 & 2) | `BLAZE-SHIELD DC/F` | `1-3/16` | `1.2` equiv. |
| Exterior box columns — interior plate (3) | Vermiculite plaster | `7/8` | `0.8` equiv. |
| Spandrel plates (inner & outer) | `BLAZE-SHIELD DC/F` & vermiculite | `1/2` | `0.5` equiv. |
| Core columns `< 228 lb/ft` (light WF / box) | `BLAZE-SHIELD DC/F` | `2-3/16` | `2.2` equiv. |
| Core columns `>= 228 lb/ft` (heavy WF / box) | `BLAZE-SHIELD DC/F` | `1-3/16` | `1.2` equiv. |
| Core beams | `BLAZE-SHIELD DC/F` | `1/2` | `0.5` equiv. |

- **Temperature-Dependent Conductivity (`ncstar1-6v1.txt`, Table 2-3 `#L6689-L6714`):**
  - `BLAZE-SHIELD DC/F`: `0.0460 W/(m·K)` at `25 °C` → `0.1286` at `400 °C` → `0.2142` at `600 °C` → `0.3380` at `800 °C` → `0.5010` at `1000 °C`.
  - `BLAZE-SHIELD II`: `0.0534` at `25 °C` → `0.1362` at `400 °C` → `0.2156` at `600 °C` → `0.2763` at `800 °C` → `0.3708` at `1000 °C`.
  - `Monokote MK-5` (vermiculite plaster proxy): `0.0954` at `25 °C` → `0.1352` at `400 °C` → `0.1622` at `600 °C` → `0.1895` at `800 °C` → `0.2618` at `1000 °C`.
- **SFRM Dislodgement Footprint (`ncstar1.txt#L3739-L3741`, `#L4762-L4764`):**
  - **WTC 1:** `43 of 47` core columns stripped on `>= 1` floor; trusses stripped over `~60,000 ft²` along direct debris swath (`North -> Central/North Core -> South`).
  - **WTC 2:** `39 of 47` core columns stripped on `>= 1` floor; trusses stripped over `~80,000 ft²` (`South -> East/SE Core -> East & NE`).
  - *(Note: Direct high-speed aircraft/building debris impact dislodged fragile SFRM (`~2–5 psi` bond strength, `ncstar1-6v1.txt#L11550-L11551`) across the swept swath.)*

---

## 2. Elevated-Temperature Steel Stiffness, Strength & Thermal Creep (`NCSTAR 1-3D` & `1-6C`)

- **Elastic Modulus & Yield Strength (`ncstar1-3d.txt`; implemented in `wtc12/data.py#L229-L238`):**
  - $E(T)$ drops `-13 %` at `400 °C`, `-35 %` at `700 °C`.
  - $F_y(T)/F_y(20^\circ\text{C})$ drops `-20 %` at `400 °C`, `-46 %` at `550 °C`, `-92 %` at `700 °C`.
- **Thermal Expansion (`wtc12/tower_model.py#L70-L72`; `ncstar1-3d.txt` Eq. 4-2):**
  $$\varepsilon_{\text{th}}(T) = \left(1.20\times 10^{-5} + 0.40\times 10^{-8}\,(T - 20)\right)(T - 20)$$
- **Fields & Fields / NIST Modified Creep Law (`ncstar1-6c.txt`, §3.2.2 Eqs. 7, 7a–d, 8, 9 `#L3647-L3760`; `ncstar1-3d.txt#L11509-L11561`):**
  - Active for $T > 350^\circ\text{C}$ up to $725^\circ\text{C}$ (time $t$ in minutes, stress $\sigma$ in ksi scaled by $F_{y,\text{RT}}$):
    $$\varepsilon_c = a(T)\,\left(\frac{t_{\text{sec}}}{60}\right)^{b(T)} \left[\sigma\,\frac{70.5}{60}\,\frac{42\text{ or }60}{F_{y,\text{RT}}}\text{ factor}\right]^{c(T)} \quad\Longrightarrow\quad \text{Eq. (7): } \varepsilon_c = a(T)\,\left(\frac{t}{60}\right)^{b(T)}\left[\frac{70.5}{60}\frac{\sigma}{F_{y,\text{RT}}/\text{scale}}\right]^{c(T)}$$
    Wait — exact NIST `ncstar1-6c.txt#L3650-L3687` expression (in percentage units -> `/100` for natural strain):
    $$\varepsilon_c(\%) = a(T)\,t_{\min}^{b(T)}\,\left(\frac{70.5}{60}\,\frac{\sigma}{F_{y,\text{RT}}}\,\text{or ANSYS } K(T)\,\sigma^{c(T)}\,t^{b(T)}\right)$$
    Explicitly from `ncstar1-6c.txt#L3744-L3757`:
    $$\dot{\varepsilon}_c = M(T)\,K(T)\,\sigma^{N(T)}\,t_{\text{sec}}^{M(T)-1}, \qquad M(T) = b(T) = -1.1 + 0.0035\,T, \qquad N(T) = c(T) = 2.1 + 0.0064\,T$$
    $$K(T) = \frac{1}{100}\,a(T)\,\left(\frac{1}{60}\right)^{b(T)}\,\left(\frac{70.5}{F_{y,\text{RT}}}\right)^{c(T)}, \qquad a_{\text{smooth}}(T) = 10^{-(13.25 - 0.00851\,T)}\;\;(T > 350^\circ\text{C})$$
    (with $t$ in seconds, $\sigma$ in ksi, $F_{y,\text{RT}}$ in ksi, and $\varepsilon_c$ dimensionless!). At $600^\circ\text{C}$ and $15\text{ ksi}$, steel accumulates several percent creep strain within `1,800 s` (`30 min`, `ncstar1-6c.txt#L3696-L3698`, Fig. 3-5 `#L3775`).
- **A325 Bolt & Seat Capacities vs. $T$ (`ncstar1-3d.txt` Table 6-12; `ncstar1-6c.txt` Tables 5-2..5-5):**
  - Modeled via `nist_bolt_temp_factor(T)` (`wtc12/data.py#L241-L247`); exterior seat $V_{\text{cap}}$ drops from `~126 kip` (`20 °C`) to `~26–41 kip` (`700 °C`).

---

## 3. Observed Pre-Collapse Fire Timeline & Structural Observables

- **WTC 1 (`101 min 52 s` from `8:46:30 a.m.` impact — printed with a `"9:46:30 a.m."` typo in `ncstar1-6v1.txt#L3485` — to `10:28:22 a.m.` initiation):**
  - Fires started near North impact zone (`Fl 93–98`), burned out locally (`~15–25 min`/bay), and migrated South across Floors `96–98`.
  - South exterior wall bowed inward `55 ± 6 in.` at Floor 97 by `10:22:59 a.m.`.
  - Collapse initiated at `10:28:22 a.m.` near Floor 98 with top tilting `>= 8°` South (`0°` E–W).
- **WTC 2 (`56 min 00 s` from `9:02:59 a.m.` impact to `9:58:59 a.m.` initiation, `ncstar1-6v1.txt#L3498-L3520`, `#L4625-L4660`):**
  - Fires concentrated on East and SE zones (`Fl 78–83`) where stripped SFRM & fuel-soaked combustibles were heaviest; West side remained largely cool.
  - East wall bowed inward `10 ± 1 in.` at Floor 80 by `9:21 a.m.` and `20 ± 1 in.` by `9:53 a.m.` (`9:53:04 a.m.`).
  - Collapse initiated at `9:58:59 a.m.` near Floor 81–82 with top tilting `7°–8°` East and `3°–4°` South (`ncstar1-6v2.txt` Fig. 9-14).
