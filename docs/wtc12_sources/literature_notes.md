# WTC 1 & WTC 2: Post-Initiation Progressive-Collapse Literature Notes

Compiled 2026-11-29 before locking `docs/wtc12_preregistration.md`. Summarizes the competing peer-reviewed and forensic-critique claims on post-initiation WTC 1 & WTC 2 global propagation (where NIST `NCSTAR 1-6` stopped) so that our 3D explicit model tests every claim head-to-head without building any side's conclusion into its assumptions.

---

## 1. 1D Continuum Gravity-Driven Crush-Down / Crush-Up Models

- **Bažant & Zhou (2002)** (*J. Eng. Mech.* 128(1): 2–6) & **Bažant & Verdure (2007)** (*J. Eng. Mech.* 133(3): 308–319):
  - Idealize the upper block (mass $M_{\text{top}}$) falling through 1 storey ($h = 3.66\text{ m}$) onto the intact lower tower as a 1D compaction front with column plastic hinge folding resistance $F_c$.
  - Argue that after peak axial buckling is exceeded, 3-hinge column folding absorbs $W_p \approx \frac{1}{8} P_{\text{grav}} h$ to $\frac{1}{10} M_{\text{top}} g h$, so gravitational release $M_{\text{top}} g h$ exceeds plastic dissipation by roughly `8×` to `10×`, driving runaway collapse.
- **Bažant, Le, Greening & Benson (2008)** (*J. Eng. Mech.* 134(10): 892–907, *"What Did and Did Not Cause Collapse of World Trade Center Twin Towers in New York?"*):
  - Separate **crush-down** (compaction front moving downward into stationary lower stories) from **crush-up** (compaction front moving upward into the falling upper block).
  - Conclude in 1D that because compacted rubble mass $m_{\text{rubble}}(t)$ accretes between the upper block and the lower crush front, gravity on the accreted rubble makes the downward interface force exceed the upward interface force ($F_{\text{down}} = F_{\text{up}} + m_{\text{rubble}} g$ minus ejected mass), stalling crush-up at `< 1 %` of a storey until crush-down reaches the ground (`crush-down` followed by `crush-up`).
  - Estimate ~`15 %–25 %` of floor/facade mass is shed overboard outside the tower footprint during descent, and total collapse duration ~`11–13 s`.
- **Seffen (2008)** (*J. Eng. Mech.* 134(2): 125–132):
  - Formulates progressive collapse as an elastoplastic wave/avalanche equation; shows runaway vs. arrest depends critically on the ratio of mean post-buckling crush force $F_c$ to static weight $M_{\text{top}} g$ (`arrest` if $F_c > M_{\text{top}} g$ sustained over sufficient stroke; `runaway` if $F_c < M_{\text{top}} g$).

---

## 2. Forensic Critiques: "The Missing Jolt", Column Energy Capacity & WTC 2 Tilt

- **MacQueen & Szamboti (2009)** (*"The Missing Jolt: A Simple Refutation of the NIST–Bažant Collapse Hypothesis"*) & **Chandler (2010)** (*Am. J. Phys.* 78(5); video tracking of WTC 1 North Tower):
  - Track the upper-block roofline of WTC 1 on `~30 fps` broadcast video (Sauret footage) over the first `~2.5–3.0 s` (`~100 ft` = `8` storeys of descent).
  - Report a smooth downward roofline acceleration of **`a ≈ 0.64 g`** (`6.31 m/s²`) with **no macroscopic deceleration spike ("jolt", $a < 0$)** when the upper block encounters the intact lower structure.
  - **Core argument:** Treating the 12-storey upper block as a rigid body of mass $M$, $M g - F_{\text{up}} = 0.64 M g \implies F_{\text{up}} = 0.36 M g$. Since intact lower columns below Floor 93 were designed with a static safety factor of `~3.0×` to `5.0×` under $1.0 M g$ (`P_n ≈ 3.0–3.5 M g`), they argue an interface force of `0.36 M g` could never buckle the intact lower columns (`contradiction` unless lower columns were already compromised OR unless a deformable 12-storey framed tube with sequential impact/buckling filters high-frequency base forces before they reach the `Floor 110` roofline).
- **Szuladzinski, Szamboti & Johns (2013)** (*Int. J. Protective Structures* 4(2): 117–126, *"Some Misunderstandings Related to WTC Collapse Analysis"*):
  - Critique Bažant's column folding energy as artificially low, arguing dynamic strain-rate strengthening + axial compression prior to lateral buckling + multi-storey column axial elasticity absorb substantially more energy per storey, predicting **arrest** after a few storeys in WTC 1 unless columns fail prematurely.
- **WTC 2 Tilted-Block / Angular-Momentum Critique:**
  - In WTC 2, the 29-storey upper block tilted **`7°–8°` East** initially and rotated to **`20°–25°` East** during early descent (`NCSTAR 1-6v2 Fig. 9-14`). Critics argue an asymmetric 29-storey block pivoting on an intact NW core corner should either arrest or **hinge and topple laterally (`TOPPLE_SHED`)** into the street rather than crushing all 47 core columns straight down through 77 intact lower storeys.

---

## 3. Thin-Walled Box-Column Crushing Mechanics (Primary Continuum Reference)

- **Wierzbicki & Abramowicz (1983)** (*J. Appl. Mech.* 50(4a): 727–734, *"On the Crushing Mechanics of Thin-Walled Structures"*):
  - Derive the closed-form kinematic plastic folding solution for square/rectangular welded box columns of plate width $b$ and thickness $t$ with flow stress $\sigma_0 \approx \frac{1}{2}(F_y + F_u)$:
    - Peak load governed by AISC E7 / von Kármán effective plate width $b_{\text{eff}} / b$ (`Q <= 1.0` when $b/t > 1.40 \sqrt{E / F_y}$).
    - Folding half-wavelength $H \approx 0.98\, b^{2/3} t^{1/3}$ and mean post-buckling crushing force over a full fold:
      $$\frac{P_m}{A \sigma_0} = 3.26 \left(\frac{t}{b}\right)^{2/3}$$
    - For WTC 1/2 upper perimeter columns (`b = 13.5 in., t = 0.25 in.` $\Rightarrow b/t = 54$), $(t/b)^{2/3} = 0.0698 \implies P_m \approx 0.23 A \sigma_0$, matching `NCSTAR 1-6C Fig. 6-14`'s 3D ANSYS shell crush asymptote (`~230 kip` vs `P_y = 1,177 kip`); for thick lower-tower core/perimeter boxes (`b/t < 12`), $P_m / (A \sigma_0) \to 1.0$ (compact plastic squashing until global Euler $P$-$\Delta$ buckling).

---

## 4. How Our 3D Explicit Model Tests Every Claim Head-to-Head

1. **No rigid-block assumption:** All 12 upper storeys of WTC 1 and 29 upper storeys of WTC 2 (including the Floors 107–110 Hat Truss) are modeled as deformable, bucklable 3D elastoplastic frames with breakable splices and floor seats. Thus **crush-up vs. crush-down** and **wave filtering between the impact front and `Floor 110`** emerge directly from Newton's 2nd and 3rd laws.
2. **Exact 30-Hz camera-matched `Floor 110` tracking:** `Floor 110` corner and center nodes are logged at `1,000 Hz` and downsampled to `30 fps` (matching broadcast video) to measure both micro-millisecond shock pulses at the impact front and macroscopic `30 fps` roofline acceleration $a(t)$ vs. `0.64 g`.
3. **Swept box-column post-buckling resistance (`P2: × 0.75, 1.0, 1.25` plus compact-section bound):** Directly brackets the Bažant–Verdure vs. Szuladzinski column energy debate.
4. **Natural 3D overboard shedding & WTC 2 tilt/topple freedom:** Detached perimeter panels and floor bays pushed outside the `207'-2"` footprint shed naturally, and WTC 2's 29-storey upper block is completely free in 6 DOFs to arrest, topple laterally (`TOPPLE_SHED`), or crush downward (`TOTAL`).

