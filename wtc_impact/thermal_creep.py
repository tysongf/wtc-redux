"""Transient SFRM / bare steel heat transfer, travelling fire curves, and NCSTAR 1-6C thermal creep.

Implements Pre-Registered Part B Gate 2 physics (`docs/impact_init_preregistration.md`):
  - `NCSTAR 1-6v1` Table 2-3 temperature-dependent SFRM conductivities (`Blaze-Shield DC/F`, `BS II`, `MK-5`);
  - Eurocode 3 / NIST steel specific heat + bare radiation/convection and insulated 1D lumped-capacitance ODE solver;
  - Spatially zoned travelling fire gas histories (`4` zones x `8` component classes -> `33 <= 64` thermal groups);
  - `NCSTAR 1-6C` §3.2.2 Eqs. 7-9 Fields & Fields / NIST modified elevated-temperature thermal creep (`T > 350 C`).
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys
from typing import Callable

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

OUT_DIR = ROOT / "results" / "impact_init"

SIGMA_SB = 5.670374419e-8  # W / (m^2 K^4)
RHO_STEEL = 7850.0         # kg / m^3
RHO_SFRM = 300.0           # kg / m^3
CP_SFRM = 1200.0           # J / (kg K)

# NCSTAR 1-6v1 Table 2-3 (#L6689-L6714): k(T) in W/(m*K)
SFRM_K_TABLES: dict[str, tuple[np.ndarray, np.ndarray]] = {
    "DC/F": (
        np.array([25.0, 400.0, 600.0, 800.0, 1000.0], float),
        np.array([0.0460, 0.1286, 0.2142, 0.3380, 0.5010], float),
    ),
    "BS_II": (
        np.array([25.0, 400.0, 600.0, 800.0, 1000.0], float),
        np.array([0.0534, 0.1362, 0.2156, 0.2763, 0.3708], float),
    ),
    "MK5": (
        np.array([25.0, 400.0, 600.0, 800.0, 1000.0], float),
        np.array([0.0954, 0.1352, 0.1622, 0.1895, 0.2618], float),
    ),
}


def k_sfrm(T_c: float, material: str = "DC/F") -> float:
    """Piecewise-linear SFRM thermal conductivity `W/(m*K)` from NCSTAR 1-6v1 Table 2-3."""
    ts, ks = SFRM_K_TABLES[material]
    return float(np.interp(float(T_c), ts, ks))


def steel_cp(T_c: float) -> float:
    """EN 1993-1-2 carbon steel specific heat capacity `J/(kg*K)` (capped smoothly at 735 C phase peak)."""
    T = max(float(T_c), 20.0)
    if T < 600.0:
        return 425.0 + 0.773 * T - 1.69e-3 * (T ** 2) + 2.22e-6 * (T ** 3)
    if T < 735.0:
        return min(3500.0, 666.0 + 13002.0 / max(738.0 - T, 4.5))
    if T < 900.0:
        return min(3500.0, 545.0 + 17820.0 / max(T - 731.0, 6.0))
    return 650.0


def solve_steel_heating(
    t_min_grid: np.ndarray,
    T_gas_fn: Callable[[float], float],
    d_sfrm_in: float,
    sfrm_mat: str,
    hp_a: float,
    *,
    dt_s: float = 1.0,
    h_conv: float = 25.0,
    eps_res: float = 0.70,
    t0_c: float = 20.0,
    const_cp: float | None = None,
    const_k: float | None = None,
    inf_h_ext: bool = False,
) -> np.ndarray:
    """Integrate 1D/lumped-capacitance steel+SFRM heating ODE with midpoint RK2 at `dt_s` resolution."""
    t_grid = np.asarray(t_min_grid, float)
    t_end_s = max(float(t_grid[-1]) * 60.0, 0.0)
    n_steps = int(math.ceil(t_end_s / dt_s))
    d_m = max(float(d_sfrm_in), 0.0) * 0.0254

    def rhs(t_s: float, Ts: float) -> float:
        Tg = float(T_gas_fn(t_s / 60.0))
        cp = float(const_cp) if const_cp is not None else steel_cp(Ts)
        if d_m <= 0.0:
            TgK = Tg + 273.15
            TsK = Ts + 273.15
            q = h_conv * (Tg - Ts) + eps_res * SIGMA_SB * (TgK ** 4 - TsK ** 4)
            return (hp_a / (RHO_STEEL * cp)) * q
        T_mid = 0.5 * (Tg + Ts)
        k_eff = float(const_k) if const_k is not None else k_sfrm(T_mid, sfrm_mat)
        if inf_h_ext:
            R_tot = d_m / k_eff
            phi = 0.0
        else:
            TgK = Tg + 273.15
            TsK = Ts + 273.15
            h_rad = eps_res * SIGMA_SB * (TgK ** 2 + TsK ** 2) * (TgK + TsK)
            h_ext = h_conv + h_rad
            R_tot = d_m / k_eff + 1.0 / h_ext
            phi = (RHO_SFRM * CP_SFRM * d_m) / (RHO_STEEL * cp / max(hp_a, 1e-6))
        return (hp_a / (RHO_STEEL * cp * (1.0 + phi / 3.0))) * (Tg - Ts) / R_tot

    ts_s = np.arange(n_steps + 1, dtype=float) * dt_s
    Ts_hist = np.empty(n_steps + 1, dtype=float)
    Ts_hist[0] = float(t0_c)
    T = float(t0_c)
    for k in range(n_steps):
        tk = ts_s[k]
        k1 = rhs(tk, T)
        k2 = rhs(tk + 0.5 * dt_s, T + 0.5 * dt_s * k1)
        T = min(max(T + dt_s * k2, 20.0), 1250.0)
        Ts_hist[k + 1] = T
    return np.interp(t_grid * 60.0, ts_s, Ts_hist)


def _trapezoid_curve(
    t_min: float,
    t_start: float,
    t_ramp: float,
    t_hold_end: float,
    t_cool_end: float,
    T_peak: float,
    T_tail: float,
) -> float:
    """Smooth ramp-plateau-decay gas temperature profile (C) from ambient 20 C."""
    if t_min <= t_start:
        return 20.0
    if t_min < t_ramp:
        u = (t_min - t_start) / max(t_ramp - t_start, 1e-6)
        return 20.0 + (T_peak - 20.0) * 0.5 * (1.0 - math.cos(math.pi * u))
    if t_min <= t_hold_end:
        return T_peak
    if t_min < t_cool_end:
        u = (t_min - t_hold_end) / max(t_cool_end - t_hold_end, 1e-6)
        return T_peak + (T_tail - T_peak) * 0.5 * (1.0 - math.cos(math.pi * u))
    return T_tail


def fire_gas_temp(tower: int, zone: int, t_min: float, T_gas_peak: float = 1000.0) -> float:
    """Zone-wise compartment fire gas temperature (C) representing observed WTC 1 & WTC 2 fire migration.

    Zones (0..3):
      WTC 1 (`0..105 min`): 0=North (early 5-35m), 1=Core (20-95m), 2=South (40-105m), 3=East/West (25-70m)
      WTC 2 (`0..60 min`):  0=South (5-40m), 1=Core (10-60m), 2=East (5-60m), 3=North/West (cool smoke)
    """
    if tower == 1:
        if zone == 0:
            return _trapezoid_curve(t_min, 0.0, 5.0, 35.0, 55.0, T_gas_peak, 350.0)
        if zone == 1:
            return _trapezoid_curve(t_min, 5.0, 20.0, 95.0, 108.0, 0.95 * T_gas_peak, 450.0)
        if zone == 2:
            return _trapezoid_curve(t_min, 35.0, 52.0, 108.0, 120.0, T_gas_peak, T_gas_peak)
        return _trapezoid_curve(t_min, 10.0, 25.0, 70.0, 90.0, 0.85 * T_gas_peak, 350.0)
    # WTC 2
    if zone == 0:
        return _trapezoid_curve(t_min, 0.0, 5.0, 40.0, 58.0, 0.90 * T_gas_peak, 450.0)
    if zone == 1:
        return _trapezoid_curve(t_min, 3.0, 12.0, 65.0, 80.0, T_gas_peak, T_gas_peak)
    if zone == 2:
        return _trapezoid_curve(t_min, 2.0, 8.0, 65.0, 80.0, T_gas_peak, T_gas_peak)
    return _trapezoid_curve(t_min, 5.0, 25.0, 60.0, 80.0, min(250.0, 0.25 * T_gas_peak), 250.0)


def component_sfrm_spec(tower: int, class_id: int) -> tuple[float, str, float]:
    """Return `(d_sfrm_in, sfrm_mat, hp_a_m1)` for component class `0..7` (<= 8 classes/zone)."""
    if class_id == 0:
        return (0.0, "DC/F", 225.0)    # Floor truss/slab Stripped
    if class_id == 1:
        # WTC 1 fire floors had upgraded Blaze-Shield II (~1.5-2.2 in.); WTC 2 kept original DC/F (0.60 in.):
        return (1.50, "BS_II", 225.0) if tower == 1 else (0.60, "DC/F", 225.0)
    if class_id == 2:
        return (0.0, "DC/F", 95.0)     # Exterior box / spandrel Stripped
    if class_id == 3:
        return (1.00, "DC/F", 95.0)    # Exterior box / spandrel Intact
    if class_id == 4:
        return (0.0, "DC/F", 75.0 if tower == 1 else 55.0)   # Core column Stripped
    if class_id == 5:
        return (1.50, "DC/F", 75.0 if tower == 1 else 55.0)  # Core column Intact
    if class_id == 6:
        return (0.0, "DC/F", 145.0)    # Core beam Stripped
    if class_id == 7:
        return (0.50, "DC/F", 145.0)   # Core beam Intact
    raise ValueError(f"Unknown component class_id={class_id}")


def build_thermal_histories(
    tower: int,
    t_end_min: float,
    T_gas_peak: float = 1000.0,
    n_points: int = 91,
) -> tuple[np.ndarray, np.ndarray]:
    """Build `(t_min_arr, T_groups)` with `T_groups.shape == (n_points, 33)` (group `0` = ambient `20 C`)."""
    t_min_arr = np.linspace(0.0, float(t_end_min), int(n_points))
    T_groups = np.full((len(t_min_arr), 33), 20.0, dtype=float)
    for z_id in range(4):
        gas_fn = lambda t_m, _z=z_id: fire_gas_temp(tower, _z, t_m, T_gas_peak=T_gas_peak)
        for c_id in range(8):
            tg = 1 + 8 * z_id + c_id
            d_in, mat, hpa = component_sfrm_spec(tower, c_id)
            T_groups[:, tg] = solve_steel_heating(t_min_arr, gas_fn, d_in, mat, hpa)
    return t_min_arr, T_groups


def creep_strain_increment(
    sigma_ksi: float | np.ndarray,
    T_c: float | np.ndarray,
    fy_rt_ksi: float | np.ndarray,
    t_sec: float,
    dt_sec: float,
    *,
    max_d_eps: float = 0.006,
) -> np.ndarray | float:
    """NCSTAR 1-6C §3.2.2 Eqs. 7-9 Fields & Fields / NIST thermal creep increment (active `T > 350 C`)."""
    sig = np.asarray(sigma_ksi, float)
    Tc = np.asarray(T_c, float)
    fy = np.maximum(np.asarray(fy_rt_ksi, float), 30.0)
    scalar = sig.ndim == 0 and Tc.ndim == 0 and np.ndim(fy_rt_ksi) == 0

    t_eff = max(float(t_sec), 30.0)
    active = (Tc > 350.0) & (np.abs(sig) > 1e-6)
    T_eff = np.clip(Tc, 350.0, 725.0)
    b = np.maximum(-1.1 + 0.0035 * T_eff, 0.15)
    c = 2.1 + 0.0064 * T_eff
    a = np.power(10.0, -(13.25 - 0.00851 * T_eff))
    K = 0.01 * a * np.power(1.0 / 60.0, b) * np.power(70.5 / fy, c)
    rate = b * K * np.power(np.maximum(np.abs(sig), 0.0), c) * np.power(t_eff, b - 1.0)
    mag = np.where(active, np.minimum(rate * max(float(dt_sec), 0.0), max_d_eps), 0.0)
    out = np.sign(sig) * mag
    return float(out) if scalar else out


def verify_thermal_benchmark() -> dict:
    """Verify Pre-Registered Gate #3: `< 1 %` RMS analytical heat transfer & `NCSTAR 1-6C` creep response."""
    t_min = np.linspace(0.0, 60.0, 121)
    # 1. Closed-form insulated analytical check (constant cp=540, k=0.15, h_ext -> inf, phi=0):
    cp_c, k_c, d_in, hpa_c, Tg_c = 540.0, 0.15, 1.0, 100.0, 1000.0
    d_m = d_in * 0.0254
    tau_s = (RHO_STEEL * cp_c * d_m) / (hpa_c * k_c)
    exact_1 = Tg_c - (Tg_c - 20.0) * np.exp(-(t_min * 60.0) / tau_s)
    num_1 = solve_steel_heating(
        t_min, lambda _t: Tg_c, d_in, "DC/F", hpa_c,
        const_cp=cp_c, const_k=k_c, inf_h_ext=True,
    )
    rms_ins_pct = 100.0 * float(np.sqrt(np.mean(((num_1 - exact_1) / np.maximum(exact_1, 1.0)) ** 2)))

    # 2. Bare steel radiation+convection check vs fine dt=0.01s RK2 reference (0..30 min):
    t_bare = np.linspace(0.0, 30.0, 61)
    num_bare = solve_steel_heating(t_bare, lambda _t: 1000.0, 0.0, "DC/F", 200.0, dt_s=1.0)
    ref_bare = solve_steel_heating(t_bare, lambda _t: 1000.0, 0.0, "DC/F", 200.0, dt_s=0.01)
    rms_bare_pct = 100.0 * float(np.sqrt(np.mean(((num_bare - ref_bare) / np.maximum(ref_bare, 1.0)) ** 2)))

    # 3. SFRM insulation contrast (stripped vs BS_II 2.2 in.):
    T_strip = solve_steel_heating(t_min, lambda _t: 1000.0, 0.0, "DC/F", 225.0)
    T_bs2 = solve_steel_heating(t_min, lambda _t: 1000.0, 2.2, "BS_II", 225.0)
    T_bs2_trav = solve_steel_heating(
        t_min, lambda t_m: fire_gas_temp(1, 0, t_m, T_gas_peak=1000.0), 2.2, "BS_II", 225.0,
    )
    t_strip_600 = float(t_min[np.argmax(T_strip >= 600.0)]) if np.any(T_strip >= 600.0) else float("inf")
    T_bs2_60m = float(T_bs2[-1])
    T_bs2_trav_max = float(T_bs2_trav.max())

    # 4. NCSTAR 1-6C Eqs. 7-9 thermal creep benchmark vs exact Eq. (7) closed-form solution:
    eps_cool = creep_strain_increment(20.0, 350.0, 50.0, 1800.0, 1800.0)
    eps_600 = 0.0
    for k in range(36):
        eps_600 += creep_strain_increment(15.0, 600.0, 50.0, 30.0 + k * 50.0, 50.0, max_d_eps=0.10)
    T_chk = 600.0
    b_chk = -1.1 + 0.0035 * T_chk
    c_chk = 2.1 + 0.0064 * T_chk
    a_chk = 10.0 ** (-(13.25 - 0.00851 * T_chk))
    eps_600_eq7 = 0.01 * a_chk * (30.0 ** b_chk) * ((15.0 * 70.5 / 50.0) ** c_chk)
    creep_err_pct = 100.0 * abs(eps_600 - eps_600_eq7) / max(eps_600_eq7, 1e-12)

    passed = (
        rms_ins_pct < 1.0
        and rms_bare_pct < 1.0
        and t_strip_600 < 15.0
        and T_bs2_60m < 450.0
        and T_bs2_trav_max < 350.0
        and eps_cool == 0.0
        and creep_err_pct < 2.0
    )
    res = dict(
        gate3_passed=bool(passed),
        rms_insulated_pct=round(rms_ins_pct, 6),
        rms_bare_pct=round(rms_bare_pct, 6),
        stripped_time_to_600C_min=round(t_strip_600, 2),
        bs2_2p2in_temp_60min_c=round(T_bs2_60m, 2),
        bs2_2p2in_travelling_max_c=round(T_bs2_trav_max, 2),
        creep_350C=round(float(eps_cool), 8),
        creep_600C_15ksi_30min_pct=round(100.0 * float(eps_600), 4),
        creep_600C_eq7_exact_pct=round(100.0 * float(eps_600_eq7), 4),
        creep_err_pct=round(creep_err_pct, 4),
    )
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "thermal_verification.json").write_text(json.dumps(res, indent=2) + "\n")
    md = [
        "# Gate #3 Verification: Heat Transfer (`< 1 %` RMS) & `NCSTAR 1-6C` Thermal Creep",
        "",
        "| Benchmark | Result | Criterion | Status |",
        "|---|---:|---|---|",
        f"| Closed-form insulated SFRM ODE (`dt=1 s`) | `{res['rms_insulated_pct']:.6f} %` RMS | `< 1.0 %` RMS | {'PASS' if res['rms_insulated_pct'] < 1.0 else 'FAIL'} |",
        f"| Bare radiation+convection ODE (`1 s` vs `0.01 s`) | `{res['rms_bare_pct']:.6f} %` RMS | `< 1.0 %` RMS | {'PASS' if res['rms_bare_pct'] < 1.0 else 'FAIL'} |",
        f"| Stripped truss (`Hp/A=225`, `1000 C`) to `600 C` | `{res['stripped_time_to_600C_min']:.2f} min` | `< 15 min` | {'PASS' if res['stripped_time_to_600C_min'] < 15.0 else 'FAIL'} |",
        f"| Intact `2.2-in. BS_II` truss (`60m 1000 C` / travelling fire) | `{res['bs2_2p2in_temp_60min_c']:.1f} C` / `{res['bs2_2p2in_travelling_max_c']:.1f} C` | `< 450 C` / `< 350 C` | {'PASS' if T_bs2_60m < 450.0 and T_bs2_trav_max < 350.0 else 'FAIL'} |",
        f"| `NCSTAR 1-6C` Eq. 7 creep (`350 C` / `600 C, 15 ksi, 30m`) | `{res['creep_350C']}` / `{res['creep_600C_15ksi_30min_pct']:.3f} %` (exact `{res['creep_600C_eq7_exact_pct']:.3f} %`) | `< 2 %` vs Eq. 7 | {'PASS' if res['gate3_passed'] else 'FAIL'} |",
    ]
    (OUT_DIR / "thermal_verification.md").write_text("\n".join(md) + "\n")
    return res


if __name__ == "__main__":
    print(json.dumps(verify_thermal_benchmark(), indent=2))
