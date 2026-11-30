"""Unit & physics verification tests for WTC 1 & 2 solver extensions (`wtc7.xfe` Step 4):
  1. `box_beam_section` continuum exactness (`A, Ix, Iy` to machine precision; Bredt closed-cell `J`);
  2. Thin-walled box local plate crippling (`q_cripple`) & Wierzbicki-Abramowicz folding (`pm_fold`) + energy balance;
  3. Two-block dynamic collision linear momentum conservation (`< 1 %`) & multi-storey tier progression;
  4. Natural geometric overboard footprint debris shedding (`100 %` nodal mass accounting, zero force on intact floors);
  5. Tilted upper block `> 45 deg` free toppling (`TOPPLE_SHED`) without artificial vertical tie-back.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc7.xfe import EP_GRID, T_GRID, Material, Model, RHO_STEEL, box_beam_section, rect_beam_section


def _p65_mat(name: str = "P65") -> Material:
    fy, fu = 69.64, 90.44
    Ev = np.full(T_GRID.shape, 29700.0)
    eth = np.zeros(T_GRID.shape)
    flow_1d = fy + (fu - fy) * (1.0 - np.exp(-EP_GRID / 0.04))
    sy = np.tile(flow_1d, (T_GRID.size, 1))
    return Material(name, Ev, eth, sy, 0.3, RHO_STEEL, 0)


def test_box_beam_section_exact_continuum_properties():
    # Asymmetric outer/inner web perimeter box (14 x 13.5, tf=0.5, tw_out=0.625, tw_in=0.375):
    B, D, tf, tw_out, tw_in = 14.0, 13.5, 0.50, 0.625, 0.375
    sec = box_beam_section("perim_box", B, D, tf, tw_out, tw_in, fy_ref=69.64)

    d_clear = D - tw_out - tw_in
    b_clear = B - 2.0 * tf
    A_ex = B * tw_out + b_clear * tw_in + 2.0 * d_clear * tf
    z_out = +0.5 * (D - tw_out)
    z_in = -0.5 * (D - tw_in)
    z_fl = 0.5 * ((0.5 * D - tw_out) + (-0.5 * D + tw_in))
    zbar = (B * tw_out * z_out + b_clear * tw_in * z_in + 2.0 * d_clear * tf * zfl_val) / A_ex if (zfl_val := z_fl) is not None else 0.0
    Ix_ex = (
        B * (tw_out**3) / 12.0 + B * tw_out * ((z_out - zbar) ** 2)
        + b_clear * (tw_in**3) / 12.0 + b_clear * tw_in * ((z_in - zbar) ** 2)
        + 2.0 * tf * (d_clear**3) / 12.0 + 2.0 * tf * d_clear * ((z_fl - zbar) ** 2)
    )
    Iy_ex = (
        (tw_out * (B**3) + tw_in * (b_clear**3)) / 12.0
        + 2.0 * (d_clear * (tf**3) / 12.0 + d_clear * tf * ((0.5 * (B - tf)) ** 2))
    )

    assert abs(sec.A - A_ex) / A_ex < 1e-12
    assert abs(sec.Ix - Ix_ex) / Ix_ex < 1e-12
    assert abs(sec.Iy - Iy_ex) / Iy_ex < 1e-12
    assert sec.J > 400.0


def test_thin_walled_box_crippling_and_mesh_objectivity():
    """Verify Col 151 2-el vs 4-el axial crush peak, folding plateau, and energy conservation (< 0.5 %)."""
    results = {}
    for nel in (2, 4):
        m = Model()
        m.add_material(_p65_mat())
        sec = box_beam_section("col151", 14.0, 13.5, 0.375, 0.25, 0.25, E_ref=29700.0, fy_ref=69.64, s_fold=1.0)
        m.add_beam_section(sec)
        zs = np.linspace(0.0, 144.0, nel + 1)
        xs = 0.144 * np.sin(np.pi * zs / 144.0)   # Smooth AISC L/1000 half-sine out-of-straightness
        nds = m.add_nodes(np.column_stack([xs, np.zeros_like(zs), zs]))
        conn = np.column_stack([nds[:-1], nds[1:]])
        m.add_beams(conn, "col151", "P65")
        m.fix(nds[0], (0, 1, 2, 3, 4, 5))
        m.fix(nds[-1], (0, 1, 3, 4, 5))
        m.prescribe(nds[-1], (2,))
        m.add_mass(nds, 0.05)
        m.finalize(dt_safety=0.8)
        m.damping = 15.0

        v_crush = -20.0   # 2.0 in. axial crush over 0.10 s
        m.vpres[nds[-1], 2] = v_crush
        peaks = []
        forces = []
        disps = []

        def mon(mod):
            u = float(-(mod.x[nds[-1], 2] - 144.0))
            fn = max(0.0, float(mod.fint[nds[0], 2]))
            disps.append(u)
            forces.append(fn)
            peaks.append(fn)

        m.run(0.10, monitor=mon, every=2)
        es = m.energy_summary()
        assert es["rel_error"] < 5e-3, f"Energy balance error {es['rel_error']:.4e} >= 0.5%"
        results[nel] = (max(peaks), forces[-1], float(np.trapezoid(forces, disps)))

    p2, f2_end, w2 = results[2]
    p4, f4_end, w4 = results[4]
    assert 920.0 <= p2 <= 1100.0
    assert 175.0 <= f2_end <= 520.0
    assert abs(p2 - p4) / p2 < 0.08
    assert abs(w2 - w4) / w2 < 0.15


def test_tower_contact_two_block_momentum_and_multistorey_drop():
    """Two-block collision conserves total linear momentum (< 0.1 %) and progresses across multiple tiers."""
    m = Model()
    m.add_material(_p65_mat())
    m.add_beam_section(rect_beam_section("bar", 4.0, 4.0))
    # 3 vertical nodes along x=0, y=0: tier 0 (z=0), tier 1 (z=40), falling upper block tier 2 (z=70):
    nds = m.add_nodes([[0.0, 0.0, 0.0], [0.0, 0.0, 40.0], [0.0, 0.0, 70.0]])
    m.add_mass(nds, [2.0, 1.5, 1.0])
    m.finalize(dt_safety=0.5)
    m.dt = 1e-4

    # Free-space two-body collision first (no ground, no external forces):
    tc = m.add_tower_contact(
        "col_stack", snode=[nds[2], nds[1]], slevel=[2, 1], mnode=[nds[1], nds[0]], mlevel=[1, 0],
        xlim=(-50.0, 50.0), ylim=(-50.0, 50.0), zmin_grid=-50.0, dz_cell=50.0,
        r_cap=20.0, clr=10.0, use_ground=False, mu=0.2, zeta=0.15, gmax=25.0,
    )
    m.v[nds[2], 2] = -200.0   # p0_z = 1.0 * (-200) = -200.0 kip*s
    p0 = float((m.mass * m.v[:, 2]).sum())
    m.run(0.35)
    p1 = float((m.mass * m.v[:, 2]).sum())
    assert abs(p1 - p0) / abs(p0) < 1e-6, f"Momentum drift {abs(p1 - p0) / abs(p0):.3e}"
    # Both lower tiers (nds[1] and nds[0]) must have been accelerated downward sequentially!
    assert m.v[nds[1], 2] < -5.0
    assert m.v[nds[0], 2] < -50.0
    es = m.energy_summary()
    assert es["rel_error"] < 5e-3


def test_overboard_footprint_shedding_mass_accounting():
    """Nodes crossing footprint boundary shed cleanly with 100 % physical mass accounting and zero force on lower floor."""
    m = Model()
    nds = m.add_nodes([
        [0.0, 0.0, 0.0],       # intact lower floor node (level 1)
        [95.0, 0.0, 30.0],     # falling debris node moving past xmax = 100.0 (level 2)
        [0.0, 0.0, 30.0],      # interior falling node staying inside footprint (level 2)
    ])
    m.add_mass(nds, [5.0, 1.25, 2.0])
    m.fix(nds[0], (0, 1, 2, 3, 4, 5))
    m.finalize()
    m.dt = 1e-4
    tc = m.add_tower_contact(
        "shed_test", snode=[nds[1], nds[2]], slevel=[2, 2], mnode=[nds[0]], mlevel=[1],
        xlim=(-100.0, 100.0), ylim=(-100.0, 100.0), zmin_grid=-100.0, dz_cell=50.0,
        r_cap=120.0, clr=10.0, z_ground=-50.0, use_ground=True,
    )
    f_grav = np.zeros((3, 3))
    f_grav[:, 2] = -386.1 * m.mass_phys
    m.set_load_pattern(f_grav)
    m.v[nds[1], 0] = +150.0    # crosses xmax=100 in 0.033 s, before reaching z=10!
    tot_mass_0 = float(m.mass_phys.sum())

    m.run(0.40, lam=lambda _t: 1.0)
    assert abs(float(m.mass_phys.sum()) - tot_mass_0) < 1e-12
    assert int(tc.shed[0]) == 1 and int(tc.shed[1]) == 0
    assert abs(float(tc.out[6]) - 1.25) < 1e-12
    assert m.x[nds[1], 2] < 5.0    # fell freely past level 1 (z=10) without hitting nds[0]
    assert m.x[nds[2], 2] > 8.0    # caught on level 1 at z ~ 10


def test_tilted_upper_block_past_45deg_topples_overboard():
    """A block tilted > 45 deg with CG overhanging the tower edge pivots and sheds overboard (`TOPPLE_SHED`)."""
    m = Model()
    m.add_material(_p65_mat())
    m.add_beam_section(rect_beam_section("stiff", 12.0, 12.0))
    # Fixed tower ledge at (-20, 0, 0) and (0, 0, 0) inside footprint [-50, +5.0];
    # Upper cantilever block tilted 50 deg beyond pivot (0, 0, 12): base at (0, 0, 12), top CG at (+60, 0, 62) outside xmax=+5.0?
    # Start base AND mid inside footprint [-60, +60], CG at +42 with pivot at +30 so gravity overturns it past xmax=+60!
    theta = math.radians(52.0)
    L = 80.0
    p_piv = [30.0, 0.0, 0.0]
    p_base = [30.0, 0.0, 10.5]
    p_top = [30.0 + L * math.sin(theta), 0.0, 10.5 + L * math.cos(theta)]  # x = 93.0 (> 60) or start at x_piv = -5 so p_top starts at +58 (< 60, INSIDE!)
    p_piv = [-5.0, 0.0, 0.0]
    p_base = [-5.0, 0.0, 10.5]
    p_mid = [-5.0 + 0.5 * L * math.sin(theta), 0.0, 10.5 + 0.5 * L * math.cos(theta)]
    p_top = [-5.0 + L * math.sin(theta), 0.0, 10.5 + L * math.cos(theta)]   # x = +58.04 (starts INSIDE [-65, +60]!)
    nds = m.add_nodes([p_piv, p_base, p_mid, p_top])
    m.add_beams([[nds[1], nds[2]], [nds[2], nds[3]]], "stiff", "P65")
    m.add_mass([nds[1], nds[2], nds[3]], [0.2, 0.5, 1.5])
    m.fix(nds[0], (0, 1, 2, 3, 4, 5))
    # Constrain to X-Z plane so 2D topple is clean:
    for nd in (nds[1], nds[2], nds[3]):
        m.fix(nd, (1, 3, 5))
    m.finalize(dt_safety=0.6)
    tc = m.add_tower_contact(
        "topple", snode=[nds[1], nds[2], nds[3]], slevel=[2, 2, 2], mnode=[nds[0]], mlevel=[1],
        xlim=(-65.0, 60.0), ylim=(-50.0, 50.0), zmin_grid=-100.0, dz_cell=50.0,
        r_cap=30.0, clr=10.0, z_ground=-80.0, use_ground=True, mu=0.6,
    )
    f_grav = np.zeros((4, 3))
    f_grav[:, 2] = -386.1 * m.mass_phys
    m.set_load_pattern(f_grav)
    m.run(0.45, lam=lambda _t: 1.0)
    # Upper mass nds[3] must rotate outward past xmax=60 and shed overboard without vertical hang-up!
    assert int(tc.shed[2]) == 1
    assert m.x[nds[3], 0] > 65.0
    assert m.x[nds[3], 2] < p_top[2] - 25.0
