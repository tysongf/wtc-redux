"""Unit tests for `wtc_impact`: 767-200ER weights, 3D trajectory geometry, impact cutting & diagonal masks."""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc12.data import build_column_plan, build_tower_elevations
from wtc_impact.aircraft_data import (
    aircraft_basis_vectors,
    build_b767_packets,
    flight_trajectory_params,
)
from wtc_impact.penetration_physics import (
    column_section_mechanics,
    cowper_symonds_factor,
    evaluate_packet_column_hit,
    simulate_tower_impact,
)
from wtc12.data import core_column_spec, perimeter_column_spec


def test_b767_weight_closure() -> None:
    for tw, exp_lb in ((1, 283600.0), (2, 277600.0)):
        p = flight_trajectory_params(tw, "Baseline")
        pks = build_b767_packets(p, dy_wing_in=20.0)
        tot_lb = sum(pk.mass_lb for pk in pks)
        tot_fuel = sum(pk.fuel_lb for pk in pks)
        assert abs(tot_lb - exp_lb) < 1.0, f"WTC {tw}: {tot_lb} != {exp_lb}"
        assert abs(tot_fuel - p["weights_nom_lb"]["fuel"]) < 1.0


def test_trajectory_and_roll_orientation_signs() -> None:
    # WTC 1: North -> South (-Y), left wing down (+25 deg) -> East (+X) lower than West (-X):
    p1 = flight_trajectory_params(1, "Baseline")
    v1, f1, r1, u1 = aircraft_basis_vectors(p1)
    assert v1[1] < -0.95 and v1[2] < -0.15
    assert r1[0] < -0.80 and r1[2] > +0.35   # starboard wing points West (+Z higher)

    # WTC 2: South -> NNE (+13 deg CW from +Y), left wing down (+38 deg) -> WNW lower, ESE starboard higher:
    p2 = flight_trajectory_params(2, "Baseline")
    v2, f2, r2, u2 = aircraft_basis_vectors(p2)
    assert v2[0] > 0.20 and v2[1] > 0.95 and v2[2] < -0.09
    assert r2[0] > 0.70 and r2[2] > +0.55   # starboard wing points East-SE (+Z higher)
    # Orthogonal right-handed unit triad:
    assert abs(np.dot(f2, r2)) < 1e-12 and abs(np.dot(f2, u2)) < 1e-12 and abs(np.dot(r2, u2)) < 1e-12


def test_dry_wingtip_cannot_cut_while_inboard_fuel_wing_and_engine_sever() -> None:
    ps95 = perimeter_column_spec(30, 95)
    m_p95 = column_section_mechanics("perimeter", ps95)
    cs_w1 = core_column_spec("504", 95, build_column_plan(1)["504"])
    m_cw1 = column_section_mechanics("core", cs_w1)

    assert cowper_symonds_factor(36.0, 450.0) > cowper_symonds_factor(80.0, 450.0) > 1.0

    # Inboard fuel wing slice cuts perimeter box cleanly:
    res_in = evaluate_packet_column_hit(1050.0, 750.0, 443.0 * 17.6, 20.0, 28.0, 250.0, 52.0, False, m_p95)
    assert res_in["severed"] and res_in["v_res_ips"] < 443.0 * 17.6

    # Dry outboard wingtip splatters without cutting steel column:
    res_tip = evaluate_packet_column_hit(70.0, 0.0, 443.0 * 17.6, 20.0, 9.0, 90.0, 36.0, False, m_p95)
    assert not res_tip["severed"] and res_tip["d_frac"] < 0.25

    # Engine core cuts W14 core column cleanly:
    res_eng = evaluate_packet_column_hit(8200.0, 0.0, 360.0 * 17.6, 48.0, 48.0, 153.0, 110.0, True, m_cw1)
    assert res_eng["severed"]


def test_diagonal_gash_is_sloped_and_matches_entry_envelope() -> None:
    m1 = simulate_tower_impact(1, "Baseline")
    m2 = simulate_tower_impact(2, "Baseline")
    # Entry exterior cuts must lie strictly inside +-20% of photographic counts (35-37 WTC1, 33-34 WTC2):
    assert 29 <= len(m1["perim_summary"]["severed"]) + len(m1["perim_summary"]["heavy"]) <= 43
    assert 26 <= len(m2["perim_summary"]["severed"]) + len(m2["perim_summary"]["heavy"]) <= 40

    # Verify diagonal slope: outer wing edges cut DIFFERENT floors (East lower than West on WTC 1; West lower than East on WTC 2):
    assert "94" in m1["perim_damage"].get("140", {}) and "94" not in m1["perim_damage"].get("120", {})
    assert "79" in m2["perim_damage"].get("430", {}) and "79" not in m2["perim_damage"].get("415", {})


def test_apply_diagonal_impact_map_selectivity_and_orphans() -> None:
    from wtc_impact.initiation_model import K_SHEAR_SPANDREL, apply_diagonal_impact_map, build_initiation_tower

    m1 = simulate_tower_impact(1, "Baseline")
    # Build small submodel covering impact zone Fl 91..101 using build_initiation_tower (< 1 s):
    ta = build_initiation_tower(tower=1, n_sub=1, fl_range=(91, 101), breakable_band=(92, 100))
    m = ta.model
    # Verify true 52-in. spandrel section & shear-equivalent SP_* modulus:
    sp_eid = int(ta.spandrel_elems[95][0])
    sp_sec = m.beam_sections[int(m.bsec[sp_eid])]
    sp_mat = m.materials[int(m.bmat[sp_eid])]
    assert abs(sp_sec.depth - 52.0) < 1e-6
    assert abs(sp_mat.E[0] - 29700.0 * K_SHEAR_SPANDREL) < 1.0
    # Verify even/corner perimeter columns receive diaphragm & slab bridging ties, zero short beams, tiny added mass:
    assert "floor_diaphragm" in m.beam_parts and sum(len(a) for a in m.beam_parts["floor_diaphragm"]) > 1000
    assert "floor_slab_bridging" in m.beam_parts and sum(len(a) for a in m.beam_parts["floor_slab_bridging"]) > 500
    assert "floor_slab_diag" in m.beam_parts and sum(len(a) for a in m.beam_parts["floor_slab_diag"]) > 1000
    beam_lengths = np.linalg.norm(m.x0[m.bconn[:, 1]] - m.x0[m.bconn[:, 0]], axis=1)
    assert float(beam_lengths.min()) >= 24.0
    assert (m.added_mass / float(m.mass_phys.sum())) < 0.05
    # Verify diagonal swath cells exist and preserve far-corner intact floor trusses (e.g. Fl 95 South):
    assert "cells" in m1["destroyed_floors"]["95"] and len(m1["destroyed_floors"]["95"]["cells"]) > 0

    # Verify MER_WF_CONN seats on WTC 2 Fl 75..77 are seated (kind == 1):
    ta_mer = build_initiation_tower(tower=2, n_sub=1, fl_range=(74, 78), breakable_band=(75, 77))
    assert ta_mer.seat_joints is not None and len(ta_mer.seat_joints.kind) > 0
    assert np.all(ta_mer.seat_joints.kind == 1)

    f_grav_before = m.fpat.copy()
    rem_arr, info = apply_diagonal_impact_map(ta, m1, include_heavy=True, bfac_target=1.0)
    assert info["total_removed_elems"] == len(rem_arr) > 50
    rem_set = set(int(e) for e in rem_arr)
    # South Fl 95 floor trusses (y < -600) must remain intact:
    fl95_eids = ta.floor_elems[95]
    south_fl95 = [int(e) for e in fl95_eids if 0.5 * (m.x0[m.bconn[e, 0], 1] + m.x0[m.bconn[e, 1], 1]) < -700.0]
    assert len(south_fl95) > 5 and all(e not in rem_set for e in south_fl95)
    # Unhit columns (e.g. Col 230 East, Col 105 far NW) keep 100% of elements active outside rem_arr:
    rem_set = set(int(e) for e in rem_arr)
    for fl in range(91, 101):
        for e in ta.col_elems[("230", fl)]:
            assert e not in rem_set
        for e in ta.col_elems[("105", fl)]:
            assert e not in rem_set
    # Any degree-0 orphan nodes must have zero gravity, while surviving nodes keep 100% gravity:
    alive_beam = np.ones(m.nb, dtype=bool)
    alive_beam[rem_arr] = False
    connected = np.zeros(m.nn, dtype=bool)
    connected[m.bconn[alive_beam, 0]] = True
    connected[m.bconn[alive_beam, 1]] = True
    assert np.allclose(m.fpat[~connected], 0.0)
    assert np.allclose(m.fpat[connected], f_grav_before[connected])
    # Zero dangling detached seats or removed truss endpoints still carrying gravity:
    if ta.seat_joints is not None:
        assert not any(ta.seat_joints.state[i] == 2 and abs(m.fpat[int(ta.seat_joints.na[i]), 2]) > 1e-6 for i in range(len(ta.seat_joints.na)))
    truss_eids = {int(e) for arr in m.beam_parts.get("floor_trusses", []) for e in arr}
    rem_truss_nodes = {int(m.bconn[e, k]) for e in rem_arr if int(e) in truss_eids for k in (0, 1)}
    assert not any(abs(m.fpat[n, 2]) > 1e-6 for n in rem_truss_nodes)

    # Verify defer_state leaves fpat and joint states untouched at t=0 while capturing orphan masks:
    ta2 = build_initiation_tower(tower=1, n_sub=1, fl_range=(91, 101), breakable_band=(92, 100))
    m2 = ta2.model
    f2_before = m2.fpat.copy()
    defer: dict = {}
    apply_diagonal_impact_map(ta2, m1, include_heavy=True, bfac_target=1.0, defer_state=defer)
    assert len(defer["orphans"]) > 0 and defer["fpat0"].shape == (len(defer["orphans"]), 6)
    assert np.allclose(m2.fpat, f2_before)
    assert all(np.all(js.state == 0) for js in m2.joint_sets)


