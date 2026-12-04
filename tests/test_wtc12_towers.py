"""Fast assembly, geometry, 90-deg rotation, mass-budget, and impact-damage verification tests
for the 110-storey, 283-column WTC 1 & WTC 2 3D models (`wtc12/tower_model.py` Step 5)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from wtc12.tower_model import (
    G_IN_S2,
    JoltAndPropagationAudit,
    apply_impact_damage,
    build_tower_model,
    floor_axial_reaction,
)


def test_full_110_storey_283_col_assembly_and_mass_budget_wtc1_wtc2():
    """Assemble full 110-storey WTC 1 & WTC 2 models (n_sub=1 fast check) and verify elevation closure,
    90-deg CCW core/column rotation, 283 explicit columns, Hat Truss A..P, and NIST total tower weight."""
    ta1 = build_tower_model(tower=1, n_sub=1, fl_range=(1, 111))
    ta2 = build_tower_model(tower=2, n_sub=1, fl_range=(1, 111))

    assert len(ta1.cols) == 283 and len(ta2.cols) == 283
    assert abs(ta1.elevs[111]["z_in"] - 16416.0) < 1e-6   # 1,368 ft 0 in. exact
    assert abs(ta2.elevs[111]["z_in"] - 16344.0) < 1e-6   # 1,362 ft 0 in. exact
    assert len(ta1.hat_elems) > 60 and len(ta2.hat_elems) > 60

    # Verify exact 90-deg CCW plan rotation (x, y) -> (-y, x) between WTC 1 and WTC 2 for Col 1001 & Col 420:
    for cid in ("101", "151", "420", "501", "1001", "1008"):
        x1, y1 = ta1.cols[cid]["x"], ta1.cols[cid]["y"]
        x2, y2 = ta2.cols[cid]["x"], ta2.cols[cid]["y"]
        assert abs(x2 - (-y1)) < 1e-6 and abs(y2 - x1) < 1e-6

    # Total physical weight above Concourse (Floor 1) vs NIST >500,000 kip (`NCSTAR 1 §2.8`) benchmark:
    w1_kip = float(ta1.model.mass_phys.sum() * G_IN_S2)
    w2_kip = float(ta2.model.mass_phys.sum() * G_IN_S2)
    assert 500000.0 <= w1_kip <= 630000.0, f"WTC 1 total weight {w1_kip:.0f} kip out of NIST range"
    assert 500000.0 <= w2_kip <= 630000.0, f"WTC 2 total weight {w2_kip:.0f} kip out of NIST range"


def test_top_zone_gravity_settle_impact_damage_and_jolt_audit():
    """Verify dynamic stability, energy conservation, Hat Truss redistribution, and JoltAndPropagationAudit
    on an upper-tower WTC 1 submodel (`Floors 91..111`, `n_sub=2`, breakable seats & splices on `93..99`)."""
    ta = build_tower_model(tower=1, n_sub=2, fl_range=(91, 111), breakable_band=(94, 98))
    ta.model.damping = 8.0
    audit = JoltAndPropagationAudit(z_init_plane=ta.elevs[98]["z_in"])

    # Short gravity settle + Case B (`W1_nist`) column severance smoke check:
    ta.model.run(0.08, lam=lambda t: min(1.0, t / 0.04), monitor=lambda _m: audit.record(ta), every=4)
    rx = floor_axial_reaction(ta, 91)
    assert rx["total_kip"] > 20000.0
    assert 30.0 <= rx["perim_pct"] <= 65.0

    rem = apply_impact_damage(ta, "W1_nist", bfac_target=0.0)
    assert len(rem) > 80   # >40 perimeter cols x 4 storeys x 2 sub-elements + 9 core cols
    ta.model.run(0.14, lam=lambda _t: 1.0, monitor=lambda _m: audit.record(ta), every=4)
    s = audit.summary(ta)
    assert s["outcome"] in ("INCOMPLETE", "ARRESTED_CRUSH", "TOTAL", "TOPPLE_SHED")
    assert s["energy_rel_error"] < 0.02

