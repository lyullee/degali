from __future__ import annotations

from copy import deepcopy
from pathlib import Path
import sys

import numpy as np
import pytest


REPOSITORY = Path(r"C:\Users\lyul\Desktop\CodexProjects\DEGALI_LH2_확산모델\repository")
sys.path.insert(0, str(REPOSITORY / "tools"))
sys.path.insert(0, str(REPOSITORY / "candidates" / "time_local_observer_20261025" / "v40_local_packet_native_pss"))
from run_causal_native_source_experiment import load_case
from causal_native_source import PrimaryPrefix

from nh3_phase_contract import NH3PhaseHandoff
from nh3_vapor_causal_receptor import (
    LEGACY_DENSITY_REFERENCE,
    LEGACY_ENTHALPY_REFERENCE,
    NH3VaporScope,
    NH3VaporScopeError,
    VaporNH3CausalReceptor,
)


def scope(**changes) -> NH3VaporScope:
    phase = NH3PhaseHandoff(
        vapor_nh3_kg=1.0,
        airborne_liquid_nh3_kg=0.0,
        captured_liquid_nh3_kg=0.0,
        enthalpy_reference=LEGACY_ENTHALPY_REFERENCE,
        density_reference=LEGACY_DENSITY_REFERENCE,
    )
    values = dict(phase=phase, enthalpy_reference=LEGACY_ENTHALPY_REFERENCE,
                  density_reference=LEGACY_DENSITY_REFERENCE)
    values.update(changes)
    return NH3VaporScope(**values)


def paired_prefix_cases():
    case, er1, _ = load_case()
    left, right = deepcopy(case), deepcopy(case)
    times = np.array([0.0, 0.5, 5.0, 10.0, 15.0, 20.0])
    for item in (left, right):
        raw = item.source
        for name in PrimaryPrefix.fields:
            setattr(raw, name, np.interp(times, raw.time, getattr(raw, name)))
        raw.time = times.copy()
    # The two histories are exactly identical to t=10 s.  Only later source
    # records change; any earlier receptor change would be future leakage.
    right.source.rate[4:] *= 3.0
    right.source.radius[4:] *= 5.0
    right.source.temp[4:] = 203.0
    return left, right, er1


def build(case, er1) -> VaporNH3CausalReceptor:
    return VaporNH3CausalReceptor(
        case, er1=er1, scope=scope(), source_step_s=0.1,
        pss_distance_step_m=0.25,
    )


def test_accepts_only_declared_legacy_vapor_scope():
    case, er1, _ = load_case()
    run = build(case, er1)
    assert run.phase_verdict["status"] == "GAS_ONLY_INPUT_CONTRACT_MET_NOT_VALIDATED"
    assert run.phase_verdict["thermo_capability"].startswith("contaminant_gas")


@pytest.mark.parametrize("phase", [
    NH3PhaseHandoff(1.0, 0.1, 0.0, LEGACY_ENTHALPY_REFERENCE, LEGACY_DENSITY_REFERENCE),
    NH3PhaseHandoff(1.0, 0.0, 0.1, LEGACY_ENTHALPY_REFERENCE, LEGACY_DENSITY_REFERENCE),
])
def test_rejects_airborne_or_captured_liquid_nh3(phase):
    case, er1, _ = load_case()
    with pytest.raises(NH3VaporScopeError):
        VaporNH3CausalReceptor(case, er1=er1, scope=scope(phase=phase))


def test_rejects_nonlegacy_energy_reference_and_source_fracv():
    case, er1, _ = load_case()
    with pytest.raises(NH3VaporScopeError, match="ENTHALPY_REFERENCE"):
        VaporNH3CausalReceptor(case, er1=er1, scope=scope(enthalpy_reference="external_absolute"))
    case.source.fracv[1] = 0.01
    run = build(case, er1)
    with pytest.raises(NH3VaporScopeError, match="LIQUID_NH3"):
        run.advance_to(1.0)


def test_source_packet_mass_and_energy_close_without_global_event_state():
    case, er1, _ = load_case()
    run = build(case, er1)
    run.advance_to(10.0)
    audit = run.audit()
    assert audit["future_source_queries"] == 0
    assert audit["global_ALEPH_used"] is False
    assert audit["global_RMAX_used"] is False
    assert abs(audit["NH3_allocation_residual_kg"]) < 1e-10
    assert abs(audit["handoff_energy_allocation_residual_J"]) < 1e-8
    assert audit["max_interval_handoff_energy_residual_J"] < 1e-8
    np.testing.assert_allclose(audit["source_balance_residual"], 0.0, atol=2e-6)
    packet = run.packets[-1]
    check = run.packet_mass_consistency(packet, distance_m=10.0)
    assert abs(check["source_profile_residual_kg"]) < 1e-12
    assert abs(check["pss_profile_residual_kg"]) < 1e-12
    assert abs(check["native_profile_flux_residual_kg_s"]) < 1e-12


def test_future_source_mutation_does_not_change_current_receptor_concentration():
    left, right, er1 = paired_prefix_cases()
    a, b = build(left, er1), build(right, er1)
    for clock in (5.0, 10.0):
        a.advance_to(clock)
        b.advance_to(clock)
        ca = a.sample_now(distance_m=10.0)
        cb = b.sample_now(distance_m=10.0)
        assert ca["status"] == cb["status"] == "COMPLETED_INTERVAL_CHARACTERISTIC_NATIVE_PSS_PACKET"
        assert ca["online_source_clock_s"] == cb["online_source_clock_s"] == clock
        assert ca["cc_kg_m3"] == pytest.approx(cb["cc_kg_m3"], rel=0.0, abs=1e-14)
        assert ca["active_packet_count"] == cb["active_packet_count"]
        assert ca["global_ALEPH_used"] is False and cb["global_RMAX_used"] is False
