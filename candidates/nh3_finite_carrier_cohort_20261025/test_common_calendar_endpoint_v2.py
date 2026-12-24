from common_calendar_endpoint_v2 import evaluate_common_calendar_endpoint_v2


class Model:
    initial_liquid_mass_kg = 4.0
    initial_primary_vapour_nh3_mass_kg = 1.0
    dry_air_mass_kg = 2.0


def _prefix(_model, *, until_s, **_controls):
    return {"status": "WITHHELD_WORK_LIMIT", "terminal_reason": "WORK_LIMIT",
            "final": {"time_s": until_s - .075, "liquid_mass_kg": 2., "vapour_nh3_mass_kg": 3.,
                      "primary_vapour_nh3_mass_kg": 1., "generated_vapour_nh3_mass_kg": 2., "dry_air_mass_kg": 2.},
            "total_enthalpy_residual_J": 0.0}


def _completed_prefix(_model, *, until_s, **_controls):
    value = _prefix(_model, until_s=until_s); value["status"] = "COMPLETED_WRONG_PREFIX"; return value


def test_incomplete_prefix_with_final_is_withheld():
    out = evaluate_common_calendar_endpoint_v2(model=Model(), generation_start_time_s=599.75,
                                               generation_end_time_s=600., runner=_prefix)
    assert out["status"] == "WITHHELD_COMMON_CALENDAR_RUNNER_NOT_COMPLETED"


def test_completed_prefix_with_wrong_final_clock_is_withheld():
    out = evaluate_common_calendar_endpoint_v2(model=Model(), generation_start_time_s=599.75,
                                               generation_end_time_s=600., runner=_completed_prefix)
    assert out["status"] == "WITHHELD_COMMON_CALENDAR_FINAL_CLOCK_MISMATCH"


def test_completed_exact_liquid_state_is_admitted_as_unqualified_endpoint():
    def complete(_model, *, until_s, **_controls):
        return {"status": "COMPLETED_BOUNDED_SATURATED_ENTRY_SCREEN_NOT_PHYSICALLY_VALIDATED",
                "terminal_reason": "REACHED_REQUESTED_TIME", "total_enthalpy_residual_J": 0.0,
                "final": {"time_s": until_s, "liquid_mass_kg": 2., "vapour_nh3_mass_kg": 3.,
                          "primary_vapour_nh3_mass_kg": 1., "generated_vapour_nh3_mass_kg": 2., "dry_air_mass_kg": 2.}}
    out = evaluate_common_calendar_endpoint_v2(model=Model(), generation_start_time_s=599.75,
                                               generation_end_time_s=600., runner=complete)
    assert out["status"] == "UNQUALIFIED_COMMON_CALENDAR_FINITE_CARRIER_ENDPOINT_V2"
