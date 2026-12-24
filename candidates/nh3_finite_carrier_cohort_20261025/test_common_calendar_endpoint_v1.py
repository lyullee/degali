from common_calendar_endpoint_v1 import common_calendar_age_s, evaluate_common_calendar_endpoint


def test_common_calendar_age_uses_bin_midpoint_once():
    assert common_calendar_age_s(generation_start_time_s=10., generation_end_time_s=14.) == 588.


def test_pre_generation_bin_is_withheld_without_solver():
    out = evaluate_common_calendar_endpoint(model=object(), generation_start_time_s=601., generation_end_time_s=602., runner=lambda *_a, **_k: (_ for _ in ()).throw(AssertionError()))
    assert out["status"] == "WITHHELD_COMMON_CALENDAR_BEFORE_SOURCE_GENERATION"


def test_liquid_state_is_not_replaced_with_all_gas():
    class Model:
        initial_liquid_mass_kg = 4.0
    def runner(_model, *, until_s, **_controls):
        assert until_s == 590.
        return {"status": "COMPLETED_BOUNDED_SATURATED_ENTRY_SCREEN_NOT_PHYSICALLY_VALIDATED",
                "terminal_reason": "REACHED_REQUESTED_TIME", "total_enthalpy_residual_J": 1e-12,
                "final": {"liquid_mass_kg": 2., "vapour_nh3_mass_kg": 3.,
                          "primary_vapour_nh3_mass_kg": 1., "generated_vapour_nh3_mass_kg": 4.}}
    out = evaluate_common_calendar_endpoint(model=Model(), generation_start_time_s=9., generation_end_time_s=11., runner=runner)
    assert out["phase_at_calendar"] == "LIQUID_REMAINS_AT_COMMON_CALENDAR"
    assert out["nh3_phase_mass_residual_kg"] == 0.0
