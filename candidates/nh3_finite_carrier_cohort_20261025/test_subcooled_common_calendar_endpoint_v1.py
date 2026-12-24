from CoolProp.CoolProp import PropsSI

from finite_carrier_entry_dispatch_v1 import FiniteCarrierEntry, dispatch_finite_carrier_entry
from subcooled_common_calendar_endpoint_v1 import evaluate_subcooled_common_calendar_endpoint


def _admission():
    p, t = 101325., 239.2
    return dispatch_finite_carrier_entry(FiniteCarrierEntry(p, t, float(PropsSI("Hmass", "T", t, "P", p, "Ammonia")), 2e-4, 1e-7, 300.))


def test_admitted_subcooled_endpoint_preserves_clock_and_ledgers():
    out = evaluate_subcooled_common_calendar_endpoint(admission=_admission(), generation_start_time_s=0., generation_end_time_s=2e-6,
                                                      calendar_time_s=.125001, maximum_dt_s=1e-3)
    assert out["status"] == "UNQUALIFIED_SUBCOOLED_COMMON_CALENDAR_ENDPOINT"
    assert abs(out["nh3_phase_mass_residual_kg"]) < 1e-14
    assert out["dry_air_mass_residual_kg"] == 0.0


def test_subcooled_prefix_is_not_an_endpoint():
    def prefix(_model, *, until_s, maximum_dt_s):
        return {"status": "WITHHELD_WORK_LIMIT", "final": {"time_s": until_s/2, "liquid_mass_kg": 1., "vapour_nh3_mass_kg": 0., "dry_air_mass_kg": 1.}, "total_enthalpy_residual_J": 0.}
    out = evaluate_subcooled_common_calendar_endpoint(admission=_admission(), generation_start_time_s=0., generation_end_time_s=2e-6,
                                                      calendar_time_s=.125001, maximum_dt_s=1e-3, runner=prefix)
    assert out["status"] == "WITHHELD_SUBCOOLED_COMMON_CALENDAR_RUNNER_NOT_COMPLETED"
