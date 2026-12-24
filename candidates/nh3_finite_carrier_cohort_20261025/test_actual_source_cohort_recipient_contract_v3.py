import math
import pytest
from actual_source_cohort_recipient_contract import CohortRecipientContractError
from actual_source_cohort_recipient_contract_v3 import make_unqualified_recipient_packet_v3
from test_actual_source_cohort_recipient_contract_v2 import _energy_closed_case


def _call(model, source, result, caps, *, evaluation=6.1, latent=None):
    return make_unqualified_recipient_packet_v3(source=source, model=model, cohort_result=result, explicit_air_allocation_id="air/a", explicit_primary_allocation_id="vap/a", evaluation_time_s=evaluation, internal_latent_transfer_diagnostic_J=latent, capabilities=caps)


@pytest.mark.parametrize("bad_time,reason", [(math.nan, "COHORT_ELAPSED_CLOCK"), (-1.0, "COHORT_ELAPSED_CLOCK")])
def test_v2_clock_counterexamples_are_rejected(bad_time, reason):
    model, source, result, caps = _energy_closed_case(); result = {**result, "final": {**result["final"], "time_s": bad_time}}
    with pytest.raises(CohortRecipientContractError, match=reason): _call(model, source, result, caps, evaluation=3.1)


def test_v3_rejects_bad_source_clock_and_nonfinite_latent_without_energy_readdition():
    model, source, result, caps = _energy_closed_case()
    with pytest.raises(CohortRecipientContractError, match="SOURCE_GENERATION_START_CLOCK"):
        _call(model, type(source)(**{**source.__dict__, "generation_start_time_s": -1.0}), result, caps)
    with pytest.raises(CohortRecipientContractError, match="LATENT_DIAGNOSTIC_NONFINITE"):
        _call(model, source, result, caps, latent=math.nan)
    packet = _call(model, source, result, caps, latent=123.0)
    assert packet["status"].startswith("UNQUALIFIED_ENERGY_CLOSED")
    assert packet["clock_finite_nonnegative_guard"] is True
    assert packet["latent_diagnostic_included_in_source_or_recipient_energy_sum"] is False
