"""Frozen v3 clock/finite-value guard in front of the preserved v2 energy contract."""
from __future__ import annotations
import math
from typing import Any

from actual_source_cohort_recipient_contract import ActualFlashBin, CohortRecipientContractError, RecipientCapabilities
from actual_source_cohort_recipient_contract_v2 import make_unqualified_recipient_packet_v2


def _finite_nonnegative(value: float, reason: str) -> float:
    if not math.isfinite(value) or value < 0.0: raise CohortRecipientContractError(reason)
    return value


def _validate_clock(source: ActualFlashBin, cohort_result: dict, evaluation_time_s: float, latent: float | None) -> None:
    if isinstance(source.bin_index, bool) or not isinstance(source.bin_index, int) or source.bin_index < 0:
        raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_INDEX")
    start = _finite_nonnegative(source.generation_start_time_s, "WITHHELD_SOURCE_GENERATION_START_CLOCK")
    end = _finite_nonnegative(source.generation_end_time_s, "WITHHELD_SOURCE_GENERATION_END_CLOCK")
    if end <= start: raise CohortRecipientContractError("WITHHELD_SOURCE_BIN_CLOCK")
    if not math.isfinite(evaluation_time_s): raise CohortRecipientContractError("WITHHELD_EVALUATION_CLOCK")
    tail = cohort_result.get("tail")
    elapsed = tail.get("liquid_extinction_time_s") if isinstance(tail, dict) and "liquid_extinction_time_s" in tail else cohort_result.get("final", {}).get("time_s")
    try: elapsed = float(elapsed)
    except (TypeError, ValueError): raise CohortRecipientContractError("WITHHELD_COHORT_ELAPSED_CLOCK") from None
    _finite_nonnegative(elapsed, "WITHHELD_COHORT_ELAPSED_CLOCK")
    handoff = (start + end) / 2.0 + elapsed
    if not math.isfinite(handoff) or handoff < start: raise CohortRecipientContractError("WITHHELD_COHORT_HANDOFF_CLOCK")
    if latent is not None and not math.isfinite(latent): raise CohortRecipientContractError("WITHHELD_LATENT_DIAGNOSTIC_NONFINITE")


def make_unqualified_recipient_packet_v3(*, source: ActualFlashBin, cohort_result: dict, explicit_air_allocation_id: str, explicit_primary_allocation_id: str, evaluation_time_s: float, internal_latent_transfer_diagnostic_J: float | None, capabilities: RecipientCapabilities, model) -> dict[str, Any]:
    """Apply finite clock guards, then use the unchanged v2 energy contract."""
    _validate_clock(source, cohort_result, evaluation_time_s, internal_latent_transfer_diagnostic_J)
    packet = make_unqualified_recipient_packet_v2(source=source, model=model, cohort_result=cohort_result, explicit_air_allocation_id=explicit_air_allocation_id, explicit_primary_allocation_id=explicit_primary_allocation_id, evaluation_time_s=evaluation_time_s, internal_latent_transfer_diagnostic_J=internal_latent_transfer_diagnostic_J, capabilities=capabilities)
    packet["schema"] = "actual-source-finite-carrier-recipient-packet/v3"
    packet["clock_finite_nonnegative_guard"] = True
    return packet
