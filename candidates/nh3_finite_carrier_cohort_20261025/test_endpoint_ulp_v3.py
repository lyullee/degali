import math
from saturated_entry_finite_carrier_endpoint_ulp_v3 import EndpointUlpSaturatedEntryReference


def test_one_ulp_saturation_roundtrip_uses_analytic_endpoint_without_nudge():
    model = EndpointUlpSaturatedEntryReference(pressure_Pa=101325.0, diameter_m=200e-6, dry_air_mass_kg=2e-10, gas_temperature_K=300.0)
    rounded = math.nextafter(model.tsat_K, -math.inf)
    assert rounded != model.tsat_K
    assert model.at_declared_saturation_endpoint(rounded)
    rhs = model.rhs(0.0, [rounded, 0.0, model.gas_temperature0_K])
    assert rhs[1] == 0.0
    assert rounded == math.nextafter(model.tsat_K, -math.inf)
