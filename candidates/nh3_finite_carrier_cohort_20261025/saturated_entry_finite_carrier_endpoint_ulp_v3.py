"""ULP-stable exact-saturation endpoint wrapper; no state nudge or clipping.

Only the representational test for the declared analytic ``x=0`` saturation
limit differs from the frozen reference.  Values within eight ULP of the
stored exact saturation temperature are *classified* as that same endpoint;
their temperature is never changed.  This prevents a log/exp coordinate round
trip from missing the exact endpoint by one ULP and evaluating a singular
finite Spalding expression.
"""
from __future__ import annotations
import math

from CoolProp.CoolProp import PropsSI

from saturated_entry_finite_carrier_reference import M_AIR, M_NH3, R_UNIVERSAL, SaturatedEntryFiniteCarrierReference, SaturatedEntryScopeError


class EndpointUlpSaturatedEntryReference(SaturatedEntryFiniteCarrierReference):
    endpoint_ulps = 8

    def at_declared_saturation_endpoint(self, liquid_temperature_K: float) -> bool:
        return abs(liquid_temperature_K - self.tsat_K) <= self.endpoint_ulps * math.ulp(self.tsat_K)

    def transfer(self, x: float, liquid_temperature_K: float, gas_temperature_K: float) -> dict:
        self._require_bulk_gas_undersaturated(x, gas_temperature_K)
        props = self.liquid_interface(liquid_temperature_K)
        if self.at_declared_saturation_endpoint(liquid_temperature_K):
            return {"mass_rate_kg_s": math.inf, "heat_rate_W": self.heat_transfer_multiplier * math.pi * self.diameter_m(x, liquid_temperature_K) * float(PropsSI("CONDUCTIVITY", "T", liquid_temperature_K + self.film_alpha * (gas_temperature_K - liquid_temperature_K), "P", self.pressure_Pa, "Air")) * 2.0 * (gas_temperature_K - liquid_temperature_K), **props}
        y_s = props["psat"] / self.pressure_Pa
        y_s_mass = y_s * M_NH3 / (y_s * M_NH3 + (1.0 - y_s) * M_AIR)
        y_bulk = self.bulk_mass_fraction(x)
        if y_bulk >= y_s_mass: raise SaturatedEntryScopeError("WITHHELD_BULK_SATURATION_OR_CONDENSATION")
        film_temperature = liquid_temperature_K + self.film_alpha * (gas_temperature_K - liquid_temperature_K)
        if not 200 <= film_temperature <= 350: raise SaturatedEntryScopeError("WITHHELD_FILM_AIR_PROPERTY_RANGE")
        conductivity = float(PropsSI("CONDUCTIVITY", "T", film_temperature, "P", self.pressure_Pa, "Air"))
        diffusivity = self.diffusivity_ref_m2_s * (film_temperature / 298.15) ** 1.75 * 101325.0 / self.pressure_Pa
        vapour_mass = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        mixture_molar_mass = (vapour_mass + self.dry_air_mass_kg) / (vapour_mass / M_NH3 + self.dry_air_mass_kg / M_AIR)
        rho = self.pressure_Pa * mixture_molar_mass / (R_UNIVERSAL * gas_temperature_K)
        diameter = self.diameter_m(x, liquid_temperature_K); b_mass = (y_s_mass - y_bulk) / (1.0 - y_s_mass)
        return {"mass_rate_kg_s": self.mass_transfer_multiplier * math.pi * diameter * rho * diffusivity * 2.0 * math.log1p(b_mass), "heat_rate_W": self.heat_transfer_multiplier * math.pi * diameter * conductivity * 2.0 * (gas_temperature_K - liquid_temperature_K), "surface_mass_fraction": y_s_mass, "bulk_mass_fraction": y_bulk, "spalding_mass": b_mass, "film_temperature_K": film_temperature, "ideal_mixture_density_kg_m3": rho, **props}

    def rhs(self, x: float, values: list[float]) -> list[float]:
        liquid_temperature_K, _time_s, gas_temperature_K = values
        props = self.liquid_interface(liquid_temperature_K); self._require_bulk_gas_undersaturated(x, gas_temperature_K)
        if self.at_declared_saturation_endpoint(liquid_temperature_K): inverse_rate = heat_per_rate = 0.0
        else:
            transfer = self.transfer(x, liquid_temperature_K, gas_temperature_K); inverse_rate = 1.0 / transfer["mass_rate_kg_s"]; heat_per_rate = transfer["heat_rate_W"] / transfer["mass_rate_kg_s"]
        vapour_mass = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        capacity = self.dry_air_mass_kg * self.pure_air_caloric_cp_J_kg_K(gas_temperature_K) + vapour_mass * self.nh3_low_pressure_caloric_cp_J_kg_K(gas_temperature_K)
        return [(heat_per_rate - (props["h_v"] - props["h_l"])) / ((1.0 - x) * props["cp_l"]), self.initial_liquid_mass_kg * inverse_rate, self.initial_liquid_mass_kg * (props["h_v"] - self.nh3_low_pressure_caloric_enthalpy_J_kg(gas_temperature_K) - heat_per_rate) / capacity]
