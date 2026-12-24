"""Independent precision control for the fixed-air subcooled candidate.

The base candidate is preserved. This subclass changes only numerical root and
ledger acceptance: each liquid/gas inversion requires both a temperature-width
limit and an enthalpy residual scaled to the actual finite system energy. It
does not reset, correct, or redistribute energy.
"""
from __future__ import annotations

import math

from CoolProp.CoolProp import PropsSI
from finite_carrier_dry_nh3_air import FiniteCarrierDryNH3Drop, FiniteCarrierScopeError, FiniteCarrierState, StepRefinementRequired


class FiniteCarrierDryNH3DropPrecisionV2(FiniteCarrierDryNH3Drop):
    def __init__(self, *args, root_temperature_tolerance_K: float = 1e-10,
                 root_energy_relative_tolerance: float = 1e-11,
                 ledger_energy_relative_tolerance: float = 1e-9, **kwargs):
        if (not all(math.isfinite(v) and v > 0.0 for v in (root_temperature_tolerance_K,
                                                            root_energy_relative_tolerance,
                                                            ledger_energy_relative_tolerance))):
            raise FiniteCarrierScopeError("WITHHELD_PRECISION_CONTROL_RANGE")
        self.root_temperature_tolerance_K = root_temperature_tolerance_K
        self.root_energy_relative_tolerance = root_energy_relative_tolerance
        self.ledger_energy_relative_tolerance = ledger_energy_relative_tolerance
        super().__init__(*args, **kwargs)

    def _energy_scale(self) -> float:
        # No absolute joule floor: a smaller finite droplet carries a smaller
        # admissible residual. The initial ledger is nonzero for admissible air.
        return abs(self.initial_total_enthalpy_J)

    def _bisect(self, function, low: float, high: float, *, label: str) -> float:
        f_low, f_high = function(low), function(high)
        if not math.isfinite(f_low) or not math.isfinite(f_high) or f_low * f_high > 0:
            raise FiniteCarrierScopeError(f"WITHHELD_{label}_ENERGY_ROOT")
        residual_limit = self.root_energy_relative_tolerance * self._energy_scale()
        for _ in range(180):
            mid = (low + high) / 2.0
            f_mid = function(mid)
            if not math.isfinite(f_mid):
                raise FiniteCarrierScopeError(f"WITHHELD_{label}_ENERGY_ROOT")
            if abs(f_mid) <= residual_limit and high-low <= self.root_temperature_tolerance_K:
                return mid
            if f_low * f_mid <= 0.0:
                high, f_high = mid, f_mid
            else:
                low, f_low = mid, f_mid
        mid = (low + high) / 2.0
        if abs(function(mid)) <= residual_limit and high-low <= self.root_temperature_tolerance_K:
            return mid
        raise FiniteCarrierScopeError(f"WITHHELD_{label}_PRECISION_ROOT_LIMIT")

    def step(self, dt_s: float) -> dict:
        if not math.isfinite(dt_s) or dt_s <= 0:
            raise FiniteCarrierScopeError("positive finite step required")
        old = self.state; transfer = self.transfer(old)
        dm = transfer["mass_rate_kg_s"] * dt_s
        if not 0 <= dm < old.liquid_mass_kg:
            raise StepRefinementRequired("mass step consumes whole droplet")
        if dm > 0.1 * old.liquid_mass_kg:
            raise StepRefinementRequired("mass fraction step exceeds 0.1")
        q = transfer["heat_rate_W"] * dt_s
        old_liquid_h = self.interface(old.liquid_temperature_K).liquid_enthalpy_J_kg
        interfacial_h = self.interface(old.liquid_temperature_K).vapour_enthalpy_J_kg
        new_liquid_mass = old.liquid_mass_kg-dm
        liquid_target = old.liquid_mass_kg*old_liquid_h+q-dm*interfacial_h
        liquid_temperature = self._bisect(
            lambda temperature: new_liquid_mass*self.interface(temperature).liquid_enthalpy_J_kg-liquid_target,
            self.triple_temperature_K+1e-6,
            float(PropsSI("T", "P", self.pressure_Pa-self.minimum_subcooling_pressure_Pa, "Q", 0, "Ammonia"))-1e-7,
            label="LIQUID")
        new_vapour_mass = old.vapour_nh3_mass_kg+dm
        gas_target = self.gas_enthalpy_J(old.dry_air_mass_kg, old.vapour_nh3_mass_kg, old.gas_temperature_K)-q+dm*interfacial_h
        gas_temperature = self._bisect(
            lambda temperature: self.gas_enthalpy_J(old.dry_air_mass_kg,new_vapour_mass,temperature)-gas_target,
            200.0,350.0,label="GAS")
        new = FiniteCarrierState(old.time_s+dt_s,new_liquid_mass,liquid_temperature,old.dry_air_mass_kg,new_vapour_mass,gas_temperature)
        self._require_evaporation_admissible(new)
        total = self.total_enthalpy_J(new); residual = self.initial_total_enthalpy_J-total
        scale = max(abs(self.initial_total_enthalpy_J),abs(total))
        if abs(residual) > self.ledger_energy_relative_tolerance*scale:
            raise FiniteCarrierScopeError("WITHHELD_TOTAL_ENTHALPY_LEDGER")
        self.state = new
        return {"state": new, **transfer, "mass_increment_kg": dm, "interphase_heat_J": q,
                "interfacial_vapour_enthalpy_J_kg": interfacial_h, "total_enthalpy_residual_J": residual,
                "total_enthalpy_residual_normalized": residual/scale,
                "precision_controls": {"root_temperature_tolerance_K": self.root_temperature_tolerance_K,
                                       "root_energy_relative_tolerance": self.root_energy_relative_tolerance,
                                       "ledger_energy_relative_tolerance": self.ledger_energy_relative_tolerance}}
