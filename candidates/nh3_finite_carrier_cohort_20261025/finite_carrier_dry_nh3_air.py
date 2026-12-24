"""Finite dry-air carrier, isolated NH3 droplet screening candidate.

The carrier-air mass is an explicit input and remains fixed.  It is never
inferred from a droplet heat flux or from an atmospheric reservoir.  This is
an isobaric, well-mixed enthalpy-batch closure: pressure work is not separately
resolved, and fixed-volume/pressure-wave dynamics are outside scope.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import math

from CoolProp.CoolProp import PropsSI


NH3 = "Ammonia"
AIR = "Air"
M_NH3 = 0.01703052
M_AIR = 0.0289652
R_UNIVERSAL = 8.31446261815324
P_IDEAL_GAS_REFERENCE_PA = 100.0


class FiniteCarrierScopeError(ValueError):
    pass


class StepRefinementRequired(ValueError):
    pass


@dataclass(frozen=True)
class FiniteCarrierState:
    time_s: float
    liquid_mass_kg: float
    liquid_temperature_K: float
    dry_air_mass_kg: float
    vapour_nh3_mass_kg: float
    gas_temperature_K: float


@dataclass(frozen=True)
class NH3LiquidInterface:
    temperature_K: float
    liquid_density_kg_m3: float
    liquid_enthalpy_J_kg: float
    liquid_cp_J_kg_K: float
    surface_pressure_Pa: float
    vapour_enthalpy_J_kg: float


class FiniteCarrierDryNH3Drop:
    """Conservative liquid/gas enthalpy exchange with declared finite dry air.

    The gas uses an additive pure-component caloric reference closure at a
    prescribed constant total pressure; this is not an exact NH3--air mixture
    EOS.  NH3's low-pressure caloric reference is evaluated at 100 Pa; it is
    not a claim of an ideal-mixture enthalpy or a 100-Pa plume.  Surface phase
    equilibrium remains NH3 `Psat(T_liquid)` at the actual total P.
    """

    def __init__(self, *, liquid_temperature_K: float, diameter_m: float,
                 dry_air_mass_kg: float, gas_temperature_K: float,
                 pressure_Pa: float = 101325.0,
                 initial_vapour_nh3_mass_kg: float = 0.0,
                 diffusivity_ref_m2_s: float = 2.8e-5,
                 film_alpha: float = 1.0 / 3.0,
                 minimum_subcooling_pressure_Pa: float = 100.0):
        values = (liquid_temperature_K, diameter_m, dry_air_mass_kg, gas_temperature_K,
                  pressure_Pa, initial_vapour_nh3_mass_kg, diffusivity_ref_m2_s,
                  film_alpha, minimum_subcooling_pressure_Pa)
        if not all(math.isfinite(value) for value in values):
            raise FiniteCarrierScopeError("nonfinite finite-carrier input")
        if diameter_m <= 0 or dry_air_mass_kg <= 0 or initial_vapour_nh3_mass_kg < 0:
            raise FiniteCarrierScopeError("explicit positive dry-air mass and valid phase masses required")
        if diffusivity_ref_m2_s <= 0 or not 0 <= film_alpha <= 1:
            raise FiniteCarrierScopeError("invalid declared transport control")
        if not (8e4 <= pressure_Pa <= 2e5 and 200 <= gas_temperature_K <= 350):
            raise FiniteCarrierScopeError("WITHHELD_CARRIER_PROPERTY_RANGE")
        self.pressure_Pa = pressure_Pa
        self.diffusivity_ref_m2_s = diffusivity_ref_m2_s
        self.film_alpha = film_alpha
        self.minimum_subcooling_pressure_Pa = minimum_subcooling_pressure_Pa
        self.triple_temperature_K = float(PropsSI("Ttriple", NH3))
        self.critical_temperature_K = float(PropsSI("Tcrit", NH3))
        # Guard before querying liquid properties at the imposed carrier
        # pressure.  At (or extremely near) the saturation line CoolProp
        # deliberately rejects a T,P property call; this is a physical scope
        # decision, not a temperature perturbation to make the model run.
        initial_psat = float(PropsSI("P", "T", liquid_temperature_K, "Q", 0, NH3))
        if pressure_Pa - initial_psat <= minimum_subcooling_pressure_Pa:
            raise FiniteCarrierScopeError("WITHHELD_NEAR_SATURATION_REQUIRES_COUPLED_FLASH_ENTRY")
        interface = self.interface(liquid_temperature_K)
        liquid_mass = math.pi / 6.0 * interface.liquid_density_kg_m3 * diameter_m ** 3
        self.initial = FiniteCarrierState(0.0, liquid_mass, liquid_temperature_K,
                                          dry_air_mass_kg, initial_vapour_nh3_mass_kg,
                                          gas_temperature_K)
        self.state = self.initial
        self.initial_total_enthalpy_J = self.total_enthalpy_J(self.initial)
        self.rejected_step_attempts = 0
        self._require_evaporation_admissible(self.initial)

    def interface(self, temperature_K: float) -> NH3LiquidInterface:
        if not self.triple_temperature_K < temperature_K < self.critical_temperature_K:
            raise FiniteCarrierScopeError("WITHHELD_NH3_LIQUID_TEMPERATURE_BOUND")
        try:
            psat = float(PropsSI("P", "T", temperature_K, "Q", 0, NH3))
            return NH3LiquidInterface(
                temperature_K=temperature_K,
                liquid_density_kg_m3=float(PropsSI("Dmass", "T", temperature_K, "P", self.pressure_Pa, NH3)),
                liquid_enthalpy_J_kg=float(PropsSI("Hmass", "T", temperature_K, "P", self.pressure_Pa, NH3)),
                liquid_cp_J_kg_K=float(PropsSI("Cpmass", "T", temperature_K, "P", self.pressure_Pa, NH3)),
                surface_pressure_Pa=psat,
                vapour_enthalpy_J_kg=float(PropsSI("Hmass", "T", temperature_K, "Q", 1, NH3)),
            )
        except Exception as exc:
            raise FiniteCarrierScopeError(f"WITHHELD_COOLPROP_INTERFACE: {exc}") from exc

    @staticmethod
    def _pure_air_caloric_reference_enthalpy(temperature_K: float) -> float:
        # Pure dry-air reference at 101325 Pa, not an ideal-mixture assertion.
        return float(PropsSI("Hmass", "T", temperature_K, "P", 101325.0, AIR))

    @staticmethod
    def _nh3_low_pressure_caloric_reference_enthalpy(temperature_K: float) -> float:
        # A low-pressure pure-NH3 caloric reference avoids accidentally using
        # a subcooled pure-NH3 state at carrier pressure. It is not exact
        # ideal-gas or mixture-EOS thermodynamics.
        return float(PropsSI("Hmass", "T", temperature_K, "P", P_IDEAL_GAS_REFERENCE_PA, NH3))

    @classmethod
    def gas_enthalpy_J(cls, dry_air_mass_kg: float, vapour_nh3_mass_kg: float,
                        gas_temperature_K: float) -> float:
        return (dry_air_mass_kg * cls._pure_air_caloric_reference_enthalpy(gas_temperature_K)
                + vapour_nh3_mass_kg * cls._nh3_low_pressure_caloric_reference_enthalpy(gas_temperature_K))

    def total_enthalpy_J(self, state: FiniteCarrierState) -> float:
        return (state.liquid_mass_kg * self.interface(state.liquid_temperature_K).liquid_enthalpy_J_kg
                + self.gas_enthalpy_J(state.dry_air_mass_kg, state.vapour_nh3_mass_kg,
                                      state.gas_temperature_K))

    @staticmethod
    def bulk_nh3_mass_fraction(state: FiniteCarrierState) -> float:
        return state.vapour_nh3_mass_kg / (state.vapour_nh3_mass_kg + state.dry_air_mass_kg)

    @staticmethod
    def bulk_nh3_mole_fraction(state: FiniteCarrierState) -> float:
        n_nh3 = state.vapour_nh3_mass_kg / M_NH3
        n_air = state.dry_air_mass_kg / M_AIR
        return n_nh3 / (n_nh3 + n_air)

    def diameter_m(self, state: FiniteCarrierState | None = None) -> float:
        state = self.state if state is None else state
        if state.liquid_mass_kg <= 0:
            return 0.0
        density = self.interface(state.liquid_temperature_K).liquid_density_kg_m3
        return (6.0 * state.liquid_mass_kg / (math.pi * density)) ** (1.0 / 3.0)

    def _require_evaporation_admissible(self, state: FiniteCarrierState) -> None:
        surface = self.interface(state.liquid_temperature_K)
        if self.pressure_Pa - surface.surface_pressure_Pa <= self.minimum_subcooling_pressure_Pa:
            raise FiniteCarrierScopeError("WITHHELD_SURFACE_BOILING_OR_NEAR_SATURATION")
        y_s = surface.surface_pressure_Pa / self.pressure_Pa
        y_s_mass = y_s * M_NH3 / (y_s * M_NH3 + (1.0 - y_s) * M_AIR)
        if self.bulk_nh3_mass_fraction(state) >= y_s_mass:
            raise FiniteCarrierScopeError("WITHHELD_BULK_SATURATION_OR_CONDENSATION")

    def transfer(self, state: FiniteCarrierState | None = None) -> dict:
        state = self.state if state is None else state
        self._require_evaporation_admissible(state)
        surface = self.interface(state.liquid_temperature_K)
        d = self.diameter_m(state)
        y_s = surface.surface_pressure_Pa / self.pressure_Pa
        y_s_mass = y_s * M_NH3 / (y_s * M_NH3 + (1.0 - y_s) * M_AIR)
        y_bulk_mass = self.bulk_nh3_mass_fraction(state)
        film_temperature = state.liquid_temperature_K + self.film_alpha * (state.gas_temperature_K - state.liquid_temperature_K)
        if not 200 <= film_temperature <= 350:
            raise FiniteCarrierScopeError("WITHHELD_FILM_AIR_PROPERTY_RANGE")
        rho_air = float(PropsSI("Dmass", "T", film_temperature, "P", self.pressure_Pa, AIR))
        viscosity = float(PropsSI("VISCOSITY", "T", film_temperature, "P", self.pressure_Pa, AIR))
        conductivity = float(PropsSI("CONDUCTIVITY", "T", film_temperature, "P", self.pressure_Pa, AIR))
        cp_air = float(PropsSI("Cpmass", "T", film_temperature, "P", self.pressure_Pa, AIR))
        diffusivity = self.diffusivity_ref_m2_s * (film_temperature / 298.15) ** 1.75 * 101325.0 / self.pressure_Pa
        total_mass = state.dry_air_mass_kg + state.vapour_nh3_mass_kg
        mole_mass = total_mass / (state.dry_air_mass_kg / M_AIR + state.vapour_nh3_mass_kg / M_NH3)
        rho_ideal_mixture = self.pressure_Pa * mole_mass / (R_UNIVERSAL * state.gas_temperature_K)
        # No-slip isolated-drop limit: Re=0 and Sh=Nu=2.  A finite carrier
        # changes the bulk mass fraction; no entrainment/velocity is inferred.
        sh = nu = 2.0
        b_mass = (y_s_mass - y_bulk_mass) / (1.0 - y_s_mass)
        if b_mass <= 0:
            raise FiniteCarrierScopeError("WITHHELD_BULK_SATURATION_OR_CONDENSATION")
        mass_rate = math.pi * d * rho_ideal_mixture * diffusivity * sh * math.log1p(b_mass)
        heat_rate = math.pi * d * conductivity * nu * (state.gas_temperature_K - state.liquid_temperature_K)
        return {"mass_rate_kg_s": mass_rate, "heat_rate_W": heat_rate, "diameter_m": d,
                "surface_pressure_Pa": surface.surface_pressure_Pa, "surface_mass_fraction": y_s_mass,
                "bulk_mass_fraction": y_bulk_mass, "bulk_mole_fraction": self.bulk_nh3_mole_fraction(state),
                "spalding_mass": b_mass, "film_temperature_K": film_temperature,
                "ideal_mixture_density_kg_m3": rho_ideal_mixture, "diffusivity_m2_s": diffusivity,
                "air_cp_J_kg_K": cp_air, "air_viscosity_Pa_s": viscosity,
                "air_conductivity_W_m_K": conductivity, "sh": sh, "nu": nu}

    @staticmethod
    def _bisect(function, low: float, high: float, *, label: str) -> float:
        f_low, f_high = function(low), function(high)
        if not math.isfinite(f_low) or not math.isfinite(f_high) or f_low * f_high > 0:
            raise FiniteCarrierScopeError(f"WITHHELD_{label}_ENERGY_ROOT")
        for _ in range(120):
            mid = (low + high) / 2.0
            f_mid = function(mid)
            if abs(f_mid) <= max(1e-10, max(abs(f_low), abs(f_high), 1.0) * 1e-12):
                return mid
            if f_low * f_mid <= 0:
                high, f_high = mid, f_mid
            else:
                low, f_low = mid, f_mid
        return (low + high) / 2.0

    def step(self, dt_s: float) -> dict:
        if not math.isfinite(dt_s) or dt_s <= 0:
            raise FiniteCarrierScopeError("positive finite step required")
        old = self.state
        transfer = self.transfer(old)
        dm = transfer["mass_rate_kg_s"] * dt_s
        if not 0 <= dm < old.liquid_mass_kg:
            raise StepRefinementRequired("mass step consumes whole droplet")
        if dm > 0.1 * old.liquid_mass_kg:
            raise StepRefinementRequired("mass fraction step exceeds 0.1")
        q = transfer["heat_rate_W"] * dt_s
        old_liquid_h = self.interface(old.liquid_temperature_K).liquid_enthalpy_J_kg
        interfacial_h = self.interface(old.liquid_temperature_K).vapour_enthalpy_J_kg
        new_liquid_mass = old.liquid_mass_kg - dm
        liquid_target = old.liquid_mass_kg * old_liquid_h + q - dm * interfacial_h
        liquid_temperature = self._bisect(
            lambda temperature: new_liquid_mass * self.interface(temperature).liquid_enthalpy_J_kg - liquid_target,
            self.triple_temperature_K + 1e-6,
            float(PropsSI("T", "P", self.pressure_Pa - self.minimum_subcooling_pressure_Pa, "Q", 0, NH3)) - 1e-7,
            label="LIQUID",
        )
        new_vapour_mass = old.vapour_nh3_mass_kg + dm
        gas_target = self.gas_enthalpy_J(old.dry_air_mass_kg, old.vapour_nh3_mass_kg, old.gas_temperature_K) - q + dm * interfacial_h
        gas_temperature = self._bisect(
            lambda temperature: self.gas_enthalpy_J(old.dry_air_mass_kg, new_vapour_mass, temperature) - gas_target,
            200.0, 350.0, label="GAS")
        new = FiniteCarrierState(old.time_s + dt_s, new_liquid_mass, liquid_temperature,
                                 old.dry_air_mass_kg, new_vapour_mass, gas_temperature)
        self._require_evaporation_admissible(new)
        total = self.total_enthalpy_J(new)
        residual = self.initial_total_enthalpy_J - total
        scale = max(abs(self.initial_total_enthalpy_J), abs(total), 1.0)
        if abs(residual) > 1e-8 * scale:
            raise FiniteCarrierScopeError("WITHHELD_TOTAL_ENTHALPY_LEDGER")
        self.state = new
        return {"state": new, **transfer, "mass_increment_kg": dm, "interphase_heat_J": q,
                "interfacial_vapour_enthalpy_J_kg": interfacial_h, "total_enthalpy_residual_J": residual,
                "total_enthalpy_residual_normalized": residual / scale,
                "pressure_work_closure": "constant-pressure enthalpy ledger; boundary work not separately resolved"}

    def run(self, *, until_s: float, maximum_dt_s: float) -> dict:
        if not math.isfinite(until_s) or until_s <= 0 or not math.isfinite(maximum_dt_s) or maximum_dt_s <= 0:
            raise FiniteCarrierScopeError("positive finite run controls required")
        rows = []
        while self.state.time_s < until_s - 1e-14:
            dt = min(maximum_dt_s, until_s - self.state.time_s)
            while True:
                try:
                    row = self.step(dt)
                    break
                except StepRefinementRequired:
                    self.rejected_step_attempts += 1
                    dt *= 0.5
                    if dt < 1e-12:
                        raise FiniteCarrierScopeError("WITHHELD_TIME_REFINEMENT_LIMIT")
                except FiniteCarrierScopeError as exc:
                    return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "reason": str(exc),
                            "initial": asdict(self.initial), "last_valid": asdict(self.state), "rows": rows,
                            "rejected_step_attempts": self.rejected_step_attempts,
                            "recipient_qualified": False, "physical_validation": False}
            rows.append({key: value for key, value in row.items() if key != "state"} | asdict(self.state))
        return {"status": "COMPLETED_FINITE_CARRIER_SCREEN_NOT_RECIPIENT_VALIDATED",
                "initial": asdict(self.initial), "final": asdict(self.state), "rows": rows,
                "total_enthalpy_residual_J": self.initial_total_enthalpy_J - self.total_enthalpy_J(self.state),
                "rejected_step_attempts": self.rejected_step_attempts,
                "carrier_air_mass_predicted": False, "water_mass_kg": 0.0,
                "recipient_qualified": False, "physical_validation": False,
                "scope": "Explicit finite dry carrier, ideal-mixture caloric closure, no water, no pressure dynamics, no condensation, no recipient handoff"}
