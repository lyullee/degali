"""Mass-fraction-coordinate reference for an exactly saturated NH3 drop.

The entry state is *exactly* ``T_sat(P)``.  It is not temperature-nudged.
At x=0 the singular transfer model is represented by its analytic inverse-rate
limit: dt/dx = Q/mdot = 0.  This is only a derivative at one mathematical
endpoint; the solved temperature is continuous and finite-x evolution has
positive elapsed time.  It does not model a finite temperature jump, nozzle,
pressure wave, or a two-phase near-field.

The finite carrier is explicit: dry-air mass is fixed, NH3 vapour inventory
and the common gas temperature evolve.  Gas caloric properties are an
additive pure-component reference closure, while the mixture density used in
the transfer law is an ideal-mixture approximation.  They are deliberately
not described as an exact NH3--air mixture EOS.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import math

from CoolProp import AbstractState, PT_INPUTS, QT_INPUTS, iphase_liquid
from CoolProp.CoolProp import PropsSI
from scipy.integrate import solve_ivp


NH3 = "Ammonia"
AIR = "Air"
M_NH3 = 0.01703052
M_AIR = 0.0289652
R_UNIVERSAL = 8.31446261815324
NH3_LOW_PRESSURE_CALORIC_REFERENCE_PA = 100.0


class SaturatedEntryScopeError(ValueError):
    pass


@dataclass(frozen=True)
class SaturatedFiniteCarrierState:
    released_fraction: float
    time_s: float
    liquid_temperature_K: float
    gas_temperature_K: float
    liquid_mass_kg: float
    vapour_nh3_mass_kg: float
    generated_vapour_nh3_mass_kg: float
    primary_vapour_nh3_mass_kg: float
    dry_air_mass_kg: float


class SaturatedEntryFiniteCarrierReference:
    """Continuous additional-evaporated-liquid fraction x=m_generated/m_liquid,0 reference.

    The fraction excludes flash-primary vapour. The supplied carrier mass applies to one declared unit droplet.  A flash
    bin may be mapped only through a separately supplied droplet diameter and
    carrier allocation; neither is inferred here.
    """

    def __init__(self, *, pressure_Pa: float, diameter_m: float,
                 dry_air_mass_kg: float, gas_temperature_K: float,
                 initial_primary_vapour_nh3_mass_kg: float = 0.0,
                 initial_primary_vapour_enthalpy_J: float = 0.0,
                 initial_gas_temperature_root_tolerance_K: float = 1e-10,
                 diffusivity_ref_m2_s: float = 2.8e-5,
                 film_alpha: float = 1.0 / 3.0,
                 mass_transfer_multiplier: float = 1.0,
                 heat_transfer_multiplier: float = 1.0):
        values = (pressure_Pa, diameter_m, dry_air_mass_kg, gas_temperature_K,
                  diffusivity_ref_m2_s, film_alpha, mass_transfer_multiplier,
                  heat_transfer_multiplier, initial_primary_vapour_nh3_mass_kg,
                  initial_primary_vapour_enthalpy_J, initial_gas_temperature_root_tolerance_K)
        if not all(math.isfinite(value) for value in values):
            raise SaturatedEntryScopeError("nonfinite saturated-entry input")
        if not (8e4 <= pressure_Pa <= 2e5 and diameter_m > 0 and dry_air_mass_kg > 0
                and 200 <= gas_temperature_K <= 350 and diffusivity_ref_m2_s > 0
                and 0 <= film_alpha <= 1 and mass_transfer_multiplier > 0
                and heat_transfer_multiplier > 0 and initial_primary_vapour_nh3_mass_kg >= 0):
            raise SaturatedEntryScopeError("WITHHELD_SATURATED_ENTRY_INPUT_RANGE")
        self.pressure_Pa = pressure_Pa
        self.diameter_m0 = diameter_m
        self.dry_air_mass_kg = dry_air_mass_kg
        self.gas_temperature0_K = gas_temperature_K
        self.air_reference_temperature_K = gas_temperature_K
        self.initial_primary_vapour_nh3_mass_kg = initial_primary_vapour_nh3_mass_kg
        self.initial_primary_vapour_enthalpy_J = initial_primary_vapour_enthalpy_J
        if initial_gas_temperature_root_tolerance_K <= 0:
            raise SaturatedEntryScopeError("positive initial gas-temperature root tolerance required")
        self.initial_gas_temperature_root_tolerance_K = initial_gas_temperature_root_tolerance_K
        self.diffusivity_ref_m2_s = diffusivity_ref_m2_s
        self.film_alpha = film_alpha
        self.mass_transfer_multiplier = mass_transfer_multiplier
        self.heat_transfer_multiplier = heat_transfer_multiplier
        self.triple_temperature_K = float(PropsSI("Ttriple", NH3))
        self.tsat_K = float(PropsSI("T", "P", pressure_Pa, "Q", 0, NH3))
        self._liquid = AbstractState("HEOS", NH3)
        self._liquid.specify_phase(iphase_liquid)
        self._vapour = AbstractState("HEOS", NH3)
        initial_props = self.liquid_interface(self.tsat_K)
        self.initial_liquid_mass_kg = math.pi / 6.0 * initial_props["rho_l"] * diameter_m ** 3
        self.initial_gas_target_enthalpy_J = (dry_air_mass_kg * self.pure_air_caloric_enthalpy_J_kg(gas_temperature_K)
                                              + initial_primary_vapour_enthalpy_J)
        self.gas_temperature0_K = self._solve_initial_common_gas_temperature()
        self.initial_gas_enthalpy_root_residual_J = (self.gas_enthalpy_J(self.initial_primary_vapour_nh3_mass_kg, self.gas_temperature0_K)
                                                     - self.initial_gas_target_enthalpy_J)
        self._require_bulk_gas_undersaturated(0.0, self.gas_temperature0_K)
        self.initial_total_enthalpy_J = self.initial_liquid_mass_kg * initial_props["h_l"] + self.initial_gas_target_enthalpy_J

    def _solve_initial_common_gas_temperature(self) -> float:
        if self.initial_primary_vapour_nh3_mass_kg == 0.0:
            if self.initial_primary_vapour_enthalpy_J != 0.0:
                raise SaturatedEntryScopeError("primary-vapour energy supplied without primary-vapour mass")
            return self.air_reference_temperature_K
        def residual(temperature_K: float) -> float:
            return self.gas_enthalpy_J(self.initial_primary_vapour_nh3_mass_kg, temperature_K) - self.initial_gas_target_enthalpy_J
        low, high = 200.0, 350.0
        low_residual, high_residual = residual(low), residual(high)
        if low_residual * high_residual > 0:
            raise SaturatedEntryScopeError("WITHHELD_PRIMARY_VAPOUR_GAS_ENERGY_ROOT")
        for _ in range(120):
            mid = (low + high) / 2.0
            mid_residual = residual(mid)
            # This is a temperature-root criterion.  It does not use a fixed
            # joule floor, whose meaning would loosen as the unit mass falls
            # with d^3 for small droplets.
            if high - low <= self.initial_gas_temperature_root_tolerance_K:
                return mid
            if low_residual * mid_residual <= 0:
                high, high_residual = mid, mid_residual
            else:
                low, low_residual = mid, mid_residual
        return (low + high) / 2.0

    def liquid_interface(self, temperature_K: float) -> dict:
        if not self.triple_temperature_K < temperature_K <= self.tsat_K:
            raise SaturatedEntryScopeError("WITHHELD_LIQUID_TEMPERATURE_BOUND")
        try:
            # Explicit liquid-phase PT update is well-defined at the exact
            # saturation endpoint and cp is the derivative of this h(T,P).
            self._liquid.update(PT_INPUTS, self.pressure_Pa, temperature_K)
            self._vapour.update(QT_INPUTS, 1.0, temperature_K)
            return {"rho_l": self._liquid.rhomass(), "h_l": self._liquid.hmass(),
                    "cp_l": self._liquid.cpmass(), "h_v": self._vapour.hmass(),
                    "psat": self._vapour.p()}
        except Exception as exc:
            raise SaturatedEntryScopeError(f"WITHHELD_COOLPROP_LIQUID_INTERFACE: {exc}") from exc

    def pure_air_caloric_enthalpy_J_kg(self, temperature_K: float) -> float:
        # A pure-dry-air reference at the declared total pressure; it is not
        # an ideal-mixture or partial-pressure property assertion.
        return float(PropsSI("Hmass", "T", temperature_K, "P", self.pressure_Pa, AIR))

    def pure_air_caloric_cp_J_kg_K(self, temperature_K: float) -> float:
        return float(PropsSI("Cpmass", "T", temperature_K, "P", self.pressure_Pa, AIR))

    @staticmethod
    def nh3_low_pressure_caloric_enthalpy_J_kg(temperature_K: float) -> float:
        return float(PropsSI("Hmass", "T", temperature_K, "P", NH3_LOW_PRESSURE_CALORIC_REFERENCE_PA, NH3))

    @staticmethod
    def nh3_low_pressure_caloric_cp_J_kg_K(temperature_K: float) -> float:
        return float(PropsSI("Cpmass", "T", temperature_K, "P", NH3_LOW_PRESSURE_CALORIC_REFERENCE_PA, NH3))

    def gas_enthalpy_J(self, vapour_nh3_mass_kg: float, gas_temperature_K: float) -> float:
        return (self.dry_air_mass_kg * self.pure_air_caloric_enthalpy_J_kg(gas_temperature_K)
                + vapour_nh3_mass_kg * self.nh3_low_pressure_caloric_enthalpy_J_kg(gas_temperature_K))

    def diameter_m(self, x: float, temperature_K: float) -> float:
        props = self.liquid_interface(temperature_K)
        return (6.0 * self.initial_liquid_mass_kg * (1.0 - x) / (math.pi * props["rho_l"])) ** (1.0 / 3.0)

    def bulk_mass_fraction(self, x: float) -> float:
        vapour = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        return vapour / (vapour + self.dry_air_mass_kg)

    def bulk_gas_nh3_partial_pressure_Pa(self, x: float) -> float:
        """Ideal-mixture screening partial pressure for the bulk gas only."""
        vapour = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        n_nh3 = vapour / M_NH3
        n_air = self.dry_air_mass_kg / M_AIR
        return self.pressure_Pa * n_nh3 / (n_nh3 + n_air)

    def bulk_gas_saturation_margin_Pa(self, x: float, gas_temperature_K: float) -> float:
        psat = float(PropsSI("P", "T", gas_temperature_K, "Q", 0, NH3))
        return psat - self.bulk_gas_nh3_partial_pressure_Pa(x)

    def _require_bulk_gas_undersaturated(self, x: float, gas_temperature_K: float) -> None:
        margin = self.bulk_gas_saturation_margin_Pa(x, gas_temperature_K)
        if margin < 0.0:
            raise SaturatedEntryScopeError("WITHHELD_BULK_GAS_SUPERSATURATION")

    def transfer(self, x: float, liquid_temperature_K: float, gas_temperature_K: float) -> dict:
        self._require_bulk_gas_undersaturated(x, gas_temperature_K)
        props = self.liquid_interface(liquid_temperature_K)
        if liquid_temperature_K == self.tsat_K:
            # The exact saturated endpoint has y_s=1 and an infinite Spalding
            # flux; only the analytic ratios used by rhs() are admissible.
            return {"mass_rate_kg_s": math.inf, "heat_rate_W": self.heat_transfer_multiplier * math.pi * self.diameter_m(x, liquid_temperature_K)
                    * float(PropsSI("CONDUCTIVITY", "T", liquid_temperature_K + self.film_alpha * (gas_temperature_K - liquid_temperature_K), "P", self.pressure_Pa, AIR))
                    * 2.0 * (gas_temperature_K - liquid_temperature_K), **props}
        y_s = props["psat"] / self.pressure_Pa
        y_s_mass = y_s * M_NH3 / (y_s * M_NH3 + (1.0 - y_s) * M_AIR)
        y_bulk = self.bulk_mass_fraction(x)
        if y_bulk >= y_s_mass:
            raise SaturatedEntryScopeError("WITHHELD_BULK_SATURATION_OR_CONDENSATION")
        film_temperature = liquid_temperature_K + self.film_alpha * (gas_temperature_K - liquid_temperature_K)
        if not 200 <= film_temperature <= 350:
            raise SaturatedEntryScopeError("WITHHELD_FILM_AIR_PROPERTY_RANGE")
        conductivity = float(PropsSI("CONDUCTIVITY", "T", film_temperature, "P", self.pressure_Pa, AIR))
        diffusivity = self.diffusivity_ref_m2_s * (film_temperature / 298.15) ** 1.75 * 101325.0 / self.pressure_Pa
        vapour_mass = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        mixture_molar_mass = (vapour_mass + self.dry_air_mass_kg) / (vapour_mass / M_NH3 + self.dry_air_mass_kg / M_AIR)
        rho_ideal_mixture = self.pressure_Pa * mixture_molar_mass / (R_UNIVERSAL * gas_temperature_K)
        d = self.diameter_m(x, liquid_temperature_K)
        b_mass = (y_s_mass - y_bulk) / (1.0 - y_s_mass)
        rate = self.mass_transfer_multiplier * math.pi * d * rho_ideal_mixture * diffusivity * 2.0 * math.log1p(b_mass)
        heat = self.heat_transfer_multiplier * math.pi * d * conductivity * 2.0 * (gas_temperature_K - liquid_temperature_K)
        return {"mass_rate_kg_s": rate, "heat_rate_W": heat, "surface_mass_fraction": y_s_mass,
                "bulk_mass_fraction": y_bulk, "spalding_mass": b_mass, "film_temperature_K": film_temperature,
                "ideal_mixture_density_kg_m3": rho_ideal_mixture, **props}

    def rhs(self, x: float, values: list[float]) -> list[float]:
        liquid_temperature_K, _time_s, gas_temperature_K = values
        props = self.liquid_interface(liquid_temperature_K)
        self._require_bulk_gas_undersaturated(x, gas_temperature_K)
        if liquid_temperature_K == self.tsat_K:
            inverse_rate = heat_per_rate = 0.0
        else:
            transfer = self.transfer(x, liquid_temperature_K, gas_temperature_K)
            inverse_rate = 1.0 / transfer["mass_rate_kg_s"]
            heat_per_rate = transfer["heat_rate_W"] / transfer["mass_rate_kg_s"]
        vapour_mass = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x
        gas_capacity = (self.dry_air_mass_kg * self.pure_air_caloric_cp_J_kg_K(gas_temperature_K)
                        + vapour_mass * self.nh3_low_pressure_caloric_cp_J_kg_K(gas_temperature_K))
        return [
            (heat_per_rate - (props["h_v"] - props["h_l"])) / ((1.0 - x) * props["cp_l"]),
            self.initial_liquid_mass_kg * inverse_rate,
            self.initial_liquid_mass_kg * (props["h_v"] - self.nh3_low_pressure_caloric_enthalpy_J_kg(gas_temperature_K) - heat_per_rate) / gas_capacity,
        ]

    def state(self, x: float, values: list[float]) -> SaturatedFiniteCarrierState:
        liquid_temperature_K, time_s, gas_temperature_K = values
        return SaturatedFiniteCarrierState(x, time_s, liquid_temperature_K, gas_temperature_K,
                                           self.initial_liquid_mass_kg * (1.0 - x),
                                           self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x,
                                           self.initial_liquid_mass_kg * x,
                                           self.initial_primary_vapour_nh3_mass_kg, self.dry_air_mass_kg)

    def homogeneous_equilibrium_liquid_state(self) -> dict:
        """Dry, liquid-retaining HE reference for an R1003-style limit check.

        This is not a separate HE dispersion model.  It solves the same
        declared caloric ledger with common liquid/gas temperature and an
        NH3 surface/bulk equilibrium constraint.  If equilibrium requires all
        liquid to disappear, it is deliberately withheld until an explicit
        finite-extinction/tail closure is available.
        """
        def x_from_surface_equilibrium(temperature_K: float) -> float:
            props = self.liquid_interface(temperature_K)
            y = props["psat"] / self.pressure_Pa
            required_vapour = self.dry_air_mass_kg * y / (1.0 - y) * M_NH3 / M_AIR
            return (required_vapour - self.initial_primary_vapour_nh3_mass_kg) / self.initial_liquid_mass_kg
        def residual(temperature_K: float) -> float:
            x = x_from_surface_equilibrium(temperature_K)
            props = self.liquid_interface(temperature_K)
            return (self.initial_liquid_mass_kg * (1.0 - x) * props["h_l"]
                    + self.gas_enthalpy_J(self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg * x, temperature_K)
                    - self.initial_total_enthalpy_J)
        lower, upper = self.triple_temperature_K + 1e-4, self.tsat_K - 1e-4
        probe = []
        for index in range(401):
            temperature = lower + (upper - lower) * index / 400.0
            x = x_from_surface_equilibrium(temperature)
            if 0.0 <= x < 1.0:
                probe.append((temperature, residual(temperature), x))
        brackets = [(left, right) for left, right in zip(probe, probe[1:]) if left[1] * right[1] <= 0.0]
        if len(brackets) != 1:
            raise SaturatedEntryScopeError("WITHHELD_HE_REQUIRES_FINITE_EXTINCTION_OR_UNIQUE_LIQUID_EQUILIBRIUM")
        low, high = brackets[0][0][0], brackets[0][1][0]
        temperature = None
        for _ in range(120):
            mid = (low + high) / 2.0
            if abs(residual(mid)) <= 1e-10:
                temperature = mid
                break
            if residual(low) * residual(mid) <= 0.0:
                high = mid
            else:
                low = mid
        if temperature is None:
            temperature = (low + high) / 2.0
        x = x_from_surface_equilibrium(temperature)
        state = self.state(x, [temperature, math.nan, temperature])
        total = state.liquid_mass_kg * self.liquid_interface(temperature)["h_l"] + self.gas_enthalpy_J(state.vapour_nh3_mass_kg, temperature)
        state_record = asdict(state)
        state_record["time_s"] = None  # Equilibrium reference is not a time-resolved result.
        return {"status": "HE_LIQUID_EQUILIBRIUM_REFERENCE_NOT_PHYSICALLY_VALIDATED", "state": state_record,
                "total_enthalpy_residual_J": self.initial_total_enthalpy_J - total,
                "common_temperature_K": temperature, "released_fraction": x,
                "scope": "Liquid-retaining dry HE limit only; all-vapour equilibrium needs explicit finite-extinction/tail closure."}

    def _solve_all_vapour_gas_temperature(self) -> float:
        vapour_mass = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg
        def residual(temperature_K: float) -> float:
            return self.gas_enthalpy_J(vapour_mass, temperature_K) - self.initial_total_enthalpy_J
        low, high = 200.0, 350.0
        low_value, high_value = residual(low), residual(high)
        if low_value * high_value > 0:
            raise SaturatedEntryScopeError("WITHHELD_FINITE_EXTINCTION_GAS_ENERGY_ROOT")
        for _ in range(120):
            mid = (low + high) / 2.0
            mid_value = residual(mid)
            if high - low <= self.initial_gas_temperature_root_tolerance_K:
                return mid
            if low_value * mid_value <= 0:
                high, high_value = mid, mid_value
            else:
                low, low_value = mid, mid_value
        return (low + high) / 2.0

    def homogeneous_equilibrium_phase_branch(self) -> dict:
        """Classify the declared dry HE endpoint before an extinction tail.

        A liquid-retaining equilibrium takes priority.  Only when none exists
        and the all-gas energy root is undersaturated is an all-gas branch
        admitted.  This classifier is a phase-architecture guard, not a
        claim that the transient droplet trajectory is homogeneous equilibrium.
        """
        try:
            liquid = self.homogeneous_equilibrium_liquid_state()
            return {"phase_branch": "LIQUID_RETAINING_HE", "liquid_equilibrium": liquid,
                    "physical_validation": False}
        except SaturatedEntryScopeError as liquid_error:
            if "FINITE_EXTINCTION_OR_UNIQUE_LIQUID_EQUILIBRIUM" not in str(liquid_error):
                raise
        gas_temperature_K = self._solve_all_vapour_gas_temperature()
        margin = self.bulk_gas_saturation_margin_Pa(1.0, gas_temperature_K)
        if margin < 0.0:
            raise SaturatedEntryScopeError("WITHHELD_HE_ALL_GAS_BULK_SUPERSATURATION")
        return {"phase_branch": "ALL_GAS_HE", "all_gas_temperature_K": gas_temperature_K,
                "all_gas_bulk_saturation_margin_Pa": margin,
                "physical_validation": False}

    def _finite_extinction_tail(self, x_start: float, values: list[float]) -> dict:
        """Declared local-asymptotic tail from a nonzero residual liquid mass.

        With m_dot=B(1-x)^(1/3) at the endpoint, integration gives
        dt_tail=3*m0*(1-x_start)^(2/3)/(2B).  B is evaluated at the declared
        tail start; the remaining liquid is then transferred explicitly to
        NH3 vapour and the all-gas temperature is solved from total enthalpy.
        """
        liquid_temperature_K, time_s, gas_temperature_K = values
        phase_branch = self.homogeneous_equilibrium_phase_branch()
        if phase_branch["phase_branch"] != "ALL_GAS_HE":
            raise SaturatedEntryScopeError("WITHHELD_TAIL_CONFLICTS_LIQUID_RETAINING_HE_BRANCH")
        delta = 1.0 - x_start
        transfer = self.transfer(x_start, liquid_temperature_K, gas_temperature_K)
        coefficient = transfer["mass_rate_kg_s"] / delta ** (1.0 / 3.0)
        if not math.isfinite(coefficient) or coefficient <= 0.0:
            raise SaturatedEntryScopeError("WITHHELD_FINITE_EXTINCTION_TAIL_RATE")
        tail_time_s = 1.5 * self.initial_liquid_mass_kg * delta ** (2.0 / 3.0) / coefficient
        all_gas_temperature_K = phase_branch["all_gas_temperature_K"]
        self._require_bulk_gas_undersaturated(1.0, all_gas_temperature_K)
        final_vapour = self.initial_primary_vapour_nh3_mass_kg + self.initial_liquid_mass_kg
        residual = self.initial_total_enthalpy_J - self.gas_enthalpy_J(final_vapour, all_gas_temperature_K)
        return {"liquid_extinction_time_s": time_s + tail_time_s, "tail_duration_s": tail_time_s,
                "tail_start_released_fraction": x_start, "tail_start_liquid_mass_kg": self.initial_liquid_mass_kg * delta,
                "tail_rate_coefficient_kg_s": coefficient, "all_gas_temperature_K": all_gas_temperature_K,
                "final_vapour_nh3_mass_kg": final_vapour, "total_enthalpy_residual_J": residual,
                "bulk_gas_saturation_margin_Pa": self.bulk_gas_saturation_margin_Pa(1.0, all_gas_temperature_K),
                "he_phase_branch": phase_branch}

    def run(self, *, until_s: float, rtol: float = 2.5e-9, max_fraction_step: float = 1e-4,
            equilibrium_temperature_tolerance_K: float | None = None,
            tail_liquid_fraction: float = 1e-8) -> dict:
        if not all(math.isfinite(value) and value > 0 for value in (until_s, rtol, max_fraction_step)):
            raise SaturatedEntryScopeError("positive finite saturated-entry controls required")
        if not math.isfinite(tail_liquid_fraction) or not 0.0 < tail_liquid_fraction < 1.0:
            raise SaturatedEntryScopeError("tail liquid fraction must be finite and in (0,1)")
        tail_start = 1.0 - tail_liquid_fraction
        def reaches_time(_x: float, values: list[float]) -> float:
            return values[1] - until_s
        reaches_time.terminal = True
        reaches_time.direction = 1
        def reaches_bulk_saturation(x: float, values: list[float]) -> float:
            props = self.liquid_interface(values[0])
            y_s = props["psat"] / self.pressure_Pa
            y_s_mass = y_s * M_NH3 / (y_s * M_NH3 + (1.0 - y_s) * M_AIR)
            return y_s_mass - self.bulk_mass_fraction(x)
        reaches_bulk_saturation.terminal = True
        reaches_bulk_saturation.direction = -1
        events = [reaches_time, reaches_bulk_saturation]
        if equilibrium_temperature_tolerance_K is not None:
            if not math.isfinite(equilibrium_temperature_tolerance_K) or equilibrium_temperature_tolerance_K <= 0:
                raise SaturatedEntryScopeError("positive finite equilibrium-temperature tolerance required")
            def reaches_near_thermal_equilibrium(_x: float, values: list[float]) -> float:
                return abs(values[2] - values[0]) - equilibrium_temperature_tolerance_K
            reaches_near_thermal_equilibrium.terminal = True
            reaches_near_thermal_equilibrium.direction = -1
            events.append(reaches_near_thermal_equilibrium)
        initial_record = asdict(self.state(0.0, [self.tsat_K, 0.0, self.gas_temperature0_K]))
        try:
            solution = solve_ivp(self.rhs, (0.0, tail_start), [self.tsat_K, 0.0, self.gas_temperature0_K],
                                 method="DOP853", rtol=rtol, atol=(rtol, rtol * 1e-4, rtol),
                                 max_step=max_fraction_step, events=tuple(events))
        except SaturatedEntryScopeError as exc:
            return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": str(exc),
                    "initial": initial_record, "temperature_nudge_applied": False,
                    "carrier_air_mass_predicted": False, "recipient_qualified": False,
                    "physical_validation": False,
                    "scope": "No result emitted after a bulk-saturation/condensation or property scope boundary."}
        if not solution.success:
            raise SaturatedEntryScopeError(f"WITHHELD_SATURATED_ENTRY_INTEGRATION: {solution.message}")
        x = float(solution.t[-1])
        reached_tail_start = (not len(solution.t_events[0]) and not len(solution.t_events[1])
                              and not (len(events) == 3 and len(solution.t_events[2]))
                              and abs(x - tail_start) <= 1e-12)
        if reached_tail_start:
            try:
                tail = self._finite_extinction_tail(x, [float(value) for value in solution.y[:, -1]])
            except SaturatedEntryScopeError as exc:
                return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": str(exc),
                        "initial": initial_record, "tail_start_released_fraction": x,
                        "temperature_nudge_applied": False, "carrier_air_mass_predicted": False,
                        "recipient_qualified": False, "physical_validation": False,
                        "scope": "Finite-extinction tail was not admitted; no liquid mass was clipped or converted silently."}
            if tail["liquid_extinction_time_s"] > until_s:
                return {"status": "WITHHELD_FINITE_CARRIER_SCOPE", "terminal_reason": "WITHHELD_TAIL_CROSSES_REQUESTED_HORIZON",
                        "initial": initial_record, "tail": tail, "temperature_nudge_applied": False,
                        "carrier_air_mass_predicted": False, "recipient_qualified": False, "physical_validation": False,
                        "scope": "Tail reaches liquid extinction after requested horizon; no intermediate all-vapour state is imputed."}
            final = {"released_fraction": 1.0, "time_s": until_s, "liquid_temperature_K": None,
                     "gas_temperature_K": tail["all_gas_temperature_K"], "liquid_mass_kg": 0.0,
                     "vapour_nh3_mass_kg": tail["final_vapour_nh3_mass_kg"],
                     "generated_vapour_nh3_mass_kg": self.initial_liquid_mass_kg,
                     "primary_vapour_nh3_mass_kg": self.initial_primary_vapour_nh3_mass_kg,
                     "dry_air_mass_kg": self.dry_air_mass_kg}
            scale = max(abs(self.initial_total_enthalpy_J), abs(self.gas_enthalpy_J(final["vapour_nh3_mass_kg"], final["gas_temperature_K"])), 1.0)
            return {"status": "COMPLETED_FINITE_LIQUID_EXTINCTION_STATIC_GAS_TAIL_NOT_PHYSICALLY_VALIDATED",
                    "terminal_reason": "FINITE_LIQUID_EXTINCTION_THEN_STATIC_GAS_TAIL", "initial": initial_record,
                    "final": final, "tail": tail, "total_enthalpy_residual_J": tail["total_enthalpy_residual_J"],
                    "total_enthalpy_residual_normalized": tail["total_enthalpy_residual_J"] / scale,
                    "accepted_fraction_steps": len(solution.t) - 1, "rtol": rtol, "max_fraction_step": max_fraction_step,
                    "tail_liquid_fraction": tail_liquid_fraction, "temperature_nudge_applied": False,
                    "carrier_air_mass_predicted": False, "recipient_qualified": False, "physical_validation": False,
                    "scope": "Explicit local-asymptotic finite-extinction tail; gas state remains static only because this candidate has no post-extinction entrainment, heating, or pressure dynamics."}
        final = self.state(x, [float(value) for value in solution.y[:, -1]])
        total = final.liquid_mass_kg * self.liquid_interface(final.liquid_temperature_K)["h_l"] + self.gas_enthalpy_J(final.vapour_nh3_mass_kg, final.gas_temperature_K)
        residual = self.initial_total_enthalpy_J - total
        scale = max(abs(self.initial_total_enthalpy_J), abs(total), 1.0)
        terminal_reason = ("REACHED_REQUESTED_TIME" if len(solution.t_events[0]) else
                           "WITHHELD_BULK_SATURATION_OR_CONDENSATION" if len(solution.t_events[1]) else
                           "REACHED_DECLARED_NEAR_THERMAL_EQUILIBRIUM" if len(events) == 3 and len(solution.t_events[2]) else
                           "WITHHELD_RELEASED_FRACTION_LIMIT")
        status = ("COMPLETED_SATURATED_ENTRY_SCREEN_NEAR_EQUILIBRIUM_NOT_PHYSICALLY_VALIDATED"
                  if terminal_reason == "REACHED_DECLARED_NEAR_THERMAL_EQUILIBRIUM" else
                  "COMPLETED_SATURATED_ENTRY_FINITE_CARRIER_SCREEN_NOT_PHYSICALLY_VALIDATED"
                  if terminal_reason == "REACHED_REQUESTED_TIME" else "WITHHELD_FINITE_CARRIER_SCOPE")
        return {"status": status, "terminal_reason": terminal_reason, "initial": initial_record,
                "final": asdict(final), "total_enthalpy_residual_J": residual,
                "total_enthalpy_residual_normalized": residual / scale,
                "accepted_fraction_steps": len(solution.t) - 1, "rtol": rtol, "max_fraction_step": max_fraction_step,
                "tail_liquid_fraction": tail_liquid_fraction,
                "equilibrium_temperature_tolerance_K": equilibrium_temperature_tolerance_K,
                "saturated_entry_analytic_limit": {"inverse_mass_rate_s_kg": 0.0, "heat_per_mass_J_kg": 0.0,
                                                     "interpretation": "derivative at x=0 only; no finite temperature jump modelled"},
                "temperature_nudge_applied": False, "water_mass_kg": 0.0,
                "initial_primary_vapour_enthalpy_ledger_J": self.initial_primary_vapour_enthalpy_J,
                "initial_gas_enthalpy_target_J": self.initial_gas_target_enthalpy_J,
                "initial_gas_enthalpy_root_residual_J": self.initial_gas_enthalpy_root_residual_J,
                "initial_gas_temperature_root_tolerance_K": self.initial_gas_temperature_root_tolerance_K,
                "final_bulk_gas_saturation_margin_Pa": self.bulk_gas_saturation_margin_Pa(final.released_fraction, final.gas_temperature_K),
                "carrier_air_mass_predicted": False, "recipient_qualified": False, "physical_validation": False,
                "scope": "Exact saturated entry with finite, explicit dry carrier; additive pure-component caloric references plus ideal-mixture density approximation; no condensation, mixture EOS/VLE, pressure dynamics, nozzle, plume, or recipient handoff."}


def admit_saturated_flash_entrained_bin(row: dict, *, pressure_Pa: float, diameter_m: float,
                                        dry_air_mass_per_unit_kg: float, gas_temperature_K: float,
                                        carrier_allocation_id: str, primary_vapour_allocation_id: str,
                                        enthalpy_relative_tolerance: float = 1e-8) -> dict:
    """Check a true saturated flash-liquid row without assigning it carrier air.

    Both allocation identifiers and the per-unit carrier mass are mandatory.
    The primary-vapour mass/enthalpy is distributed over the explicitly
    declared liquid-droplet multiplicity, so its original flash energy is
    retained before the common initial gas temperature is solved.
    """
    required = ("vapour_kg", "vapour_enthalpy_J", "entrained_liquid_kg", "entrained_liquid_enthalpy_J", "temperature_K")
    if not all(key in row for key in required) or not carrier_allocation_id or not primary_vapour_allocation_id:
        raise SaturatedEntryScopeError("explicit flash liquid/primary-vapour ledgers and allocation identifiers required")
    mass = float(row["entrained_liquid_kg"])
    enthalpy = float(row["entrained_liquid_enthalpy_J"])
    temperature = float(row["temperature_K"])
    primary_mass = float(row["vapour_kg"])
    primary_enthalpy = float(row["vapour_enthalpy_J"])
    if not all(math.isfinite(value) for value in (mass, enthalpy, temperature, primary_mass, primary_enthalpy)) or mass <= 0 or primary_mass < 0:
        raise SaturatedEntryScopeError("invalid flash entrained-liquid ledger")
    scaffold = SaturatedEntryFiniteCarrierReference(pressure_Pa=pressure_Pa, diameter_m=diameter_m,
                                                      dry_air_mass_kg=dry_air_mass_per_unit_kg,
                                                      gas_temperature_K=gas_temperature_K)
    multiplicity = mass / scaffold.initial_liquid_mass_kg
    model = SaturatedEntryFiniteCarrierReference(pressure_Pa=pressure_Pa, diameter_m=diameter_m,
                                                   dry_air_mass_kg=dry_air_mass_per_unit_kg,
                                                   gas_temperature_K=gas_temperature_K,
                                                   initial_primary_vapour_nh3_mass_kg=primary_mass / multiplicity,
                                                   initial_primary_vapour_enthalpy_J=primary_enthalpy / multiplicity)
    if abs(temperature - model.tsat_K) > 1e-8:
        raise SaturatedEntryScopeError("WITHHELD_FLASH_ROW_NOT_EXACT_SATURATED_ENTRY")
    expected = mass * model.liquid_interface(model.tsat_K)["h_l"]
    if abs(enthalpy - expected) > enthalpy_relative_tolerance * max(abs(expected), 1.0):
        raise SaturatedEntryScopeError("WITHHELD_FLASH_LIQUID_ENTHALPY_MISMATCH")
    return {"status": "SATURATED_FLASH_BIN_ADMITTED_TO_FINITE_CARRIER_REFERENCE_NOT_RECIPIENT_VALIDATED",
            "flash_entrained_liquid_kg": mass, "flash_entrained_liquid_enthalpy_J": enthalpy,
            "initial_temperature_K": temperature, "unit_initial_liquid_mass_kg": model.initial_liquid_mass_kg,
            "continuum_unit_multiplicity": multiplicity,
            "explicit_dry_air_mass_per_unit_kg": dry_air_mass_per_unit_kg,
            "primary_vapour_mass_per_unit_kg": primary_mass / multiplicity,
            "primary_vapour_enthalpy_per_unit_J": primary_enthalpy / multiplicity,
            "initial_common_gas_temperature_K": model.gas_temperature0_K,
            "carrier_allocation_id": carrier_allocation_id, "primary_vapour_allocation_id": primary_vapour_allocation_id,
            "temperature_nudge_applied": False,
            "carrier_air_mass_predicted": False, "recipient_qualified": False, "physical_validation": False}
