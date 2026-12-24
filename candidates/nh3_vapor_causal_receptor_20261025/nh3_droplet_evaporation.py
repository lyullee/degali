"""Explicit, dry-air single-droplet NH3 evaporation candidate.

This is a *separate* physical candidate from the gas-only local-PSS path.  It
models an isolated liquid-NH3 droplet or independent diameter bins in
prescribed dry air (`RH=0`, no background NH3).  It neither predicts spray
formation/capture/rainout nor treats liquid NH3 as water.  Those quantities
must arrive as explicit inputs from a phase-resolved source model.

Mass transfer uses the classical film form
``m_dot = pi*d*rho_g*D*Sh*ln(1+B_M)`` with a Ranz--Marshall Sherwood number.
Heat transfer uses the corresponding Nusselt form.  The liquid energy ledger
uses ``h_l=cp_l*(T-T_ref)`` and ``h_v=h_l+latent_heat``.  At each explicit
step, liquid temperature is advanced by ``m*cp_l*dT=Q-dm*L``; emitted vapour
is assigned its interface enthalpy at the new liquid temperature.  Therefore
`initial liquid energy + ambient heat + thermostat work = liquid + vapour`
to floating-point roundoff.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Iterable


MOLAR_MASS_NH3 = 0.01703052
MOLAR_MASS_DRY_AIR = 0.0289652
LEGACY_ENTHALPY_REFERENCE = "legacy_ambient_mixture_J_per_kg"


class DropletScopeError(ValueError):
    """Unsupported phase, ambient or closure assumption."""


@dataclass(frozen=True)
class DryAirAmbient:
    temperature_K: float
    pressure_Pa: float
    density_kg_m3: float
    thermal_conductivity_W_m_K: float
    nh3_diffusivity_m2_s: float
    dynamic_viscosity_Pa_s: float
    cp_J_kg_K: float
    relative_humidity: float = 0.0
    nh3_mass_fraction: float = 0.0
    relative_velocity_m_s: float = 0.0

    def validate(self) -> None:
        for name, value in vars(self).items():
            if not math.isfinite(value):
                raise DropletScopeError(f"nonfinite ambient {name}")
        if self.temperature_K <= 0 or self.pressure_Pa <= 0 or self.density_kg_m3 <= 0:
            raise DropletScopeError("ambient temperature, pressure and density must be positive")
        if min(self.thermal_conductivity_W_m_K, self.nh3_diffusivity_m2_s,
               self.dynamic_viscosity_Pa_s, self.cp_J_kg_K) <= 0:
            raise DropletScopeError("ambient transport properties must be positive")
        if abs(self.relative_humidity) > 1e-15:
            raise DropletScopeError("WITHHELD_WET_AIR: this candidate is RH=0 dry-air only")
        if abs(self.nh3_mass_fraction) > 1e-15:
            raise DropletScopeError("WITHHELD_BACKGROUND_NH3: binary dry-air only")
        if self.relative_velocity_m_s < 0:
            raise DropletScopeError("relative velocity must be nonnegative")


@dataclass(frozen=True)
class LiquidNH3:
    density_kg_m3: float
    cp_J_kg_K: float
    latent_heat_J_kg: float
    temperature_K: float
    reference_temperature_K: float
    surface_vapour_pressure_Pa: float
    minimum_temperature_K: float = 150.0

    def validate(self, ambient: DryAirAmbient) -> None:
        for name, value in vars(self).items():
            if not math.isfinite(value):
                raise DropletScopeError(f"nonfinite liquid NH3 {name}")
        if min(self.density_kg_m3, self.cp_J_kg_K, self.latent_heat_J_kg,
               self.temperature_K, self.reference_temperature_K, self.minimum_temperature_K,
               self.surface_vapour_pressure_Pa) <= 0:
            raise DropletScopeError("liquid NH3 properties must be positive")
        if self.minimum_temperature_K > self.temperature_K:
            raise DropletScopeError("minimum temperature exceeds initial droplet temperature")
        if self.surface_vapour_pressure_Pa >= ambient.pressure_Pa:
            raise DropletScopeError(
                "WITHHELD_SURFACE_BOILING: film/d2 candidate requires p_sat < ambient pressure"
            )


@dataclass(frozen=True)
class DropletState:
    liquid_mass_kg: float
    temperature_K: float
    vapour_mass_kg: float = 0.0
    vapour_enthalpy_J: float = 0.0
    ambient_heat_J: float = 0.0
    thermostat_work_J: float = 0.0
    elapsed_s: float = 0.0


@dataclass(frozen=True)
class EvaporationStep:
    state: DropletState
    diameter_m: float
    mass_rate_kg_s: float
    heat_rate_W: float
    sh: float
    nu: float
    spalding_mass: float
    energy_residual_J: float


class NH3DryAirDroplet:
    """Conservative isolated liquid-NH3 droplet in prescribed dry air."""

    def __init__(self, liquid: LiquidNH3, ambient: DryAirAmbient, *, initial_diameter_m: float,
                 thermal_mode: str = "adiabatic_liquid", mass_transfer_multiplier: float = 1.0):
        ambient.validate(); liquid.validate(ambient)
        if initial_diameter_m <= 0 or not math.isfinite(initial_diameter_m):
            raise DropletScopeError("initial diameter must be positive")
        if thermal_mode not in {"adiabatic_liquid", "isothermal_prescribed", "no_evaporation"}:
            raise DropletScopeError("unsupported thermal mode")
        if not math.isfinite(mass_transfer_multiplier) or mass_transfer_multiplier < 0:
            raise DropletScopeError("mass-transfer multiplier must be finite and nonnegative")
        self.liquid, self.ambient = liquid, ambient
        self.thermal_mode = thermal_mode
        self.mass_transfer_multiplier = mass_transfer_multiplier
        mass = math.pi / 6.0 * liquid.density_kg_m3 * initial_diameter_m**3
        self.initial_state = DropletState(mass, liquid.temperature_K)
        self.state = self.initial_state

    def diameter_m(self, mass_kg: float | None = None) -> float:
        mass = self.state.liquid_mass_kg if mass_kg is None else mass_kg
        return 0.0 if mass <= 0 else (6.0 * mass / (math.pi * self.liquid.density_kg_m3)) ** (1.0 / 3.0)

    def liquid_enthalpy_J_kg(self, temperature_K: float) -> float:
        return self.liquid.cp_J_kg_K * (temperature_K - self.liquid.reference_temperature_K)

    def _surface_mass_fraction(self) -> float:
        y = self.liquid.surface_vapour_pressure_Pa / self.ambient.pressure_Pa
        if not 0.0 < y < 1.0:
            raise DropletScopeError("surface NH3 mole fraction outside (0,1)")
        return y * MOLAR_MASS_NH3 / (y * MOLAR_MASS_NH3 + (1.0 - y) * MOLAR_MASS_DRY_AIR)

    def coefficients(self, mass_kg: float | None = None) -> dict:
        diameter = self.diameter_m(mass_kg)
        if diameter <= 0:
            return {"diameter_m": 0.0, "reynolds": 0.0, "schmidt": 0.0, "prandtl": 0.0,
                    "sh": 0.0, "nu": 0.0, "spalding_mass": 0.0, "diffusion_mass_rate_kg_s": 0.0,
                    "convective_heat_rate_W": 0.0}
        reynolds = self.ambient.density_kg_m3 * self.ambient.relative_velocity_m_s * diameter / self.ambient.dynamic_viscosity_Pa_s
        schmidt = self.ambient.dynamic_viscosity_Pa_s / (self.ambient.density_kg_m3 * self.ambient.nh3_diffusivity_m2_s)
        prandtl = self.ambient.cp_J_kg_K * self.ambient.dynamic_viscosity_Pa_s / self.ambient.thermal_conductivity_W_m_K
        sh = 2.0 + 0.6 * math.sqrt(reynolds) * schmidt ** (1.0 / 3.0)
        nu = 2.0 + 0.6 * math.sqrt(reynolds) * prandtl ** (1.0 / 3.0)
        ys = self._surface_mass_fraction()
        bm = (ys - self.ambient.nh3_mass_fraction) / (1.0 - ys)
        if bm < 0:
            raise DropletScopeError("negative Spalding mass number")
        mdot = (math.pi * diameter * self.ambient.density_kg_m3 * self.ambient.nh3_diffusivity_m2_s
                * sh * math.log1p(bm) * self.mass_transfer_multiplier)
        qdot = math.pi * diameter * self.ambient.thermal_conductivity_W_m_K * nu * (self.ambient.temperature_K - self.state.temperature_K)
        return {"diameter_m": diameter, "reynolds": reynolds, "schmidt": schmidt, "prandtl": prandtl,
                "sh": sh, "nu": nu, "spalding_mass": bm, "diffusion_mass_rate_kg_s": mdot,
                "convective_heat_rate_W": qdot}

    def step(self, dt_s: float) -> EvaporationStep:
        if not math.isfinite(dt_s) or dt_s <= 0:
            raise DropletScopeError("positive finite time step required")
        old = self.state
        if old.liquid_mass_kg <= 0:
            return EvaporationStep(old, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, self.energy_residual_J())
        values = self.coefficients(old.liquid_mass_kg)
        if self.thermal_mode == "no_evaporation":
            mdot, qdot = 0.0, 0.0
        else:
            mdot, qdot = values["diffusion_mass_rate_kg_s"], values["convective_heat_rate_W"]
        if self.thermal_mode == "adiabatic_liquid" and mdot > 0:
            # Prevent crossing the declared liquid-temperature domain in one
            # step; this is a numerical/thermodynamic bound, not a rainout law.
            thermal_cap = (qdot * dt_s + old.liquid_mass_kg * self.liquid.cp_J_kg_K
                           * (old.temperature_K - self.liquid.minimum_temperature_K)) / (dt_s * self.liquid.latent_heat_J_kg)
            mdot = min(mdot, max(0.0, thermal_cap))
        dm = min(old.liquid_mass_kg, mdot * dt_s)
        if self.thermal_mode == "isothermal_prescribed":
            new_temp = old.temperature_K
            thermostat = dm * self.liquid.latent_heat_J_kg - qdot * dt_s
        elif self.thermal_mode == "no_evaporation":
            new_temp, thermostat = old.temperature_K, 0.0
        else:
            new_temp = old.temperature_K + (qdot * dt_s - dm * self.liquid.latent_heat_J_kg) / (old.liquid_mass_kg * self.liquid.cp_J_kg_K)
            new_temp = max(self.liquid.minimum_temperature_K, new_temp)
            thermostat = 0.0
        new_mass = old.liquid_mass_kg - dm
        vapour_h = self.liquid_enthalpy_J_kg(new_temp) + self.liquid.latent_heat_J_kg
        new = DropletState(
            liquid_mass_kg=new_mass, temperature_K=new_temp,
            vapour_mass_kg=old.vapour_mass_kg + dm,
            vapour_enthalpy_J=old.vapour_enthalpy_J + dm * vapour_h,
            ambient_heat_J=old.ambient_heat_J + qdot * dt_s,
            thermostat_work_J=old.thermostat_work_J + thermostat,
            elapsed_s=old.elapsed_s + dt_s,
        )
        self.state = new
        return EvaporationStep(new, self.diameter_m(), dm / dt_s, qdot, values["sh"], values["nu"],
                               values["spalding_mass"], self.energy_residual_J())

    def energy_residual_J(self) -> float:
        initial = self.initial_state.liquid_mass_kg * self.liquid_enthalpy_J_kg(self.initial_state.temperature_K)
        final = self.state.liquid_mass_kg * self.liquid_enthalpy_J_kg(self.state.temperature_K) + self.state.vapour_enthalpy_J
        return initial + self.state.ambient_heat_J + self.state.thermostat_work_J - final

    def run(self, *, until_s: float, dt_s: float) -> dict:
        if until_s < 0 or dt_s <= 0:
            raise DropletScopeError("until must be nonnegative and dt positive")
        steps = []
        while self.state.elapsed_s < until_s - 1e-15 and self.state.liquid_mass_kg > 0:
            step = self.step(min(dt_s, until_s - self.state.elapsed_s))
            steps.append({"time_s": step.state.elapsed_s, "diameter_m": step.diameter_m,
                          "liquid_mass_kg": step.state.liquid_mass_kg, "vapour_mass_kg": step.state.vapour_mass_kg,
                          "temperature_K": step.state.temperature_K, "mass_rate_kg_s": step.mass_rate_kg_s,
                          "heat_rate_W": step.heat_rate_W, "energy_residual_J": step.energy_residual_J})
        state = self.state
        return {"schema": "nh3-dry-air-droplet/v1", "status": "CANDIDATE_NOT_SPRAY_OR_FIELD_VALIDATED",
                "thermal_mode": self.thermal_mode, "relative_humidity": self.ambient.relative_humidity,
                "initial_diameter_m": self.diameter_m(self.initial_state.liquid_mass_kg),
                "final_diameter_m": self.diameter_m(state.liquid_mass_kg), "state": vars(state),
                "energy_residual_J": self.energy_residual_J(), "steps": steps,
                "scope": {"liquid_NH3_as_water": False, "spray_distribution_predicted": False,
                          "capture_or_rainout_predicted": False, "wet_air_or_fog_modelled": False,
                          "gas_to_PSS_automatic": False}}


def flash_entrained_bin(*, flash_bin: dict, diameter_m: float, liquid: LiquidNH3) -> dict:
    """Adapt one existing conservative-flash *entrained-liquid* ledger row.

    The caller supplies diameter because this candidate does not predict jet
    breakup.  A fractional multiplicity is permitted as a representative
    parcel weight so that the flash liquid mass closes exactly; it is not a
    claim of a literal integer droplet count.
    """
    required = ("entrained_liquid_kg", "entrained_liquid_enthalpy_J", "captured_liquid_kg")
    if any(key not in flash_bin for key in required):
        raise DropletScopeError("flash row lacks explicit entrained/captured liquid ledger")
    entrained = float(flash_bin["entrained_liquid_kg"])
    captured = float(flash_bin["captured_liquid_kg"])
    if not all(math.isfinite(x) for x in (entrained, captured, diameter_m)) or entrained < 0 or captured < 0 or diameter_m <= 0:
        raise DropletScopeError("invalid flash-liquid bin")
    per_droplet = math.pi / 6.0 * liquid.density_kg_m3 * diameter_m**3
    return {"diameter_m": diameter_m, "multiplicity": entrained / per_droplet,
            "entrained_liquid_kg": entrained,
            "entrained_liquid_enthalpy_J": float(flash_bin["entrained_liquid_enthalpy_J"]),
            "captured_liquid_kg_excluded_from_airborne_evaporation": captured,
            "source": "conservative_flash_partition entrained_liquid ledger; diameter is externally prescribed"}


def run_independent_bins(bins: Iterable[tuple[float, float]], *, liquid: LiquidNH3,
                         ambient: DryAirAmbient, until_s: float, dt_s: float,
                         thermal_mode: str = "adiabatic_liquid") -> dict:
    """Run explicitly supplied diameter/count bins without inter-bin coupling."""
    rows = []
    for diameter, count in bins:
        if not math.isfinite(float(count)) or count <= 0:
            raise DropletScopeError("bin multiplicity must be finite and positive")
        droplet = NH3DryAirDroplet(liquid, ambient, initial_diameter_m=float(diameter), thermal_mode=thermal_mode)
        result = droplet.run(until_s=until_s, dt_s=dt_s)
        rows.append({"diameter_m": float(diameter), "count": count, "per_droplet": result,
                     "total_initial_liquid_kg": count * droplet.initial_state.liquid_mass_kg,
                     "total_final_liquid_kg": count * droplet.state.liquid_mass_kg,
                     "total_vapour_kg": count * droplet.state.vapour_mass_kg,
                     "total_energy_residual_J": count * droplet.energy_residual_J()})
    initial = sum(row["total_initial_liquid_kg"] for row in rows)
    final = sum(row["total_final_liquid_kg"] + row["total_vapour_kg"] for row in rows)
    return {"schema": "nh3-independent-bin-population/v1", "status": "CANDIDATE_NOT_SPRAY_OR_FIELD_VALIDATED",
            "bin_interaction": False, "rows": rows, "NH3_mass_residual_kg": initial - final,
            "energy_residual_J": sum(row["total_energy_residual_J"] for row in rows),
            "scope": "explicit supplied bins/parcel multiplicities; no breakup/coalescence/capture/rainout/fog prediction"}


def legacy_gas_handoff(*, vapour_nh3_kg: float, vapour_enthalpy_J: float,
                       carrier_mass_kg: float, carrier_enthalpy_J: float,
                       vapour_reference_offset_to_legacy_J_kg: float,
                       legacy_vapour_sensible_enthalpy_J_kg: float,
                       eos_vapour_sensible_enthalpy_J_kg: float,
                       reference: str = LEGACY_ENTHALPY_REFERENCE) -> dict:
    """Explicit energy conversion boundary for a future gas-only PSS handoff.

    Carrier air/water mass and energy must be supplied by an external mixing
    model.  The reference offset is an explicit bookkeeping conversion only.
    The legacy-versus-EOS caloric discrepancy is reported separately and is
    deliberately *not* added to the offset: an offset cannot make two distinct
    caloric laws preserve temperature and enthalpy simultaneously.
    """
    if reference != LEGACY_ENTHALPY_REFERENCE:
        raise DropletScopeError("WITHHELD_LEGACY_REFERENCE_TRANSFORM_REQUIRED")
    ledger = (vapour_nh3_kg, vapour_enthalpy_J, carrier_mass_kg, carrier_enthalpy_J,
              vapour_reference_offset_to_legacy_J_kg, legacy_vapour_sensible_enthalpy_J_kg,
              eos_vapour_sensible_enthalpy_J_kg)
    if min(vapour_nh3_kg, carrier_mass_kg) < 0 or not all(math.isfinite(x) for x in ledger):
        raise DropletScopeError("invalid gas-handoff ledger")
    total_mass = vapour_nh3_kg + carrier_mass_kg
    if total_mass <= 0:
        raise DropletScopeError("nonpositive mixture mass for legacy handoff")
    converted_vapour_energy = vapour_enthalpy_J + vapour_nh3_kg * vapour_reference_offset_to_legacy_J_kg
    total_energy = converted_vapour_energy + carrier_enthalpy_J
    return {"status": "GAS_HANDOFF_LEDGER_ONLY_NOT_PSS_VALIDATED", "NH3_vapour_kg": vapour_nh3_kg,
            "carrier_mass_kg": carrier_mass_kg, "mixture_mass_kg": total_mass,
            "legacy_mixture_enthalpy_J_kg": total_energy / total_mass,
            "enthalpy_reference": reference,
            "reference_offset_to_legacy_J_kg": vapour_reference_offset_to_legacy_J_kg,
            "caloric_model_discrepancy_J_kg": legacy_vapour_sensible_enthalpy_J_kg - eos_vapour_sensible_enthalpy_J_kg,
            "caloric_discrepancy_applied_as_offset": False,
            "liquid_NH3_transformed_to_water": False,
            "required_next_validation": "carrier composition/EOS and source-to-PSS state compatibility"}
