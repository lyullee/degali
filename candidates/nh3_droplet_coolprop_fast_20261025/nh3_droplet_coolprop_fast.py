"""Performance-only backend for the immutable v1 dry-air NH3 droplet candidate.

This is deliberately a separate candidate.  It preserves v1's equations,
phase gates, bisection tolerance, and output semantics; only CoolProp state
access is changed.  Each saturation lookup uses one QT liquid update and one
QT vapour update, then caches *exact* floating-point temperatures.  Ambient
dry-air properties are invariant during a trajectory and cached once.

It is not a wet-air, Stefan-flow, spray, PSS, or field-dispersion model.
"""
from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import sys

from CoolProp import AbstractState, QT_INPUTS

_V1 = Path(__file__).resolve().parents[1] / "nh3_droplet_coolprop_20261025"
if str(_V1) not in sys.path:
    sys.path.insert(0, str(_V1))

from nh3_droplet_coolprop import (  # noqa: E402
    AmbientDryAir,
    CoolPropNH3,
    CoolPropNH3DryAirDroplet,
    M_AIR,
    M_NH3,
    NH3,
    NH3SaturationState,
    PhysicalScopeError,
    State,
)


@dataclass(frozen=True)
class BackendAudit:
    implementation: str = "CoolProp HEOS AbstractState QT liquid+vapour"
    exact_temperature_cache: bool = True
    fixed_ambient_cache: bool = True
    reference_state_mutated: bool = False
    root_solver: str = "v1 bisection, 120 iterations, unchanged energy tolerance"


class AbstractStateNH3Saturation:
    """Per-instance HEOS state pair; no global reference-state mutation."""

    triple_temperature_K = CoolPropNH3.triple_temperature_K
    critical_temperature_K = CoolPropNH3.critical_temperature_K

    def __init__(self) -> None:
        self._liquid = AbstractState("HEOS", NH3)
        self._vapour = AbstractState("HEOS", NH3)
        self._cache: dict[float, NH3SaturationState] = {}

    def saturation(self, temperature_K: float) -> NH3SaturationState:
        if not math.isfinite(temperature_K):
            raise PhysicalScopeError("nonfinite NH3 droplet temperature")
        if not self.triple_temperature_K < temperature_K < self.critical_temperature_K:
            raise PhysicalScopeError(
                f"WITHHELD_NH3_LIQUID_BOUND: T={temperature_K} K outside "
                f"({self.triple_temperature_K}, {self.critical_temperature_K}) K"
            )
        cached = self._cache.get(temperature_K)
        if cached is not None:
            return cached
        try:
            self._liquid.update(QT_INPUTS, 0.0, temperature_K)
            self._vapour.update(QT_INPUTS, 1.0, temperature_K)
            result = NH3SaturationState(
                temperature_K=temperature_K,
                pressure_Pa=float(self._liquid.p()),
                liquid_density_kg_m3=float(self._liquid.rhomass()),
                liquid_enthalpy_J_kg=float(self._liquid.hmass()),
                vapour_enthalpy_J_kg=float(self._vapour.hmass()),
                liquid_cp_J_kg_K=float(self._liquid.cpmass()),
            )
        except Exception as exc:
            raise PhysicalScopeError(f"WITHHELD_COOLPROP_NH3_SATURATION: {exc}") from exc
        self._cache[temperature_K] = result
        return result


class FastCoolPropNH3DryAirDroplet(CoolPropNH3DryAirDroplet):
    """Equation-identical v1 candidate with a local AbstractState backend."""

    backend_audit = BackendAudit()

    def __init__(self, ambient: AmbientDryAir, *, initial_temperature_K: float,
                 initial_diameter_m: float, mode: str = "conservative"):
        # Do not call v1 __init__: it would make an unneeded PropsSI lookup.
        ambient.validate()
        if mode not in {"conservative", "isothermal_fixture", "no_evaporation_fixture"}:
            raise PhysicalScopeError("unsupported mode")
        if not math.isfinite(initial_diameter_m) or initial_diameter_m <= 0:
            raise PhysicalScopeError("initial diameter must be positive")
        self._nh3 = AbstractStateNH3Saturation()
        props = self._nh3.saturation(initial_temperature_K)
        if props.pressure_Pa >= ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING: p_sat >= ambient pressure")
        self.ambient, self.mode = ambient, mode
        self.initial_temperature_K = initial_temperature_K
        self._air = ambient.air_properties()  # invariant by construction
        mass = math.pi / 6.0 * props.liquid_density_kg_m3 * initial_diameter_m**3
        self.initial = State(mass, initial_temperature_K)
        self.state = self.initial

    def props(self, temperature_K: float | None = None) -> NH3SaturationState:
        return self._nh3.saturation(self.state.temperature_K if temperature_K is None else temperature_K)

    def transfer(self) -> dict:
        s, air = self.props(), self._air
        if s.pressure_Pa >= self.ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING: p_sat >= ambient pressure")
        d = self.diameter_m()
        if d <= 0:
            return {"mass_rate_kg_s": 0.0, "heat_rate_W": 0.0, "diameter_m": 0.0}
        y = s.pressure_Pa / self.ambient.pressure_Pa
        ys = y * M_NH3 / (y * M_NH3 + (1 - y) * M_AIR)
        bm = ys / (1 - ys)
        re = air["density_kg_m3"] * self.ambient.relative_velocity_m_s * d / air["viscosity_Pa_s"]
        sc = air["viscosity_Pa_s"] / (air["density_kg_m3"] * air["diffusivity_m2_s"])
        pr = air["cp_J_kg_K"] * air["viscosity_Pa_s"] / air["conductivity_W_m_K"]
        sh = 2 + 0.6 * math.sqrt(re) * sc ** (1 / 3)
        nu = 2 + 0.6 * math.sqrt(re) * pr ** (1 / 3)
        mdot = math.pi * d * air["density_kg_m3"] * air["diffusivity_m2_s"] * sh * math.log1p(bm)
        qdot = math.pi * d * air["conductivity_W_m_K"] * nu * (self.ambient.temperature_K - self.state.temperature_K)
        return {"diameter_m": d, "surface_pressure_Pa": s.pressure_Pa, "surface_mass_fraction": ys,
                "mass_rate_kg_s": mdot, "heat_rate_W": qdot, "reynolds": re, "sh": sh, "nu": nu,
                "spalding_mass": bm, "air": air}

    def _energy_root(self, *, target_energy_J: float, remaining_mass_kg: float,
                     evaporated_mass_kg: float) -> float:
        lo = self._nh3.triple_temperature_K + 1e-6
        hi = self._nh3.critical_temperature_K - 1e-6

        def residual(t: float) -> float:
            p = self.props(t)
            return remaining_mass_kg * p.liquid_enthalpy_J_kg + evaporated_mass_kg * p.vapour_enthalpy_J_kg - target_energy_J

        flo, fhi = residual(lo), residual(hi)
        if flo > 0 or fhi < 0:
            raise PhysicalScopeError("WITHHELD_ENERGY_STATE_OUTSIDE_NH3_LIQUID_RANGE")
        for _ in range(120):
            mid = (lo + hi) / 2
            fm = residual(mid)
            if abs(fm) <= max(1e-12, abs(target_energy_J) * 1e-12):
                return mid
            if fm < 0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def energy_residual_J(self) -> float:
        initial_e = self.initial.liquid_mass_kg * self.props(self.initial.temperature_K).liquid_enthalpy_J_kg
        final_e = self.state.liquid_mass_kg * self.props().liquid_enthalpy_J_kg + self.state.vapour_energy_J
        return initial_e + self.state.ambient_heat_J + self.state.thermostat_work_J - final_e

    def step(self, dt_s: float) -> dict:
        if not math.isfinite(dt_s) or dt_s <= 0:
            raise PhysicalScopeError("positive finite dt required")
        old = self.state
        if old.liquid_mass_kg <= 0:
            return {"state": old, "energy_residual_J": self.energy_residual_J()}
        oldp, transfer = self.props(), self.transfer()
        if self.mode == "no_evaporation_fixture":
            dm = q = work = 0.0
            tnew = old.temperature_K
        else:
            dm = min(old.liquid_mass_kg, transfer["mass_rate_kg_s"] * dt_s)
            q = transfer["heat_rate_W"] * dt_s
            if self.mode == "isothermal_fixture":
                tnew = old.temperature_K
                work = dm * (oldp.vapour_enthalpy_J_kg - oldp.liquid_enthalpy_J_kg) - q
            else:
                work = 0.0
                target = old.liquid_mass_kg * oldp.liquid_enthalpy_J_kg + q
                tnew = self._energy_root(target_energy_J=target, remaining_mass_kg=old.liquid_mass_kg - dm, evaporated_mass_kg=dm)
        newp = self.props(tnew)
        if newp.pressure_Pa >= self.ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING_AFTER_ENERGY_UPDATE")
        self.state = State(old.liquid_mass_kg - dm, tnew, old.vapour_mass_kg + dm,
                           old.vapour_energy_J + dm * newp.vapour_enthalpy_J_kg,
                           old.ambient_heat_J + q, old.thermostat_work_J + work, old.time_s + dt_s)
        return {"state": self.state, **transfer, "energy_residual_J": self.energy_residual_J(),
                "liquid_density_kg_m3": newp.liquid_density_kg_m3,
                "liquid_cp_J_kg_K": newp.liquid_cp_J_kg_K,
                "latent_heat_J_kg": newp.latent_heat_J_kg}

