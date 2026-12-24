"""Versioned RH=0 NH3 droplet candidate using CoolProp state functions.

This snapshot supersedes neither the synthetic fixture nor the gas-only PSS
candidate.  It is an isolated-droplet, atmospheric-pressure screening model:
NH3 saturation density/enthalpy/cp/vapour pressure are evaluated together
from CoolProp at each droplet temperature.  A liquid state below the NH3
triple/freezing temperature, a supercritical state, wet air, or surface
boiling (`p_sat >= P_ambient`) is rejected rather than clipped.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from CoolProp.CoolProp import PropsSI


M_NH3 = 0.01703052
M_AIR = 0.0289652
T_REF = 273.15
NH3 = "Ammonia"


class PhysicalScopeError(ValueError):
    pass


@dataclass(frozen=True)
class AmbientDryAir:
    temperature_K: float
    pressure_Pa: float
    relative_humidity: float = 0.0
    nh3_mass_fraction: float = 0.0
    relative_velocity_m_s: float = 0.0
    # Fuller--Schettler--Giddings low-pressure scaling.  Dref is deliberately
    # an explicit input, not a hidden NH3-air data claim.
    diffusivity_ref_m2_s: float = 2.8e-5
    diffusivity_ref_temperature_K: float = 298.15
    diffusivity_ref_pressure_Pa: float = 101325.0
    diffusivity_exponent: float = 1.75
    diffusivity_relative_uncertainty: float = 0.20

    def validate(self) -> None:
        values = vars(self)
        if not all(math.isfinite(x) for x in values.values()):
            raise PhysicalScopeError("nonfinite ambient input")
        if not (200.0 <= self.temperature_K <= 350.0 and 8.0e4 <= self.pressure_Pa <= 2.0e5):
            raise PhysicalScopeError("WITHHELD_AIR_PROPERTY_RANGE: only 200--350 K, 0.8--2 bar dry-air screening range")
        if abs(self.relative_humidity) > 1e-15:
            raise PhysicalScopeError("WITHHELD_WET_AIR_NH3_ABSORPTION_FOG_UNIMPLEMENTED")
        if abs(self.nh3_mass_fraction) > 1e-15:
            raise PhysicalScopeError("WITHHELD_BACKGROUND_NH3_MULTICOMPONENT_FILM")
        if self.relative_velocity_m_s < 0 or self.diffusivity_ref_m2_s <= 0:
            raise PhysicalScopeError("invalid velocity or NH3-air diffusivity reference")
        if not 0.0 <= self.diffusivity_relative_uncertainty <= 1.0:
            raise PhysicalScopeError("invalid diffusivity uncertainty declaration")

    def air_properties(self) -> dict:
        self.validate()
        t, p = self.temperature_K, self.pressure_Pa
        return {
            "density_kg_m3": float(PropsSI("Dmass", "T", t, "P", p, "Air")),
            "cp_J_kg_K": float(PropsSI("Cpmass", "T", t, "P", p, "Air")),
            "viscosity_Pa_s": float(PropsSI("VISCOSITY", "T", t, "P", p, "Air")),
            "conductivity_W_m_K": float(PropsSI("CONDUCTIVITY", "T", t, "P", p, "Air")),
            "diffusivity_m2_s": self.diffusivity_ref_m2_s * (t / self.diffusivity_ref_temperature_K) ** self.diffusivity_exponent
                                * self.diffusivity_ref_pressure_Pa / p,
            "diffusivity_reference": "user-declared Dref; Fuller-Schettler-Giddings T^1.75/P low-pressure scaling",
            "diffusivity_relative_uncertainty": self.diffusivity_relative_uncertainty,
        }


@dataclass(frozen=True)
class NH3SaturationState:
    temperature_K: float
    pressure_Pa: float
    liquid_density_kg_m3: float
    liquid_enthalpy_J_kg: float
    vapour_enthalpy_J_kg: float
    liquid_cp_J_kg_K: float

    @property
    def latent_heat_J_kg(self) -> float:
        return self.vapour_enthalpy_J_kg - self.liquid_enthalpy_J_kg


class CoolPropNH3:
    """Single-reference saturation properties with explicit liquid bounds."""

    triple_temperature_K = float(PropsSI("Ttriple", NH3))
    critical_temperature_K = float(PropsSI("Tcrit", NH3))

    @classmethod
    def saturation(cls, temperature_K: float) -> NH3SaturationState:
        if not math.isfinite(temperature_K):
            raise PhysicalScopeError("nonfinite NH3 droplet temperature")
        if not cls.triple_temperature_K < temperature_K < cls.critical_temperature_K:
            raise PhysicalScopeError(
                f"WITHHELD_NH3_LIQUID_BOUND: T={temperature_K} K outside "
                f"({cls.triple_temperature_K}, {cls.critical_temperature_K}) K"
            )
        try:
            return NH3SaturationState(
                temperature_K=temperature_K,
                pressure_Pa=float(PropsSI("P", "T", temperature_K, "Q", 0, NH3)),
                liquid_density_kg_m3=float(PropsSI("Dmass", "T", temperature_K, "Q", 0, NH3)),
                liquid_enthalpy_J_kg=float(PropsSI("Hmass", "T", temperature_K, "Q", 0, NH3)),
                vapour_enthalpy_J_kg=float(PropsSI("Hmass", "T", temperature_K, "Q", 1, NH3)),
                liquid_cp_J_kg_K=float(PropsSI("Cpmass", "T", temperature_K, "Q", 0, NH3)),
            )
        except Exception as exc:
            raise PhysicalScopeError(f"WITHHELD_COOLPROP_NH3_SATURATION: {exc}") from exc


@dataclass(frozen=True)
class State:
    liquid_mass_kg: float
    temperature_K: float
    vapour_mass_kg: float = 0.0
    vapour_energy_J: float = 0.0
    ambient_heat_J: float = 0.0
    thermostat_work_J: float = 0.0
    time_s: float = 0.0


class CoolPropNH3DryAirDroplet:
    """Semi-implicit energy-conservative NH3 drop in prescribed dry air."""

    def __init__(self, ambient: AmbientDryAir, *, initial_temperature_K: float,
                 initial_diameter_m: float, mode: str = "conservative"):
        ambient.validate()
        if mode not in {"conservative", "isothermal_fixture", "no_evaporation_fixture"}:
            raise PhysicalScopeError("unsupported mode")
        if not math.isfinite(initial_diameter_m) or initial_diameter_m <= 0:
            raise PhysicalScopeError("initial diameter must be positive")
        props = CoolPropNH3.saturation(initial_temperature_K)
        if props.pressure_Pa >= ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING: p_sat >= ambient pressure")
        self.ambient, self.mode = ambient, mode
        self.initial_temperature_K = initial_temperature_K
        mass = math.pi / 6.0 * props.liquid_density_kg_m3 * initial_diameter_m**3
        self.initial = State(mass, initial_temperature_K)
        self.state = self.initial

    def props(self, temperature_K: float | None = None) -> NH3SaturationState:
        return CoolPropNH3.saturation(self.state.temperature_K if temperature_K is None else temperature_K)

    def diameter_m(self, mass_kg: float | None = None, temperature_K: float | None = None) -> float:
        mass = self.state.liquid_mass_kg if mass_kg is None else mass_kg
        if mass <= 0: return 0.0
        rho = self.props(temperature_K).liquid_density_kg_m3
        return (6.0 * mass / (math.pi * rho)) ** (1.0 / 3.0)

    def transfer(self) -> dict:
        s, air = self.props(), self.ambient.air_properties()
        if s.pressure_Pa >= self.ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING: p_sat >= ambient pressure")
        d = self.diameter_m()
        if d <= 0:
            return {"mass_rate_kg_s": 0.0, "heat_rate_W": 0.0, "diameter_m": 0.0}
        y = s.pressure_Pa / self.ambient.pressure_Pa
        ys = y * M_NH3 / (y * M_NH3 + (1-y) * M_AIR)
        bm = ys / (1-ys)
        re = air["density_kg_m3"] * self.ambient.relative_velocity_m_s * d / air["viscosity_Pa_s"]
        sc = air["viscosity_Pa_s"] / (air["density_kg_m3"] * air["diffusivity_m2_s"])
        pr = air["cp_J_kg_K"] * air["viscosity_Pa_s"] / air["conductivity_W_m_K"]
        sh = 2 + 0.6 * math.sqrt(re) * sc**(1/3)
        nu = 2 + 0.6 * math.sqrt(re) * pr**(1/3)
        mdot = math.pi*d*air["density_kg_m3"]*air["diffusivity_m2_s"]*sh*math.log1p(bm)
        qdot = math.pi*d*air["conductivity_W_m_K"]*nu*(self.ambient.temperature_K-self.state.temperature_K)
        return {"diameter_m": d, "surface_pressure_Pa": s.pressure_Pa, "surface_mass_fraction": ys,
                "mass_rate_kg_s": mdot, "heat_rate_W": qdot, "reynolds": re, "sh": sh, "nu": nu,
                "spalding_mass": bm, "air": air}

    def _energy_root(self, *, target_energy_J: float, remaining_mass_kg: float, evaporated_mass_kg: float) -> float:
        lo = CoolPropNH3.triple_temperature_K + 1e-6
        hi = CoolPropNH3.critical_temperature_K - 1e-6
        def residual(t: float) -> float:
            p = CoolPropNH3.saturation(t)
            return remaining_mass_kg*p.liquid_enthalpy_J_kg + evaporated_mass_kg*p.vapour_enthalpy_J_kg - target_energy_J
        flo, fhi = residual(lo), residual(hi)
        if flo > 0 or fhi < 0:
            raise PhysicalScopeError("WITHHELD_ENERGY_STATE_OUTSIDE_NH3_LIQUID_RANGE")
        for _ in range(120):
            mid=(lo+hi)/2; fm=residual(mid)
            if abs(fm) <= max(1e-12, abs(target_energy_J)*1e-12): return mid
            if fm < 0: lo=mid
            else: hi=mid
        return (lo+hi)/2

    def energy_residual_J(self) -> float:
        initial_e = self.initial.liquid_mass_kg * CoolPropNH3.saturation(self.initial.temperature_K).liquid_enthalpy_J_kg
        final_e = self.state.liquid_mass_kg * self.props().liquid_enthalpy_J_kg + self.state.vapour_energy_J
        return initial_e + self.state.ambient_heat_J + self.state.thermostat_work_J - final_e

    def step(self, dt_s: float) -> dict:
        if not math.isfinite(dt_s) or dt_s <= 0: raise PhysicalScopeError("positive finite dt required")
        old = self.state
        if old.liquid_mass_kg <= 0: return {"state": old, "energy_residual_J": self.energy_residual_J()}
        oldp, t = self.props(), self.transfer()
        if self.mode == "no_evaporation_fixture":
            dm=q=work=0.0; tnew=old.temperature_K
        else:
            dm=min(old.liquid_mass_kg, t["mass_rate_kg_s"]*dt_s); q=t["heat_rate_W"]*dt_s
            if self.mode == "isothermal_fixture":
                tnew=old.temperature_K; work=dm*(oldp.vapour_enthalpy_J_kg-oldp.liquid_enthalpy_J_kg)-q
            else:
                work=0.0
                target=old.liquid_mass_kg*oldp.liquid_enthalpy_J_kg+q
                tnew=self._energy_root(target_energy_J=target, remaining_mass_kg=old.liquid_mass_kg-dm, evaporated_mass_kg=dm)
        newp=CoolPropNH3.saturation(tnew)
        if newp.pressure_Pa >= self.ambient.pressure_Pa:
            raise PhysicalScopeError("WITHHELD_SURFACE_BOILING_AFTER_ENERGY_UPDATE")
        self.state=State(old.liquid_mass_kg-dm,tnew,old.vapour_mass_kg+dm,
                         old.vapour_energy_J+dm*newp.vapour_enthalpy_J_kg,
                         old.ambient_heat_J+q,old.thermostat_work_J+work,old.time_s+dt_s)
        return {"state": self.state, **t, "energy_residual_J": self.energy_residual_J(),
                "liquid_density_kg_m3": newp.liquid_density_kg_m3,
                "liquid_cp_J_kg_K": newp.liquid_cp_J_kg_K,
                "latent_heat_J_kg": newp.latent_heat_J_kg}

    def run(self, *, until_s: float, dt_s: float) -> dict:
        rows=[]
        while self.state.time_s < until_s-1e-15 and self.state.liquid_mass_kg>0:
            row=self.step(min(dt_s,until_s-self.state.time_s)); rows.append({k:v for k,v in row.items() if k!="state"}|{"time_s":self.state.time_s,"temperature_K":self.state.temperature_K,"liquid_mass_kg":self.state.liquid_mass_kg,"diameter_m":self.diameter_m()})
        return {"status":"COOLPROP_NH3_DRY_AIR_DROPLET_CANDIDATE_NOT_SPRAY_FIELD_VALIDATED",
                "initial":vars(self.initial),"final":vars(self.state),"rows":rows,
                "energy_residual_J":self.energy_residual_J(),
                "bounds":{"triple_temperature_K":CoolPropNH3.triple_temperature_K,"critical_temperature_K":CoolPropNH3.critical_temperature_K},
                "scope":{"RH":0,"wet_air":False,"surface_boiling":False,"spray_or_rainout":False,"PSS_state":False}}
