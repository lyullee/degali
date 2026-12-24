"""Receiving-state candidate using the same legacy thermo datum as warm098.

No new EOS is introduced.  The adapter reconstructs a state from independent
NH3/dry-air/water masses plus the *legacy referenced* heat inventory, using
DEGALI's own ``LegacyBackend`` and ``Thermo``.  A failed temperature bracket is
reported as unsupported; it is never clipped into a valid-looking state.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import json
from pathlib import Path

import numpy as np

from degali.core.numerics import brentq
from degali.core.thermo import AmbientConditions, GasProperties, LegacyBackend, Thermo


@dataclass(frozen=True)
class ComponentInventory:
    nh3_kg: float
    dry_air_kg: float
    water_kg: float
    legacy_reference_heat_j: float

    @property
    def mixture_kg(self) -> float:
        return self.nh3_kg + self.dry_air_kg + self.water_kg

    def validate(self) -> None:
        if self.mixture_kg <= 0 or min(self.nh3_kg, self.dry_air_kg, self.water_kg) < 0:
            raise ValueError("positive mixture and nonnegative component masses required")


@dataclass(frozen=True)
class ReceivingState:
    wc: float
    wa: float
    temperature_k: float
    density_kg_m3: float
    mixture_enthalpy_j_kg: float
    legacy_heat_residual_j: float
    status: str = "SUPPORTED_LEGACY_STATE"


@dataclass(frozen=True)
class ReceivingFailure:
    status: str
    reason: str
    lower_k: float
    upper_k: float
    target_h_j_kg: float
    residual_lower_j_kg: float
    residual_upper_j_kg: float


class LegacyReceivingAdapter:
    """Reconstruct source/ambient mixtures within a declared legacy T range."""

    def __init__(self, gas: GasProperties, ambient: AmbientConditions) -> None:
        self.gas, self.ambient = gas, ambient
        self.thermo = Thermo(gas=gas, ambient=ambient, backend=LegacyBackend(), legacy_numerics=False)
        self.thermo.reference_enthalpies()

    @classmethod
    def from_contract(cls, contract_path: str | Path) -> "LegacyReceivingAdapter":
        contract = json.loads(Path(contract_path).read_text(encoding="utf-8"))
        return cls(GasProperties(**contract["gas"]), AmbientConditions(**contract["ambient"]))

    def state(self, inventory: ComponentInventory, *, lower_k: float, upper_k: float) -> ReceivingState | ReceivingFailure:
        inventory.validate()
        if not (0 < lower_k < upper_k):
            raise ValueError("strictly increasing positive temperature bracket required")
        mass = inventory.mixture_kg
        wc, wa = inventory.nh3_kg / mass, inventory.dry_air_kg / mass
        target = inventory.legacy_reference_heat_j / mass
        residual = lambda temp: self.thermo.enthalpy(wc, wa, temp) - target
        lo, hi = residual(lower_k), residual(upper_k)
        if lo == 0.0:
            temp = lower_k
        elif hi == 0.0:
            temp = upper_k
        elif lo * hi > 0.0:
            return ReceivingFailure("UNSUPPORTED_LEGACY_TEMPERATURE_RANGE", "reference enthalpy is outside declared bracket", lower_k, upper_k, target, lo, hi)
        else:
            temp = brentq(residual, lower_k, upper_k, xtol=1e-10, rtol=1e-14)
        mixture = self.thermo.properties(wc, wa, target, ifl=-1, temp=temp)
        return ReceivingState(wc, wa, temp, mixture.rho, target,
                              self.thermo.enthalpy(wc, wa, temp) * mass - inventory.legacy_reference_heat_j)

    def source_node_inventory(self, *, nh3_rate_kg_s: float, wc: float, enthalpy_j_kg_mixture: float,
                              duration_s: float = 1.0) -> ComponentInventory:
        """One source interval, retaining the contract's humidity reconstruction."""
        if nh3_rate_kg_s < 0 or not 0 < wc <= 1 or duration_s <= 0:
            raise ValueError("nonnegative q, 0<w<=1 and positive duration required")
        mixture = nh3_rate_kg_s * duration_s / wc
        carrier = mixture - nh3_rate_kg_s * duration_s
        dry = carrier / (1.0 + self.ambient.humid)
        return ComponentInventory(nh3_rate_kg_s * duration_s, dry, self.ambient.humid * dry,
                                  mixture * enthalpy_j_kg_mixture)

    def composition_basis_inventory(self, *, wc: float, enthalpy_j_kg_mixture: float,
                                   mixture_kg: float = 1.0) -> ComponentInventory:
        """A unit-mixture basis for node-state reconstruction, including q=0 nodes."""
        if not 0 < wc <= 1 or mixture_kg <= 0:
            raise ValueError("0<w<=1 and positive mixture basis required")
        nh3 = mixture_kg * wc
        carrier = mixture_kg - nh3
        dry = carrier / (1.0 + self.ambient.humid)
        return ComponentInventory(nh3, dry, self.ambient.humid * dry,
                                  mixture_kg * enthalpy_j_kg_mixture)

    @staticmethod
    def add(left: ComponentInventory, right: ComponentInventory) -> ComponentInventory:
        return ComponentInventory(left.nh3_kg + right.nh3_kg, left.dry_air_kg + right.dry_air_kg,
                                  left.water_kg + right.water_kg,
                                  left.legacy_reference_heat_j + right.legacy_reference_heat_j)


def warm098_node_regression(contract_path: str | Path, *, lower_k: float, upper_k: float) -> dict:
    """Read-only node regression against stored legacy source temp/rho arrays."""
    contract_path = Path(contract_path)
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    with np.load(contract["source_arrays"]) as z:
        arrays = {name: z[name].copy() for name in ("rate", "wc", "enthalpy", "temp", "rho")}
    adapter = LegacyReceivingAdapter.from_contract(contract_path)
    temp_errors, rho_errors, heat_errors, failures = [], [], [], []
    for index, (q, wc, h, raw_temp, raw_rho) in enumerate(zip(arrays["rate"], arrays["wc"], arrays["enthalpy"], arrays["temp"], arrays["rho"], strict=True)):
        # A zero-rate node still has a stored source composition/state. It is
        # reconstructed on a unit-mixture basis rather than treated as a tiny
        # nonzero source rate.
        inventory = adapter.composition_basis_inventory(wc=float(wc), enthalpy_j_kg_mixture=float(h))
        state = adapter.state(inventory, lower_k=lower_k, upper_k=upper_k)
        if isinstance(state, ReceivingFailure):
            failures.append({"index": index, **asdict(state)})
            continue
        temp_errors.append(state.temperature_k - float(raw_temp))
        rho_errors.append(state.density_kg_m3 - float(raw_rho))
        heat_errors.append(state.legacy_heat_residual_j)
    return {
        "nodes": len(arrays["rate"]), "supported": len(temp_errors), "unsupported": len(failures),
        "temperature_error_max_abs_k": max(map(abs, temp_errors), default=None),
        "density_error_max_abs_kg_m3": max(map(abs, rho_errors), default=None),
        "legacy_heat_residual_max_abs_j": max(map(abs, heat_errors), default=None),
        "failure_examples": failures[:5], "bracket_k": [lower_k, upper_k],
    }
