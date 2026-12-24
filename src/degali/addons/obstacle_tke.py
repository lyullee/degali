"""Reduced one-equation turbulence closure for shallow obstacle transport.

The dense-layer solver does not resolve the full Reynolds-stress tensor.  This
module supplies the smallest conservative coupling that is useful there: a
cell-wise turbulent kinetic-energy (TKE) state with production at finite wall
faces, local shear production, and length-scale dissipation.  It produces a
bounded scalar eddy diffusivity; it never creates gas mass, species, or
momentum.

The closure is intentionally optional.  Its constants are model constants,
not receptor-derived parameters.  A caller must supply the atmospheric
background TKE from an independent meteorological record.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


@dataclass(frozen=True)
class ObstacleOneEquationTKE:
    """Local production--dissipation TKE closure on a horizontal FV patch."""

    mixing_length_m: float
    wall_production_coefficient: float = 1.0
    shear_production_coefficient: float = 1.0
    dissipation_coefficient: float = 0.16431676725154984
    turbulent_schmidt_number: float = 0.7
    maximum_eddy_diffusivity_m2_s: float = 10.0

    def __post_init__(self) -> None:
        for value, name, positive in (
            (self.mixing_length_m, "mixing_length_m", True),
            (self.wall_production_coefficient,
             "wall_production_coefficient", False),
            (self.shear_production_coefficient,
             "shear_production_coefficient", False),
            (self.dissipation_coefficient, "dissipation_coefficient", True),
            (self.turbulent_schmidt_number, "turbulent_schmidt_number", True),
            (self.maximum_eddy_diffusivity_m2_s,
             "maximum_eddy_diffusivity_m2_s", True),
        ):
            if not math.isfinite(value) or (value <= 0.0 if positive else value < 0.0):
                qualifier = "positive" if positive else "non-negative"
                raise ValueError(f"{name} must be finite and {qualifier}")

    @staticmethod
    def ambient_tke_from_intensities(*, reference_speed_m_s: float,
                                     streamwise_intensity: float,
                                     crosswind_intensity: float,
                                     vertical_intensity: float) -> float:
        """Return ``0.5*(sigma_u^2 + sigma_v^2 + sigma_w^2)``.

        Intensities are fractional RMS values referred to the supplied mean
        speed.  This conversion is independent of gas concentration data.
        """
        values = (reference_speed_m_s, streamwise_intensity,
                  crosswind_intensity, vertical_intensity)
        if any(not math.isfinite(value) or value < 0.0 for value in values):
            raise ValueError("reference speed and intensities must be finite and non-negative")
        return 0.5 * reference_speed_m_s**2 * (
            streamwise_intensity**2 + crosswind_intensity**2
            + vertical_intensity**2
        )

    def eddy_diffusivity_m2_s(self, tke_m2_s2: np.ndarray) -> np.ndarray:
        """Return a bounded scalar diffusivity using a mixing-length relation."""
        tke = np.asarray(tke_m2_s2, dtype=float)
        if np.any(~np.isfinite(tke)) or np.any(tke < 0.0):
            raise ValueError("tke must be finite and non-negative")
        # C_mu^(1/4) l sqrt(k) / Sc_t, with C_mu = 0.09.
        value = (0.09**0.25 * self.mixing_length_m * np.sqrt(tke)
                 / self.turbulent_schmidt_number)
        return np.minimum(value, self.maximum_eddy_diffusivity_m2_s)

    def advance(self, tke_m2_s2: np.ndarray, *, velocity_x_m_s: np.ndarray,
                velocity_y_m_s: np.ndarray, wall_height_m: np.ndarray,
                cell_size_m: float, dt_s: float) -> np.ndarray:
        """Advance one explicit production--dissipation substep.

        Wall production is ``Cw |U|^3/H`` in cells touching a finite wall;
        resolved horizontal strain supplies ``Cs l^2 |S|^3`` elsewhere.  The
        calculation is local and bounded; turbulent scalar transport is
        handled by the caller's conservative finite-volume diffusion step.
        """
        k = np.asarray(tke_m2_s2, dtype=float)
        u = np.asarray(velocity_x_m_s, dtype=float)
        v = np.asarray(velocity_y_m_s, dtype=float)
        wall = np.asarray(wall_height_m, dtype=float)
        if k.shape != u.shape or k.shape != v.shape or k.shape != wall.shape:
            raise ValueError("tke, velocity, and wall-height fields must share a shape")
        if (np.any(~np.isfinite(k)) or np.any(~np.isfinite(u))
                or np.any(~np.isfinite(v)) or np.any(~np.isfinite(wall))
                or np.any(k < 0.0) or np.any(wall < 0.0)):
            raise ValueError("TKE closure fields must be finite and non-negative where applicable")
        if not math.isfinite(cell_size_m) or cell_size_m <= 0.0:
            raise ValueError("cell_size_m must be finite and positive")
        if not math.isfinite(dt_s) or dt_s < 0.0:
            raise ValueError("dt_s must be finite and non-negative")
        if dt_s == 0.0:
            return k.copy()
        du_dy, du_dx = np.gradient(u, cell_size_m, edge_order=1)
        dv_dy, dv_dx = np.gradient(v, cell_size_m, edge_order=1)
        strain = np.sqrt(2.0 * (du_dx**2 + dv_dy**2)
                         + (du_dy + dv_dx)**2)
        speed = np.hypot(u, v)
        shear_production = (self.shear_production_coefficient
                            * self.mixing_length_m**2 * strain**3)
        wall_production = np.where(
            wall > 0.0,
            self.wall_production_coefficient * speed**3
            / np.maximum(wall, cell_size_m),
            0.0,
        )
        dissipation = (self.dissipation_coefficient * np.power(k, 1.5)
                       / self.mixing_length_m)
        advanced = np.maximum(k + dt_s * (
            shear_production + wall_production - dissipation), 0.0)
        # The diffusivity cap is also a hard numerical CFL contract for the
        # parent transport operator.  Convert it to its equivalent k cap.
        diffusivity_prefactor = (0.09**0.25 * self.mixing_length_m
                                 / self.turbulent_schmidt_number)
        k_cap = (self.maximum_eddy_diffusivity_m2_s
                 / diffusivity_prefactor)**2
        return np.minimum(advanced, k_cap)
