from __future__ import annotations

import numpy as np
import pytest

from degali.addons.obstacle_tke import ObstacleOneEquationTKE


def test_ambient_tke_uses_independent_velocity_intensities() -> None:
    value = ObstacleOneEquationTKE.ambient_tke_from_intensities(
        reference_speed_m_s=3.4,
        streamwise_intensity=0.157,
        crosswind_intensity=0.101,
        vertical_intensity=0.080,
    )
    assert value == pytest.approx(0.238425)


def test_wall_production_raises_tke_and_diffusivity_is_bounded() -> None:
    closure = ObstacleOneEquationTKE(
        mixing_length_m=1.0, maximum_eddy_diffusivity_m2_s=0.5,
    )
    initial = np.full((5, 5), 0.01)
    u = np.full((5, 5), 2.0)
    v = np.zeros((5, 5))
    wall = np.zeros((5, 5))
    wall[2, 2] = 5.0
    advanced = closure.advance(
        initial, velocity_x_m_s=u, velocity_y_m_s=v,
        wall_height_m=wall, cell_size_m=1.0, dt_s=0.1,
    )
    assert advanced[2, 2] > initial[2, 2]
    assert np.all(advanced >= 0.0)
    assert np.max(closure.eddy_diffusivity_m2_s(advanced)) <= 0.5 + 1.0e-15


def test_uniform_quiescent_field_only_dissipates() -> None:
    closure = ObstacleOneEquationTKE(mixing_length_m=1.0)
    initial = np.full((4, 4), 0.1)
    advanced = closure.advance(
        initial, velocity_x_m_s=np.zeros((4, 4)),
        velocity_y_m_s=np.zeros((4, 4)), wall_height_m=np.zeros((4, 4)),
        cell_size_m=1.0, dt_s=0.2,
    )
    assert np.all(advanced < initial)
