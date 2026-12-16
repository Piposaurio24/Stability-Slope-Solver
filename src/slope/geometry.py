"""The slope cross-section: ground surface, layer boundaries, soil at a point.

Layer geometry: the top of the first layer is the ground surface; the top of
every other layer is the bottom of the layer above it. The last layer has no
bottom and extends down indefinitely. A point lying exactly on a boundary
belongs to the layer below it, so a layer that pinches out to zero thickness
is skipped.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .soils import Soil

# How far above the ground surface (ft) a point may sit and still count as
# on the ground, to absorb floating-point round-off.
GROUND_TOL = 1e-9


@dataclass(frozen=True, eq=False)
class Layer:
    """A band of one soil between the boundary above it and its own bottom."""

    soil: Soil
    bottom: np.ndarray | None = None  # (n, 2) polyline in ft; None = no bottom

    def bottom_elevation(self, x: float | np.ndarray) -> float | np.ndarray:
        """Elevation (ft) of this layer's lower boundary at x; -inf if it has none."""
        if self.bottom is None:
            return np.full_like(np.asarray(x, dtype=float), -np.inf)[()]
        return np.interp(x, self.bottom[:, 0], self.bottom[:, 1])


@dataclass(frozen=True, eq=False)
class SlopeModel:
    """A 2D slope cross-section: ground surface plus soil layers, top to bottom.

    Built by slope.inputs.load_model, which checks the geometry first.
    """

    name: str
    surface: np.ndarray  # (n, 2) polyline in ft, x strictly increasing
    layers: tuple[Layer, ...]

    @property
    def x_min(self) -> float:
        return float(self.surface[0, 0])

    @property
    def x_max(self) -> float:
        return float(self.surface[-1, 0])

    def _check_x(self, x: float | np.ndarray) -> None:
        xa = np.asarray(x, dtype=float)
        if np.any(xa < self.x_min) or np.any(xa > self.x_max):
            raise ValueError(f"x outside the model ({self.x_min:g} to {self.x_max:g} ft): {x}")

    def ground_elevation(self, x: float | np.ndarray) -> float | np.ndarray:
        """Ground surface elevation (ft) at x."""
        self._check_x(x)
        return np.interp(x, self.surface[:, 0], self.surface[:, 1])

    def layer_index_at(self, x: float, y: float) -> int:
        """Index into `layers` of the layer at point (x, y)."""
        if y > self.ground_elevation(x) + GROUND_TOL:
            raise ValueError(f"point ({x:g}, {y:g}) is above the ground surface")
        for i, layer in enumerate(self.layers):
            if y > layer.bottom_elevation(x):
                return i
        # Only reachable on the last layer's bottom, which is -inf.
        return len(self.layers) - 1

    def soil_at(self, x: float, y: float) -> Soil:
        """The soil at point (x, y)."""
        return self.layers[self.layer_index_at(x, y)].soil
