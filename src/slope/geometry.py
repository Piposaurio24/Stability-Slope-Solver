"""The slope cross-section: ground surface, layers, water, surface loads and model base.

Layer geometry: the top of the first layer is the ground surface; the top of
every other layer is the bottom of the layer above it. The last layer has no
bottom and extends down indefinitely. A point lying exactly on a boundary
belongs to the layer below it, so a layer that pinches out to zero thickness
is skipped. The model base, if given, is the elevation no slip surface may
go below (bedrock, or the bottom of the soil investigated).

The model also answers what step 6 needs at each slice base: the pore pressure,
the vertical stress from the soil above, and the surcharge on a strip of ground.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .loads import Surcharge
from .soils import Soil
from .water import Water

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
    """A 2D slope cross-section: ground surface, soil layers top to bottom, water and loads.

    Built by slope.inputs.load_model, which checks the geometry first.
    """

    name: str
    surface: np.ndarray  # (n, 2) polyline in ft, x strictly increasing
    layers: tuple[Layer, ...]
    water: Water = field(default_factory=Water)  # dry unless given
    loads: tuple[Surcharge, ...] = ()
    base: float | None = None  # elevation (ft) slip surfaces may not go below; None = no limit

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

    def _check_below_ground(self, x: float | np.ndarray, y: float | np.ndarray) -> np.ndarray:
        """Ground elevation at x, after checking no point (x, y) is above it."""
        ground = np.asarray(self.ground_elevation(x), dtype=float)
        above = np.asarray(y, dtype=float) > ground + GROUND_TOL
        if np.any(above):
            raise ValueError(f"point ({x}, {y}) is above the ground surface")
        return ground

    def layer_index_at(self, x: float, y: float) -> int:
        """Index into `layers` of the layer at point (x, y)."""
        if y > self.ground_elevation(x) + GROUND_TOL:
            raise ValueError(f"point ({x:g}, {y:g}) is above the ground surface")
        for i, layer in enumerate(self.layers):
            if y > layer.bottom_elevation(x):
                return i
        # Only reachable on the last layer's bottom, which is -inf.
        return len(self.layers) - 1

    def layer_indices(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        """layer_index_at for many points at once (no check that they are below the ground)."""
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        index = np.full(np.broadcast(x, y).shape, len(self.layers) - 1)
        for i in reversed(range(len(self.layers) - 1)):  # the last layer's bottom is -inf
            index = np.where(y > self.layers[i].bottom_elevation(x), i, index)
        return index

    def soil_at(self, x: float, y: float) -> Soil:
        """The soil at point (x, y)."""
        return self.layers[self.layer_index_at(x, y)].soil

    def vertical_stress(self, x: float | np.ndarray, y: float | np.ndarray) -> float | np.ndarray:
        """Vertical total stress (psf) at (x, y) from the soil above it: the sum of gamma times
        thickness over the layers. Surface loads are not included."""
        top = self._check_below_ground(x, y)
        y = np.asarray(y, dtype=float)
        sigma = np.zeros(np.broadcast(top, y).shape)
        for layer in self.layers:
            bottom = layer.bottom_elevation(x)
            sigma += layer.soil.unit_weight * np.clip(top - np.maximum(bottom, y), 0.0, None)
            top = bottom
        return sigma[()]

    def pore_pressure(self, x: float | np.ndarray, y: float | np.ndarray) -> float | np.ndarray:
        """Pore-water pressure u (psf) at (x, y); see slope.water.Water for the three options."""
        self._check_below_ground(x, y)
        w = self.water
        y = np.asarray(y, dtype=float)
        if w.line is not None:
            head = np.interp(x, w.line[:, 0], w.line[:, 1]) - y
            return (w.unit_weight * np.maximum(head, 0.0))[()]
        if w.ru is not None:
            return w.ru * self.vertical_stress(x, y)
        return np.zeros(np.broadcast(np.asarray(x, dtype=float), y).shape)[()]

    def surcharge_force(self, a: float | np.ndarray, b: float | np.ndarray) -> float | np.ndarray:
        """Total vertical surface load (lb/ft) on the ground between x = a and x = b."""
        a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        total = np.zeros(np.broadcast(a, b).shape)
        for load in self.loads:
            total += load.q * np.maximum(0.0, np.minimum(b, load.x_end) - np.maximum(a, load.x_start))
        return total[()]

    def breakpoints(self) -> np.ndarray:
        """Every x where the ground, a layer boundary, the piezometric line or a load changes
        slope or starts or stops, inside the model. Step 6 puts slice boundaries at these."""
        xs = [self.surface[:, 0]]
        xs += [layer.bottom[:, 0] for layer in self.layers if layer.bottom is not None]
        if self.water.line is not None:
            xs.append(self.water.line[:, 0])
        xs += [np.array([load.x_start, load.x_end]) for load in self.loads]
        x = np.unique(np.concatenate(xs))
        return x[(x >= self.x_min) & (x <= self.x_max)]
