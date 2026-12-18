"""Critical slip surface search (step 11).

The critical circle is the one with the lowest factor of safety. The search
has two stages:

1. **Grid.** A rectangle of trial centres, and at each centre a set of radii
   chosen by where the bottom of the circle lies, from the model base (or a
   slope height below the toe) up to the crest. Every circle is cut into
   slices and solved; circles that cannot be sliced, break a limit, or have
   no valid answer count as infinitely safe. The lowest F at each centre is
   kept as a map (the contour plot of step 13).
2. **Refinement.** The best few grid circles, at well separated centres, are
   refined with Nelder-Mead on (x_c, y_c, R), which copes with a surface
   that is not smooth.

When Spencer is asked for, the grid and the first refinement use Bishop
simplified: Spencer costs five to ten times as much per circle and its
critical circle lies next to Bishop's. A last refinement with Spencer starts
from the best Bishop circle.

Limits keep the search to useful circles:

- **min_depth:** the deepest point of the mass, measured vertically from the
  ground to the slip surface, must be at least this. Without it a slope in
  sand (c' = 0) runs to vanishingly shallow circles, whose F tends to the
  infinite-slope value tan(phi') / tan(beta): a true answer, not a useful
  one. Default: 5% of the slope height.
- **entry, exit:** x ranges where the circle may enter the ground (the upper,
  crest end of the mass) and leave it (the toe end).

If the best grid centre lies on the edge of the grid, the minimum may lie
outside it, and a warning says to widen the grid.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
from scipy.optimize import minimize

from .geometry import SlopeModel
from .methods import (
    BishopResult,
    OrdinaryResult,
    SpencerError,
    SpencerResult,
    bishop_simplified,
    ordinary_method,
    spencer,
)
from .slices import Circle, SliceError, Slices, slice_circle

METHODS = ("ordinary", "bishop", "spencer")
PENALTY = 1e9  # F given to a circle that is not allowed, in the refinement


@dataclass(frozen=True)
class Grid:
    """Trial centres: nx by ny points over x and y (ft), and n_radii radii at each."""

    x: tuple[float, float]
    y: tuple[float, float]
    nx: int = 12
    ny: int = 12
    n_radii: int = 12

    def __post_init__(self) -> None:
        if not (self.x[1] > self.x[0] and self.y[1] > self.y[0]):
            raise ValueError(f"the grid needs x and y ranges with max > min, got x {self.x}, y {self.y}")
        if min(self.nx, self.ny, self.n_radii) < 2:
            raise ValueError("the grid needs at least 2 points in x, in y and in radius")


@dataclass(frozen=True)
class Limits:
    """Which circles the search may return. Lengths in ft; None means no limit."""

    min_depth: float | None = None
    entry: tuple[float, float] | None = None  # x range for the crest end of the mass
    exit: tuple[float, float] | None = None  # x range for the toe end

    def allows(self, s: Slices) -> bool:
        if self.min_depth is not None and float(np.max(s.y_top - s.y_base)) < self.min_depth:
            return False
        crest_end, toe_end = (s.x_left[0], s.x_right[-1]) if s.direction > 0 else (s.x_right[-1], s.x_left[0])
        if self.entry is not None and not self.entry[0] <= crest_end <= self.entry[1]:
            return False
        return self.exit is None or self.exit[0] <= toe_end <= self.exit[1]


@dataclass(frozen=True)
class SearchResult:
    """The critical circle and how it was found."""

    circle: Circle
    fs: float
    method: str
    result: OrdinaryResult | BishopResult | SpencerResult  # the method's full answer on the critical circle
    grid: Grid
    limits: Limits
    grid_x: np.ndarray  # centre x of each grid column, ft
    grid_y: np.ndarray  # centre y of each grid row, ft
    grid_fs: np.ndarray  # (ny, nx) lowest F over the radii at each centre, by grid_method; inf where none
    grid_method: str
    evaluations: int  # circles solved, grid and refinement
    seconds: float
    warnings: tuple[str, ...] = field(default=())

    @property
    def slices(self) -> Slices:
        return self.result.slices

    def summary(self) -> str:
        c = self.circle
        lines = [
            f"{self.method.capitalize()}: F = {self.fs:.3f} on the circle centre ({c.xc:.2f}, {c.yc:.2f}) ft, "
            f"R = {c.radius:.2f} ft",
            f"{self.evaluations} circles in {self.seconds:.1f} s",
            *self.warnings,
        ]
        return "\n".join(lines)


def default_grid(model: SlopeModel) -> Grid:
    """A grid over the slope: centres above the face, from just above the crest to 1.5 slope widths higher."""
    s = model.surface
    sloped = np.flatnonzero(np.diff(s[:, 1]) != 0)
    if sloped.size:
        x_lo, x_hi = float(s[sloped[0], 0]), float(s[sloped[-1] + 1, 0])
    else:
        x_lo, x_hi = model.x_min, model.x_max
    top, bottom = float(s[:, 1].max()), float(s[:, 1].min())
    height, width = max(top - bottom, 1e-6), max(x_hi - x_lo, 1e-6)
    return Grid(
        x=(x_lo - 0.25 * width, x_hi + 0.25 * width),
        y=(top + 0.1 * height, top + 1.5 * max(height, width)),
    )


def critical_circle(
    model: SlopeModel,
    method: str = "bishop",
    grid: Grid | None = None,
    limits: Limits | None = None,
    n_slices: int = 30,
    refine: int = 3,
) -> SearchResult:
    """Search for the circle with the lowest factor of safety by `method` ('ordinary', 'bishop' or 'spencer')."""
    if method not in METHODS:
        raise ValueError(f"method must be one of {', '.join(METHODS)}, got {method!r}")
    start = time.perf_counter()
    grid = grid or default_grid(model)
    if limits is None:
        limits = Limits(min_depth=0.05 * float(np.ptp(model.surface[:, 1])))
    grid_method = "bishop" if method == "spencer" else method
    count = [0]

    def fs(circle: Circle, how: str) -> float:
        count[0] += 1
        return _factor_of_safety(model, circle, how, limits, n_slices)

    # 1. the grid
    xs = np.linspace(*grid.x, grid.nx)
    ys = np.linspace(*grid.y, grid.ny)
    bottom = model.base if model.base is not None else 2 * model.surface[:, 1].min() - model.surface[:, 1].max()
    tangents = np.linspace(bottom, model.surface[:, 1].max(), grid.n_radii + 1)[:-1]  # where the circle bottoms out
    grid_fs = np.full((grid.ny, grid.nx), np.inf)
    trials = []  # (F, xc, yc, R, i, j)
    for i, yc in enumerate(ys):
        for j, xc in enumerate(xs):
            for yt in tangents:
                radius = yc - yt
                if radius <= 0:
                    continue
                f = fs(Circle(xc, yc, radius), grid_method)
                if np.isfinite(f):
                    trials.append((f, xc, yc, radius, i, j))
                    grid_fs[i, j] = min(grid_fs[i, j], f)
    if not trials:
        raise SearchError("no circle on the grid cuts a valid sliding mass; check the grid and the limits")

    warnings = []
    trials.sort()
    best_i, best_j = trials[0][4], trials[0][5]
    if best_i in (0, grid.ny - 1) or best_j in (0, grid.nx - 1):
        warnings.append("the lowest F on the grid is at its edge: the minimum may lie outside; widen the grid")

    # 2. refine the best few, at centres at least two grid cells apart
    starts = []
    for f, xc, yc, radius, i, j in trials:
        if all(abs(i - i0) > 1 or abs(j - j0) > 1 for *_, i0, j0 in starts):
            starts.append((f, xc, yc, radius, i, j))
        if len(starts) == refine:
            break
    step = np.array([xs[1] - xs[0], ys[1] - ys[0], abs(tangents[1] - tangents[0])]) / 2

    def refine_from(p0, how, size):
        simplex = np.vstack([p0, p0 + np.diag(size)])
        return minimize(
            lambda p: _penalised(fs(Circle(p[0], p[1], p[2]) if p[2] > 0 else None, how)),
            p0,
            method="Nelder-Mead",
            options={"initial_simplex": simplex, "xatol": 1e-3, "fatol": 1e-6, "maxiter": 800},
        )

    best = min((refine_from(np.array(s[1:4]), grid_method, step) for s in starts), key=lambda r: r.fun)
    if method != grid_method and best.fun < PENALTY:
        best = refine_from(best.x, method, step / 4)
    if best.fun >= PENALTY:
        raise SearchError(f"refinement found no circle with a valid {method} answer")

    circle = Circle(*best.x)
    s = slice_circle(model, circle, n_slices)
    result = solve(s, method)
    for w in result.warnings:
        warnings.append(f"on the critical circle: {w}")
    return SearchResult(
        circle=circle,
        fs=float(result.fs),
        method=method,
        result=result,
        grid=grid,
        limits=limits,
        grid_x=xs,
        grid_y=ys,
        grid_fs=grid_fs,
        grid_method=grid_method,
        evaluations=count[0],
        seconds=time.perf_counter() - start,
        warnings=tuple(warnings),
    )


class SearchError(ValueError):
    """The search found no admissible circle."""


def _penalised(f: float) -> float:
    return f if np.isfinite(f) else PENALTY


def solve(s: Slices, method: str):
    """One method's full answer on a sliced circle: 'ordinary', 'bishop' or 'spencer'."""
    if method == "ordinary":
        return ordinary_method(s)
    if method == "bishop":
        return bishop_simplified(s)
    return spencer(s)


def _factor_of_safety(model: SlopeModel, circle: Circle | None, method: str, limits: Limits, n_slices: int) -> float:
    """F of one circle, or inf if the circle is not allowed or the method has no valid answer on it."""
    if circle is None:
        return np.inf
    try:
        s = slice_circle(model, circle, n_slices)
    except (SliceError, ValueError):
        return np.inf
    if not limits.allows(s):
        return np.inf
    try:
        r = solve(s, method)
    except SpencerError:
        return np.inf
    f = r.fs
    if not (np.isfinite(f) and f > 0):
        return np.inf
    if isinstance(r, BishopResult) and (not r.converged or np.min(r.m_alpha) <= 0):
        return np.inf
    return float(f)
