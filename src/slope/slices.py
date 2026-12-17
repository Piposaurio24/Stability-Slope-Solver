"""Cut a circular slip surface into slices (step 6).

slice_circle(model, circle) finds where the circle cuts the ground, divides
the sliding mass into slices (30 by default) and gives each slice what the
solvers need: width b, base angle alpha, base length l, soil weight W,
surcharge Q, pore pressure u at the middle of its base, and the base soil.

Slice edges are forced at every x where something changes: a bend in the
ground, a layer boundary or the piezometric line, the end of a load, and
where the circle crosses a layer boundary or the piezometric line. Inside a
slice the ground and the layer boundaries are therefore straight and the base
lies in one soil, which makes the weight exact: the layers above the base are
trapezoids, and the base layer is integrated along the arc.

Where the circle meets a line is solved exactly (a quadratic per line
segment), not from a polygon that approximates the circle.

Sign convention (docs/theory.md): alpha is the angle of the circle's tangent
at the middle of the slice, positive where the base rises away from the toe.
With direction = +1 when the mass slides toward +x and -1 toward -x,
sin(alpha) = direction * (xc - x) / R, so the moment arm of a slice's weight
about the centre is R sin(alpha), as the method equations assume.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .geometry import SlopeModel
from .soils import Soil

TOL = 1e-9  # ft; two lengths closer than this are the same
MIN_WIDTH = 1e-6  # ft; forced slice edges closer than this are merged


class SliceError(ValueError):
    """The circle cannot be cut into slices, for example because it misses the slope."""


@dataclass(frozen=True)
class Circle:
    """A trial slip circle: centre (xc, yc) and radius, in ft. Only its lower half is a slip surface."""

    xc: float
    yc: float
    radius: float

    def __post_init__(self) -> None:
        if not self.radius > 0:
            raise ValueError(f"circle radius must be positive, got {self.radius:g}")

    def base_elevation(self, x: float | np.ndarray) -> float | np.ndarray:
        """Elevation (ft) of the lower half of the circle at x."""
        dx = np.asarray(x, dtype=float) - self.xc
        return (self.yc - np.sqrt(np.maximum(self.radius**2 - dx**2, 0.0)))[()]

    def crossings(self, line: np.ndarray) -> np.ndarray:
        """Sorted x of every point where the lower half of the circle meets a polyline."""
        p0, p1 = line[:-1], line[1:]
        d = p1 - p0
        f = p0 - (self.xc, self.yc)
        # |p0 + t d - centre|^2 = R^2, a quadratic in t for each segment
        a = np.einsum("ij,ij->i", d, d)
        b = 2 * np.einsum("ij,ij->i", f, d)
        c = np.einsum("ij,ij->i", f, f) - self.radius**2
        disc = b**2 - 4 * a * c
        hit = disc >= 0
        sq = np.sqrt(np.where(hit, disc, 0.0))
        xs = []
        for t in ((-b - sq) / (2 * a), (-b + sq) / (2 * a)):
            ok = hit & (t >= -1e-12) & (t <= 1 + 1e-12)
            pts = p0[ok] + t[ok, None] * d[ok]
            xs.append(pts[pts[:, 1] <= self.yc + TOL, 0])
        return np.unique(np.concatenate(xs))

    def area_under(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        """Integral of base_elevation from a to b (ft^2), exactly."""

        def prim(u):  # integral of sqrt(R^2 - u^2) du
            r = self.radius
            u = np.clip(u, -r, r)
            return 0.5 * (u * np.sqrt(r**2 - u**2) + r**2 * np.arcsin(u / r))

        return self.yc * (b - a) - (prim(b - self.xc) - prim(a - self.xc))


@dataclass(frozen=True, eq=False)
class Slices:
    """A sliding mass cut into n slices, numbered from left to right. US units; angles in radians.

    Each array has one value per slice; base values are at the middle of the slice.
    """

    circle: Circle
    direction: int  # +1: the mass slides toward +x; -1: toward -x
    x_left: np.ndarray  # ft
    x_right: np.ndarray  # ft
    y_top: np.ndarray  # ground elevation at the middle, ft
    y_base: np.ndarray  # base elevation at the middle, on the circle, ft
    alpha: np.ndarray  # base angle, radians, positive where the base rises away from the toe
    weight: np.ndarray  # W, soil weight, lb/ft
    surcharge: np.ndarray  # Q, surface load on the slice, lb/ft
    pore_pressure: np.ndarray  # u at the base, psf
    soils: tuple[Soil, ...]  # the soil at each base
    ground_at_edges: np.ndarray | None = None  # ground elevation at the n + 1 edges, ft (Spencer's line of thrust)

    @property
    def edges(self) -> np.ndarray:
        """x of the n + 1 slice edges, ft."""
        return np.r_[self.x_left, self.x_right[-1]]

    @property
    def n(self) -> int:
        return len(self.x_left)

    @property
    def x(self) -> np.ndarray:
        """x at the middle of each slice, ft."""
        return (self.x_left + self.x_right) / 2

    @property
    def width(self) -> np.ndarray:
        """b, ft."""
        return self.x_right - self.x_left

    @property
    def base_length(self) -> np.ndarray:
        """l = b / cos(alpha), ft."""
        return self.width / np.cos(self.alpha)

    @property
    def cohesion(self) -> np.ndarray:
        """c' of the soil at each base, psf."""
        return np.array([s.cohesion for s in self.soils])

    @property
    def tan_phi(self) -> np.ndarray:
        """tan(phi') of the soil at each base."""
        return np.array([s.tan_phi for s in self.soils])


def slice_circle(model: SlopeModel, circle: Circle, n_slices: int = 30) -> Slices:
    """Cut the mass above `circle` into about n_slices slices of similar width.

    There can be a few more than n_slices: every stretch between two forced
    edges gets at least one slice. Raises SliceError if the circle does not
    cut out one sliding mass inside the model.
    """
    if n_slices < 1:
        raise ValueError(f"n_slices must be at least 1, got {n_slices}")
    xa, xb = _sliding_mass(model, circle)

    if model.base is not None:
        lowest = circle.yc - circle.radius if xa < circle.xc < xb else min(circle.base_elevation([xa, xb]))
        if lowest < model.base - TOL:
            raise SliceError(f"the circle goes below the model base (y = {model.base:g} ft) to y = {lowest:.4g} ft")

    edges = _slice_edges(model, circle, xa, xb, n_slices)
    xl, xr = edges[:-1], edges[1:]
    x, b = (xl + xr) / 2, xr - xl
    y_top = model.ground_elevation(x)
    y_base = circle.base_elevation(x)

    # Inside a slice every boundary is straight and the arc crosses none of them, so a layer is
    # either wholly above the base (a trapezoid: thickness at the middle times b, exactly),
    # wholly below it, or the base layer (from its top down to the arc).
    weight = np.zeros_like(x)
    arc_area = circle.area_under(xl, xr)
    upper = y_top
    for layer in model.layers:
        lower = layer.bottom_elevation(x)
        above = lower >= y_base
        at_base = ~above & (upper > y_base)
        area = np.where(above, np.clip(upper - lower, 0, None) * b, 0.0)
        area += np.where(at_base, np.clip(upper * b - arc_area, 0, None), 0.0)
        weight += layer.soil.unit_weight * area
        upper = lower

    surcharge = np.array([model.surcharge_force(a, c) for a, c in zip(xl, xr, strict=True)])
    driving = np.sum((weight + surcharge) * (circle.xc - x))
    direction = 1 if driving >= 0 else -1
    alpha = np.arcsin(np.clip(direction * (circle.xc - x) / circle.radius, -1.0, 1.0))

    return Slices(
        circle=circle,
        direction=direction,
        x_left=xl,
        x_right=xr,
        y_top=y_top,
        y_base=y_base,
        alpha=alpha,
        weight=weight,
        surcharge=surcharge,
        pore_pressure=np.asarray(model.pore_pressure(x, y_base), dtype=float),
        soils=tuple(model.soil_at(xi, yi) for xi, yi in zip(x, y_base, strict=True)),
        ground_at_edges=np.asarray(model.ground_elevation(edges), dtype=float),
    )


def _sliding_mass(model: SlopeModel, circle: Circle) -> tuple[float, float]:
    """x where the circle enters and leaves the ground; checks there is one sliding mass."""
    lo = max(circle.xc - circle.radius, model.x_min)
    hi = min(circle.xc + circle.radius, model.x_max)
    if not hi > lo:
        raise SliceError("the circle lies outside the model")

    cuts = circle.crossings(model.surface)
    pts = np.unique(np.concatenate([[lo], cuts[(cuts > lo) & (cuts < hi)], [hi]]))
    mid = (pts[:-1] + pts[1:]) / 2
    inside = model.ground_elevation(mid) - circle.base_elevation(mid) > TOL
    if not inside.any():
        raise SliceError("the circle does not cut into the ground")

    for end, side, edge in ((0, "left", model.x_min), (-1, "right", model.x_max)):
        if inside[end]:
            if pts[end] == edge:
                raise SliceError(f"the circle leaves the model through its {side} edge (x = {edge:g} ft)")
            raise SliceError(
                f"the ground on the {side} rises above the circle's centre, so the sliding mass would not lie "
                "under the lower half of the circle; raise the centre or shorten the radius"
            )

    starts = np.flatnonzero(inside & ~np.r_[False, inside[:-1]])
    if len(starts) > 1:
        raise SliceError("the circle cuts the ground more than twice, giving more than one sliding mass")
    i = starts[0]
    j = i + np.argmin(inside[i:]) - 1  # last interval of the run
    xa, xb = float(pts[i]), float(pts[j + 1])
    if xb - xa < MIN_WIDTH:
        raise SliceError("the circle only grazes the ground")
    return xa, xb


def _slice_edges(model: SlopeModel, circle: Circle, xa: float, xb: float, n: int) -> np.ndarray:
    """Slice edges from xa to xb: the forced ones, with the gaps between split into similar widths."""
    inner = [model.breakpoints()]
    lines = [layer.bottom for layer in model.layers if layer.bottom is not None]
    if model.water.line is not None:
        lines.append(model.water.line)
    inner += [circle.crossings(line) for line in lines]
    inner = np.concatenate(inner)
    inner = np.unique(inner[(inner > xa + MIN_WIDTH) & (inner < xb - MIN_WIDTH)])

    forced = [xa]
    for x in inner:  # merge edges closer together than MIN_WIDTH
        if x - forced[-1] >= MIN_WIDTH:
            forced.append(x)
    forced = np.array([*forced, xb])

    gaps = np.diff(forced)
    ideal = gaps / gaps.sum() * n
    counts = np.maximum(np.floor(ideal).astype(int), 1)
    short = n - counts.sum()
    if short > 0:  # give the rest to the gaps furthest below their share
        counts[np.argsort(counts - ideal)[:short]] += 1

    parts = [np.linspace(a, c, k + 1)[:-1] for a, c, k in zip(forced[:-1], forced[1:], counts, strict=True)]
    return np.concatenate([*parts, [xb]])
