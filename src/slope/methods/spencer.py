"""Spencer: FS and interslice angle theta satisfying force and moment equilibrium (step 9).

The interslice forces all act at one angle theta. Equilibrium of a slice
normal and parallel to its base gives the net interslice force on it
(docs/theory.md):

    Q = [A / F - D] / [cos(alpha - theta) + sin(alpha - theta) tan(phi') / F]
    A = c' l + [(W + Q_s) cos(alpha) - u l] tan(phi'),   D = (W + Q_s) sin(alpha)

where Q_s is the surcharge. Q acts along the direction of sliding, tilted down
by theta, through the middle of the base. The whole mass is in equilibrium when

    force:   sum Q = 0                        -> F_f(theta)
    moment:  sum Q cos(alpha - theta) = 0     -> F_m(theta)   (moments about the centre, / R)

For a given theta each is solved for F by fixed-point iteration, like Bishop,
since both rearrange to F = sum(A w / m) / sum(D w / m), with m the
denominator above and w = 1 or cos(alpha - theta). Spencer's answer is the
theta where F_f = F_m, found with brentq. F_m(0) is Bishop simplified and
F_f(0) is Janbu's simplified F without its correction factor.

Then the interslice forces are added up across the mass, and the line of
thrust (where they act on each slice edge) is found from moment equilibrium of
each slice about the middle of its base. A solution with tension between
slices, or a line of thrust outside the slices, is flagged: it is not
physically acceptable even though F may still be a fair estimate.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from ..slices import Slices
from ._table import format_table
from .bishop import bishop_simplified

TOLERANCE = 1e-10  # on F, in the inner solves; theta is found to the same
MAX_ITERATIONS = 200
THETA_STEP = np.radians(2.5)  # step used to bracket theta, outward from 0
EDGE_MARGIN = 0.05  # the line of thrust is not checked where |Z| < 5% of its largest value


class SpencerError(ValueError):
    """Spencer has no solution on this circle."""


@dataclass(frozen=True)
class SpencerResult:
    """Spencer's answer for one slip circle.

    Interslice values are at the n + 1 slice edges, numbered from left to
    right; the two outer edges are the ends of the mass, where Z = 0.
    """

    fs: float
    theta: float  # interslice angle, radians, positive when the forces point down in the direction of sliding
    slices: Slices
    interslice: np.ndarray  # Q, net interslice force on each slice, lb/ft, along the sliding direction tilted by theta
    normal: np.ndarray  # N', effective normal force on each base, lb/ft
    force: np.ndarray  # Z at each edge, lb/ft; positive in compression
    thrust: np.ndarray  # elevation of the line of thrust at each edge, ft (NaN where not found)
    thrust_ratio: np.ndarray  # its height above the base as a fraction of the edge height (0 base, 1 ground)
    warnings: tuple[str, ...] = ()

    @property
    def theta_degrees(self) -> float:
        return float(np.degrees(self.theta))

    def table(self) -> str:
        """The answer slice by slice, for checking."""
        s = self.slices
        columns = [
            ("i", "", 3, 0, np.arange(1, s.n + 1)),
            ("x", "ft", 8, 2, s.x),
            ("b", "ft", 7, 3, s.width),
            ("alpha", "deg", 7, 2, np.degrees(s.alpha)),
            ("W+Q", "lb/ft", 10, 0, s.weight + s.surcharge),
            ("u", "psf", 7, 1, s.pore_pressure),
            ("N_prime", "lb/ft", 10, 0, self.normal),
            ("Q_interslice", "lb/ft", 12, 0, self.interslice),
            ("Z_right", "lb/ft", 10, 0, self.force[1:]),
            ("thrust_right", "", 12, 3, self.thrust_ratio[1:]),
        ]
        sums = {"Q_interslice": float(np.sum(self.interslice))}
        return format_table(columns, sums, f"F = {self.fs:.4f}, theta = {self.theta_degrees:.2f} deg")


def _terms(slices: Slices):
    load = slices.weight + slices.surcharge
    a = (
        slices.cohesion * slices.base_length
        + (load * np.cos(slices.alpha) - slices.pore_pressure * slices.base_length) * slices.tan_phi
    )
    d = load * np.sin(slices.alpha)
    return a, d


def _solve_f(slices: Slices, theta: float, moment: bool, start: float) -> float:
    """F that satisfies force (moment=False) or moment equilibrium at this theta; NaN if none is found."""
    a, d = _terms(slices)
    c, s = np.cos(slices.alpha - theta), np.sin(slices.alpha - theta)
    w = c if moment else 1.0
    t = slices.tan_phi

    def rhs(f):
        m = c + s * t / f
        return np.sum(a * w / m) / np.sum(d * w / m)

    f = start
    for _ in range(MAX_ITERATIONS):
        f_new = rhs(f)
        if not (np.isfinite(f_new) and f_new > 0):
            break
        if abs(f_new - f) < TOLERANCE * max(1.0, f_new):
            if np.all(c + s * t / f_new > 0):
                return float(f_new)
            break
        f = f_new
    return _solve_f_bracketed(a, d, c, s, t, w, start)


def _solve_f_bracketed(a, d, c, s, t, w, guess) -> float:
    """Fallback: the root of sum(Q w) in F, where every denominator is positive, nearest the guess."""
    if np.any(c <= 0):
        return float("nan")
    low = max(1e-6, float(np.max(-s / c * t)) * (1 + 1e-9) + 1e-12)

    def residual(f):
        return float(np.sum((a / f - d) / (c + s * t / f) * w))

    grid = np.geomspace(low, max(100.0, 10 * guess), 200)
    values = np.array([residual(f) for f in grid])
    change = np.flatnonzero(np.sign(values[:-1]) != np.sign(values[1:]))
    if not change.size:
        return float("nan")
    roots = [brentq(residual, grid[i], grid[i + 1], xtol=1e-12) for i in change]
    return float(min(roots, key=lambda r: abs(r - guess)))


def force_fs(slices: Slices, theta: float, start: float = 1.0) -> float:
    """F_f: the factor of safety from force equilibrium alone, with interslice forces at angle theta (radians)."""
    return _solve_f(slices, theta, moment=False, start=start)


def moment_fs(slices: Slices, theta: float, start: float = 1.0) -> float:
    """F_m: the factor of safety from moment equilibrium alone, with interslice forces at angle theta (radians)."""
    return _solve_f(slices, theta, moment=True, start=start)


def spencer(slices: Slices) -> SpencerResult:
    """Factor of safety and interslice angle of one slip circle by Spencer's method.

    Raises SpencerError if no theta makes force and moment equilibrium agree.
    """
    load = slices.weight + slices.surcharge
    if not np.sum(load * np.sin(slices.alpha)) > 1e-9 * float(np.sum(load)):
        raise SpencerError("no driving moment: the weight does not turn the mass about the centre")

    bishop = bishop_simplified(slices)
    start = bishop.fs if np.isfinite(bishop.fs) and bishop.fs > 0 else 1.0

    def gap(theta):
        return force_fs(slices, theta, start) - moment_fs(slices, theta, start)

    # theta must keep every |alpha - theta| below 90 degrees
    lo = float(np.max(slices.alpha)) - np.pi / 2 + 1e-6
    hi = float(np.min(slices.alpha)) + np.pi / 2 - 1e-6
    theta = _find_theta(gap, lo, hi)
    fs = moment_fs(slices, theta, start)
    return _result(slices, fs, theta)


def _find_theta(gap, lo: float, hi: float) -> float:
    """The theta nearest 0 where gap changes sign, stepping outward from 0 in both directions."""
    previous = {1: (0.0, gap(0.0)), -1: (0.0, gap(0.0))}
    if previous[1][1] == 0:
        return 0.0
    k = 1
    while True:
        moved = False
        for side in (1, -1):
            theta = side * k * THETA_STEP
            if not lo < theta < hi:
                continue
            moved = True
            value = gap(theta)
            last_theta, last_value = previous[side]
            if np.isfinite(value) and np.isfinite(last_value) and np.sign(value) != np.sign(last_value):
                a, b = sorted((last_theta, theta))
                try:
                    return float(brentq(gap, a, b, xtol=1e-12))
                except ValueError:  # gap has no value somewhere inside (near |alpha - theta| = 90 degrees)
                    pass
            previous[side] = (theta, value)
        if not moved:
            raise SpencerError("no interslice angle makes force and moment equilibrium give the same F on this circle")
        k += 1


def _result(slices: Slices, fs: float, theta: float) -> SpencerResult:
    a, d = _terms(slices)
    c, s = np.cos(slices.alpha - theta), np.sin(slices.alpha - theta)
    q = (a / fs - d) / (c + s * slices.tan_phi / fs)
    load = slices.weight + slices.surcharge
    normal = load * np.cos(slices.alpha) - q * s - slices.pore_pressure * slices.base_length

    # g at each edge: the interslice force on the slice to its right, along e; slice i gets g[i] - g[i+1] = Q_i
    g = np.r_[0.0, -np.cumsum(q)]
    g[-1] = 0.0  # the round-off left over from sum Q = 0
    force = slices.direction * g  # e points the way the mass slides: on the right-hand slice, d * g > 0 pushes

    thrust, ratio = _line_of_thrust(slices, theta, g)

    warnings = []
    big = np.abs(force) >= EDGE_MARGIN * np.max(np.abs(force))
    tension = np.flatnonzero((force < 0) & big)
    if tension.size:
        warnings.append(
            f"tension between slices at edge(s) {_edges(slices, tension)}: the solution is not physically "
            "acceptable there (often a tension crack near the crest)"
        )
    outside = np.flatnonzero(big & np.isfinite(ratio) & ((ratio < 0) | (ratio > 1)))
    if outside.size:
        warnings.append(
            f"the line of thrust lies outside the slice at edge(s) {_edges(slices, outside)}: the solution is "
            "not physically acceptable there"
        )
    bad_normal = np.flatnonzero(normal < 0)
    if bad_normal.size:
        which = ", ".join(str(i + 1) for i in bad_normal)
        warnings.append(f"negative effective normal force N' on slice(s) {which}")

    return SpencerResult(
        fs=float(fs),
        theta=float(theta),
        slices=slices,
        interslice=q,
        normal=normal,
        force=force,
        thrust=thrust,
        thrust_ratio=ratio,
        warnings=tuple(warnings),
    )


def _edges(slices: Slices, indices: np.ndarray) -> str:
    return ", ".join(f"x = {slices.edges[i]:.1f}" for i in indices)


def _line_of_thrust(slices: Slices, theta: float, g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Elevation of the interslice force at each edge, and its height as a fraction of the edge.

    Every other force on a slice passes through the middle of its base, so the
    two interslice forces must have no moment about that point. Starting from
    the left end, where the force is zero, each edge's elevation follows from
    the one before. Edges where the force is negligible are left as NaN.
    """
    n = slices.n
    x = slices.edges
    ex, ey = slices.direction * np.cos(theta), -np.sin(theta)  # the direction e in x, y
    thrust = np.full(n + 1, np.nan)
    scale = np.max(np.abs(g)) if np.any(g) else 1.0
    moment_left = 0.0  # moment of g[i] e at the left edge of slice i about the slice's base middle
    for i in range(n):
        xm, ym = slices.x[i], slices.y_base[i]
        if i > 0 and np.isfinite(thrust[i]):
            moment_left = g[i] * ((x[i] - xm) * ey - (thrust[i] - ym) * ex)
        elif i > 0:
            moment_left = 0.0
        # g[i+1] at the right edge must balance it: g[i+1] * ((x[i+1] - xm) ey - (y - ym) ex) = moment_left
        if i + 1 < n and abs(g[i + 1]) > 1e-9 * scale:
            thrust[i + 1] = ym + ((x[i + 1] - xm) * ey - moment_left / g[i + 1]) / ex

    base = slices.circle.base_elevation(x)
    if slices.ground_at_edges is None:
        ratio = np.full(n + 1, np.nan)
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = (thrust - base) / (slices.ground_at_edges - base)
    return thrust, ratio
