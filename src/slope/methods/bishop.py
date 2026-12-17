"""Bishop simplified: fixed-point iteration on FS (step 8).

    F = sum{[c' b + (W + Q - u b) tan(phi')] / m_alpha} / sum[(W + Q) sin(alpha)]
    m_alpha = cos(alpha) + sin(alpha) tan(phi') / F

Vertical equilibrium of each slice with horizontal interslice forces, and
moment equilibrium of the whole mass about the circle's centre
(docs/theory.md). F is on both sides, so it is found by iteration: start from
the ordinary method's F, put it into the right-hand side, repeat until two
values differ by less than the tolerance (1e-4), stopping after 100 tries.

Where m_alpha is small (below 0.2, Whitman & Bailey 1967), usually at the toe
where alpha is steeply negative, the normal force on that slice blows up and
F is unreliable. Where it is zero or negative the normal force has the wrong
sign and F means nothing, even if the iteration settles on a value. The
result reports such slices in its warnings rather than hiding them; if the
iteration itself breaks down (a negative F), fs is NaN.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..slices import Slices
from ._table import format_table
from .oms import ordinary_method

TOLERANCE = 1e-4
MAX_ITERATIONS = 100
M_ALPHA_WARNING = 0.2


@dataclass(frozen=True)
class BishopResult:
    """Bishop simplified's answer for one slip circle.

    resisting and driving are the two sums in the equation at the final F, in
    lb/ft (the moments about the centre divided by the radius).
    """

    fs: float
    slices: Slices
    iterations: int  # right-hand side evaluations used
    converged: bool
    start: float  # the F the iteration started from
    m_alpha: np.ndarray  # at the final F
    normal: np.ndarray  # N', effective normal force on each base, lb/ft
    resisting: float  # sum of [c' b + (W + Q - u b) tan(phi')] / m_alpha, lb/ft
    driving: float  # sum of (W + Q) sin(alpha), lb/ft
    warnings: tuple[str, ...] = ()

    def table(self) -> str:
        """The last iteration slice by slice, laid out like a hand calculation, for checking."""
        s = self.slices
        load = s.weight + s.surcharge
        columns = [
            ("i", "", 3, 0, np.arange(1, s.n + 1)),
            ("x", "ft", 8, 2, s.x),
            ("b", "ft", 7, 3, s.width),
            ("alpha", "deg", 7, 2, np.degrees(s.alpha)),
            ("W+Q", "lb/ft", 10, 0, load),
            ("u", "psf", 7, 1, s.pore_pressure),
            ("m_alpha", "", 8, 4, self.m_alpha),
            ("N_prime", "lb/ft", 10, 0, self.normal),
            ("numerator/m_alpha", "lb/ft", 17, 0, _numerator(s) / self.m_alpha),
            ("W_sin_alpha", "lb/ft", 12, 0, load * np.sin(s.alpha)),
        ]
        sums = {"numerator/m_alpha": self.resisting, "W_sin_alpha": self.driving}
        how = f"{self.iterations} iterations from F = {self.start:.4f}"
        if not self.converged:
            how += ", not converged"
        return format_table(
            columns,
            sums,
            f"F = {self.resisting:.0f} / {self.driving:.0f} = {self.resisting / self.driving:.4f} ({how})",
        )


def _numerator(slices: Slices) -> np.ndarray:
    """c' b + (W + Q - u b) tan(phi') for each slice, lb/ft."""
    load = slices.weight + slices.surcharge
    return slices.cohesion * slices.width + (load - slices.pore_pressure * slices.width) * slices.tan_phi


def bishop_simplified(
    slices: Slices,
    tolerance: float = TOLERANCE,
    max_iterations: int = MAX_ITERATIONS,
    start: float | None = None,
) -> BishopResult:
    """Factor of safety of one slip circle by Bishop's simplified method.

    start: the F to begin from; by default the ordinary method's F, or 1 if
    that is not a usable positive number.
    """
    if not tolerance > 0:
        raise ValueError(f"tolerance must be positive, got {tolerance:g}")
    if max_iterations < 1:
        raise ValueError(f"max_iterations must be at least 1, got {max_iterations}")
    if start is None:
        start = ordinary_method(slices).fs
        if not (np.isfinite(start) and start > 0):
            start = 1.0
    elif not (np.isfinite(start) and start > 0):
        raise ValueError(f"start must be a positive number, got {start:g}")

    load = slices.weight + slices.surcharge
    sin_a, cos_a = np.sin(slices.alpha), np.cos(slices.alpha)
    numerator = _numerator(slices)
    driving = float(np.sum(load * sin_a))
    if not driving > 1e-9 * float(np.sum(load)):  # same test as the ordinary method
        return _result(slices, float("inf"), 0, True, start, driving, numerator, ["no driving moment: F is infinite"])

    warnings = []
    f = start
    converged = False
    for iterations in range(1, max_iterations + 1):
        m_alpha = cos_a + sin_a * slices.tan_phi / f
        f_new = float(np.sum(numerator / m_alpha)) / driving
        if not (np.isfinite(f_new) and f_new > 0):
            warnings.append(
                f"the iteration broke down at iteration {iterations} (F = {f_new:g}): m_alpha reached zero or "
                "below on some slice, so this circle has no Bishop solution"
            )
            f = float("nan")
            break
        step, f = abs(f_new - f), f_new
        if step < tolerance:
            converged = True
            break
    else:
        warnings.append(f"did not converge in {max_iterations} iterations; the last two F differ by {step:.2g}")

    return _result(slices, f, iterations, converged, start, driving, numerator, warnings)


def _list(indices: np.ndarray, m_alpha: np.ndarray) -> str:
    return ", ".join(f"{i + 1} ({m_alpha[i]:.2f})" for i in indices)


def _result(slices, f, iterations, converged, start, driving, numerator, warnings) -> BishopResult:
    sin_a, cos_a = np.sin(slices.alpha), np.cos(slices.alpha)
    tan_phi_f = slices.tan_phi / f if np.isfinite(f) and f > 0 else np.zeros(slices.n)
    m_alpha = cos_a + sin_a * tan_phi_f
    load = slices.weight + slices.surcharge
    # vertical equilibrium of the slice: N' m_alpha = W + Q - u b - c' l sin(alpha) / F
    cohesion_term = slices.cohesion * slices.base_length * sin_a / f if np.isfinite(f) and f > 0 else 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        normal = (load - slices.pore_pressure * slices.width - cohesion_term) / m_alpha
        resisting = float(np.sum(numerator / m_alpha))

    warnings = list(warnings)
    if np.isfinite(f):
        negative = np.flatnonzero(m_alpha <= 0)
        small = np.flatnonzero((m_alpha > 0) & (m_alpha < M_ALPHA_WARNING))
        if negative.size:
            warnings.append(
                f"m_alpha at or below zero on slice(s) {_list(negative, m_alpha)}: the normal force there has the "
                "wrong sign, so this F has no physical meaning"
            )
        if small.size:
            warnings.append(
                f"m_alpha below {M_ALPHA_WARNING} on slice(s) {_list(small, m_alpha)}: the base is steep against the "
                "sliding direction there and F is unreliable (Whitman & Bailey 1967)"
            )

    return BishopResult(
        fs=f,
        slices=slices,
        iterations=iterations,
        converged=converged,
        start=start,
        m_alpha=m_alpha,
        normal=normal,
        resisting=resisting,
        driving=driving,
        warnings=tuple(warnings),
    )
