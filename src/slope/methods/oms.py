"""Ordinary method of slices (Fellenius): closed-form FS, no iteration (step 7).

    F = sum[c' l + N' tan(phi')] / sum[(W + Q) sin(alpha)]

Moment equilibrium of the whole mass about the circle's centre, with the
interslice forces ignored. Each slice's normal force N' comes from resolving
its weight normal to its base. Two forms differ only when there is pore
pressure (docs/theory.md):

    "fellenius"         N' = (W + Q) cos(alpha) - u l           the textbook form
    "effective_weight"  N' = (W + Q - u b) cos(alpha)           pore force taken off the weight

Fredlund & Krahn (1977) use the first, Slide the second. The first is the
default because the validation targets come from Fredlund & Krahn; it is also
the more conservative, and can give a negative N' where pore pressure is high
and the base steep. Negative N' is kept, not set to zero, and reported in the
warnings.

The baseline method, and the starting guess for Bishop (step 8).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np

from ..slices import Slices

Form = Literal["fellenius", "effective_weight"]
FORMS = ("fellenius", "effective_weight")


@dataclass(frozen=True)
class OrdinaryResult:
    """The ordinary method's answer for one slip circle.

    resisting and driving are the two sums in the equation, in lb/ft: the
    moments about the centre divided by the radius. fs = resisting / driving.
    """

    fs: float
    slices: Slices
    form: Form
    normal: np.ndarray  # N', effective normal force on each base, lb/ft
    resisting: float  # sum of c' l + N' tan(phi'), lb/ft
    driving: float  # sum of (W + Q) sin(alpha), lb/ft
    warnings: tuple[str, ...] = ()

    def table(self) -> str:
        """The calculation slice by slice, laid out like a hand calculation, for checking."""
        s = self.slices
        load = s.weight + s.surcharge
        shear = s.cohesion * s.base_length + self.normal * s.tan_phi
        columns = [  # heading, unit, width, decimals, values
            ("i", "", 3, 0, np.arange(1, s.n + 1)),
            ("x", "ft", 8, 2, s.x),
            ("b", "ft", 7, 3, s.width),
            ("alpha", "deg", 7, 2, np.degrees(s.alpha)),
            ("l", "ft", 7, 3, s.base_length),
            ("W+Q", "lb/ft", 10, 0, load),
            ("u", "psf", 7, 1, s.pore_pressure),
            ("N_prime", "lb/ft", 10, 0, self.normal),
            ("c_l+N_tan_phi", "lb/ft", 14, 0, shear),
            ("W_sin_alpha", "lb/ft", 12, 0, load * np.sin(s.alpha)),
        ]
        lines = [
            " ".join(f"{head:>{w}}" for head, _, w, _, _ in columns),
            " ".join(f"{unit:>{w}}" for _, unit, w, _, _ in columns),
            *(" ".join(f"{v[i]:>{w}.{d}f}" for _, _, w, d, v in columns) for i in range(s.n)),
            " ".join(["sum", *(" " * w for _, _, w, _, _ in columns[1:-2])])
            + f" {self.resisting:>14.0f} {self.driving:>12.0f}",
            f"F = {self.resisting:.0f} / {self.driving:.0f} = {self.fs:.4f}",
        ]
        return "\n".join(lines)


def ordinary_method(slices: Slices, form: Form = "fellenius") -> OrdinaryResult:
    """Factor of safety of one slip circle by the ordinary method of slices."""
    if form not in FORMS:
        raise ValueError(f"form must be one of {', '.join(FORMS)}, got {form!r}")

    load = slices.weight + slices.surcharge  # Q acts on the same vertical line as W
    cos_a, sin_a = np.cos(slices.alpha), np.sin(slices.alpha)
    u = slices.pore_pressure
    normal = load * cos_a - u * slices.base_length if form == "fellenius" else (load - u * slices.width) * cos_a

    resisting = float(np.sum(slices.cohesion * slices.base_length + normal * slices.tan_phi))
    driving = float(np.sum(load * sin_a))

    warnings = []
    negative = np.flatnonzero(normal < 0)
    if negative.size:
        which = ", ".join(str(i + 1) for i in negative)
        warnings.append(
            f"negative effective normal force N' on slice(s) {which}: pore pressure exceeds the normal stress "
            "there; the result is unreliable (try form='effective_weight')"
        )
    if driving > 1e-9 * float(np.sum(load)):  # anything smaller is round-off on a balanced mass
        fs = resisting / driving
    else:
        fs = float("inf")
        warnings.append("no driving moment: the weight does not turn the mass about the centre, so F is infinite")

    return OrdinaryResult(
        fs=fs,
        slices=slices,
        form=form,
        normal=normal,
        resisting=resisting,
        driving=driving,
        warnings=tuple(warnings),
    )
