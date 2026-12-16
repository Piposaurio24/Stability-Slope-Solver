"""Loads on the ground surface (step 5).

A surcharge is a uniform vertical pressure q (psf) on the ground between two
x values. A slice under it carries q times the part of its width that is
loaded, acting on the same vertical line as the slice weight.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Surcharge:
    """Uniform vertical pressure q (psf) on the ground from x_start to x_end (ft)."""

    q: float
    x_start: float
    x_end: float

    def __post_init__(self) -> None:
        if not self.x_end > self.x_start:
            raise ValueError(f"surcharge must have x_end > x_start, got {self.x_start:g} to {self.x_end:g}")
        if self.q <= 0:
            raise ValueError(f"surcharge q must be positive, got {self.q:g}")

    def force_on(self, a: float, b: float) -> float:
        """Vertical force (lb/ft) this load puts on the strip of ground from x = a to x = b."""
        return self.q * max(0.0, min(b, self.x_end) - max(a, self.x_start))
