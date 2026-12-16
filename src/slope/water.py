"""Pore-water conditions: dry, a piezometric line, or a pore pressure ratio (step 5).

The pressure itself is computed by SlopeModel.pore_pressure, because the ru
option needs the soil above the point. Equations in docs/theory.md.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GAMMA_W_PCF = 62.4  # unit weight of water, pcf (US default)
GAMMA_W_KN_M3 = 9.81  # unit weight of water, kN/m3 (SI default)


@dataclass(frozen=True, eq=False)
class Water:
    """Where the pore pressure comes from. With neither a line nor ru, the slope is dry.

    line: piezometric line, (n, 2) polyline in ft. u = gamma_w * (height of the
        line above the point), and zero above the line (suction is ignored).
    ru: pore pressure ratio. u = ru * (vertical stress from the soil above).
    unit_weight: gamma_w in pcf, used with a line.
    """

    line: np.ndarray | None = None
    ru: float | None = None
    unit_weight: float = GAMMA_W_PCF

    def __post_init__(self) -> None:
        if self.line is not None and self.ru is not None:
            raise ValueError("give a piezometric line or ru, not both")

    @property
    def kind(self) -> str:
        if self.line is not None:
            return "piezometric_line"
        if self.ru is not None:
            return "ru"
        return "dry"
