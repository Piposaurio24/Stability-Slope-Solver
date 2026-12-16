"""Soil properties: unit weight and drained Mohr-Coulomb strength."""

from __future__ import annotations

import math
from typing import Annotated

from pydantic import BaseModel, ConfigDict, Field, model_validator

# A finite number. Strict, so that "300" or true in the input file is an
# error rather than being quietly read as 300.0 or 1.0.
Number = Annotated[float, Field(strict=True, allow_inf_nan=False)]


class Soil(BaseModel):
    """One soil: unit weight and effective-stress strength (c', phi')."""

    model_config = ConfigDict(extra="forbid", frozen=True)

    name: str = ""
    unit_weight: Annotated[Number, Field(gt=0, description="gamma, pcf")]
    cohesion: Annotated[Number, Field(ge=0, description="c', psf")]
    friction_angle: Annotated[Number, Field(ge=0, lt=90, description="phi', degrees")]

    @model_validator(mode="after")
    def _has_strength(self) -> Soil:
        if self.cohesion == 0 and self.friction_angle == 0:
            raise ValueError("cohesion and friction_angle are both zero (no strength)")
        return self

    @property
    def tan_phi(self) -> float:
        return math.tan(math.radians(self.friction_angle))
