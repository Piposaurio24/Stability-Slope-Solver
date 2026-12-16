"""The input file: its schema (pydantic), checks and loader.

Input file format (YAML or JSON)::

    name: Two-layer slope
    units: US                    # optional: US (the default) or SI
    surface:                     # ground surface, left to right, [x, y] in ft
      - [0, 10]
      - [20, 10]
      - [60, 30]
      - [100, 30]
    soils:                       # each soil once, by name
      Soft clay:
        unit_weight: 115         # gamma, pcf
        cohesion: 250            # c', psf
        friction_angle: 12       # phi', degrees
      Dense sand:
        unit_weight: 125
        cohesion: 0
        friction_angle: 34
    layers:                      # top to bottom
      - soil: Soft clay
        bottom: [[0, 5], [100, 5]]   # this layer's lower boundary, ft
      - soil: Dense sand         # the last layer has no bottom

Units: US is ft, pcf (gamma), psf (c') and degrees. SI is m, kN/m3, kPa and
degrees. An SI file is converted to US units when it is loaded, so everything
downstream works in US units; the factor of safety does not depend on units.

Each bottom must span the full width of the surface and may touch, but not
cross, the boundary above it (a layer may pinch out to zero thickness). The
same soil may be used by more than one layer.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Annotated, Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator

from .geometry import Layer, SlopeModel
from .soils import Number, Soil

Point = tuple[Number, Number]
Polyline = Annotated[list[Point], Field(min_length=2)]


# Exact conversions from the definitions 1 ft = 0.3048 m and 1 lbf = 4.4482216152605 N.
FT_PER_M = 1 / 0.3048
_N_PER_LBF = 4.4482216152605
PSF_PER_KPA = 1000 * 0.3048**2 / _N_PER_LBF  # 20.885 psf in 1 kPa
PCF_PER_KN_M3 = 1000 * 0.3048**3 / _N_PER_LBF  # 6.366 pcf in 1 kN/m3

LENGTH_UNIT = {"US": "ft", "SI": "m"}


class ModelError(ValueError):
    """The input does not describe a valid slope. The message lists each problem found."""


class LayerInput(BaseModel):
    model_config = ConfigDict(extra="forbid")

    soil: str
    bottom: Polyline | None = None


class CaseInput(BaseModel):
    """The input file as written, checked."""

    model_config = ConfigDict(extra="forbid")

    name: str | None = None
    units: Literal["US", "SI"] = "US"
    surface: Polyline
    soils: Annotated[dict[str, Soil], Field(min_length=1)]
    layers: Annotated[list[LayerInput], Field(min_length=1)]

    @model_validator(mode="after")
    def _check(self) -> CaseInput:
        _check_increasing(self.surface, "surface")
        x0, x1 = self.surface[0][0], self.surface[-1][0]
        unit = LENGTH_UNIT[self.units]

        for i, layer in enumerate(self.layers):
            where = f"layers.{i} ({layer.soil})"
            if layer.soil not in self.soils:
                defined = ", ".join(map(repr, self.soils))
                raise ValueError(f"{where}: soil {layer.soil!r} is not defined under 'soils' (defined: {defined})")
            is_last = i == len(self.layers) - 1
            if is_last and layer.bottom is not None:
                raise ValueError(f"{where}: the last layer must not have a 'bottom'; it extends down indefinitely")
            if not is_last:
                if layer.bottom is None:
                    raise ValueError(f"{where} needs a 'bottom' (only the last layer may omit it)")
                _check_increasing(layer.bottom, f"{where} bottom")
                if layer.bottom[0][0] > x0 or layer.bottom[-1][0] < x1:
                    raise ValueError(f"{where}: bottom must span the whole surface, x = {x0:g} to {x1:g} {unit}")

        _check_layer_order(self.surface, self.layers, unit)
        return self


def _check_increasing(points: list[Point], what: str) -> None:
    xs = [p[0] for p in points]
    if any(b <= a for a, b in zip(xs, xs[1:], strict=False)):
        raise ValueError(f"{what}: x values must be strictly increasing, left to right")


def _check_layer_order(surface: list[Point], layers: list[LayerInput], unit: str) -> None:
    """Every boundary must lie at or below the one above it, across the model."""
    s = np.array(surface, dtype=float)
    x0, x1 = s[0, 0], s[-1, 0]
    bottoms = [(i, lyr, np.array(lyr.bottom, dtype=float)) for i, lyr in enumerate(layers) if lyr.bottom]
    # Checking at every vertex is exact for piecewise-linear boundaries.
    xs = np.unique(np.concatenate([s[:, 0]] + [b[:, 0] for _, _, b in bottoms]))
    xs = xs[(xs >= x0) & (xs <= x1)]

    upper = np.interp(xs, s[:, 0], s[:, 1])
    upper_name = "the ground surface"
    for i, lyr, b in bottoms:
        lower = np.interp(xs, b[:, 0], b[:, 1])
        bad = lower > upper + 1e-9
        if np.any(bad):
            x_bad = xs[np.argmax(bad)]
            raise ValueError(f"layers.{i} ({lyr.soil}): bottom rises above {upper_name} at x = {x_bad:g} {unit}")
        upper = lower
        upper_name = f"the bottom of layers.{i} ({lyr.soil})"


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------


def load_model(path: str | Path) -> SlopeModel:
    """Read a slope model from a .yaml, .yml or .json file."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".json":
        data = json.loads(text)
    elif suffix in (".yaml", ".yml"):
        import yaml

        data = yaml.safe_load(text)
    else:
        raise ModelError(f"unsupported file type {suffix!r}: use .yaml, .yml or .json")
    return model_from_dict(data, default_name=path.stem)


def model_from_dict(data: Any, default_name: str = "slope") -> SlopeModel:
    """Check parsed YAML/JSON data and build a SlopeModel from it."""
    if not isinstance(data, dict):
        raise ModelError("the input must be a mapping with 'surface', 'soils' and 'layers'")
    try:
        case = CaseInput.model_validate(data)
    except ValidationError as e:
        raise ModelError(_readable(e)) from None

    if case.units == "SI":
        length, cohesion, unit_weight = FT_PER_M, PSF_PER_KPA, PCF_PER_KN_M3
    else:
        length = cohesion = unit_weight = 1.0

    soils = {
        name: soil.model_copy(
            update={
                "name": name,
                "unit_weight": soil.unit_weight * unit_weight,
                "cohesion": soil.cohesion * cohesion,
            }
        )
        for name, soil in case.soils.items()
    }
    layers = tuple(
        Layer(
            soil=soils[lyr.soil],
            bottom=None if lyr.bottom is None else np.array(lyr.bottom, dtype=float) * length,
        )
        for lyr in case.layers
    )
    return SlopeModel(
        name=case.name or default_name,
        surface=np.array(case.surface, dtype=float) * length,
        layers=layers,
    )


def _readable(e: ValidationError) -> str:
    """One line per problem: where it is in the file, and what is wrong."""
    lines = []
    for err in e.errors():
        where = ".".join(str(p) for p in err["loc"]) or "input"
        msg = err["msg"].removeprefix("Value error, ")
        if err["type"] == "extra_forbidden":
            msg = "unknown key (check the spelling)"
        elif err["type"] == "missing":
            msg = "missing"
        lines.append(f"{where}: {msg}")
    n = len(lines)
    head = "the input has 1 problem" if n == 1 else f"the input has {n} problems"
    return head + "\n  " + "\n  ".join(lines)
