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
    base: -20                    # optional: no slip surface may go below this elevation, ft
    water:                       # optional; leave out for a dry slope
      piezometric_line: [[0, 8], [40, 12], [100, 20]]   # ft
      # unit_weight: 62.4        # gamma_w, pcf; default 62.4 (SI: 9.81 kN/m3)
      # or, instead of the line:  ru: 0.25
    loads:                       # optional surface surcharges
      - surcharge: 500           # uniform vertical pressure, psf
        x: [70, 90]              # where it acts, ft

Units: US is ft, pcf (gamma), psf (c', surcharge) and degrees. SI is m,
kN/m3, kPa and degrees. An SI file is converted to US units when it is loaded,
so everything downstream works in US units; the factor of safety does not
depend on units.

Water: a piezometric line gives u = gamma_w x (height of the line above the
point), zero above it; ru gives u = ru x (vertical stress from the soil
above). The line must span the surface and may not rise above the ground:
ponded water, which would also load the slope face, is not modelled.

Each bottom must span the full width of the surface and may touch, but not
cross, the boundary above it (a layer may pinch out to zero thickness). The
same soil may be used by more than one layer.

Base: the elevation of the bottom of the model, such as rock. It must be
below the whole ground surface, and no layer bottom may go below it. Without
it, slip circles may go as deep as they like.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Annotated, Any, Literal

import numpy as np
from pydantic import BaseModel, ConfigDict, Field, ValidationError, model_validator

from .geometry import Layer, SlopeModel
from .loads import Surcharge
from .soils import Number, Soil
from .water import GAMMA_W_KN_M3, GAMMA_W_PCF, Water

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


class WaterInput(BaseModel):
    model_config = ConfigDict(extra="forbid")

    piezometric_line: Polyline | None = None
    ru: Annotated[Number, Field(ge=0, lt=1)] | None = None
    unit_weight: Annotated[Number, Field(gt=0)] | None = None

    @model_validator(mode="after")
    def _one_source(self) -> WaterInput:
        if (self.piezometric_line is None) == (self.ru is None):
            raise ValueError("give either 'piezometric_line' or 'ru' (leave out 'water' for a dry slope)")
        if self.unit_weight is not None and self.piezometric_line is None:
            raise ValueError("'unit_weight' (of water) is used only with 'piezometric_line'")
        return self


class LoadInput(BaseModel):
    model_config = ConfigDict(extra="forbid")

    surcharge: Annotated[Number, Field(gt=0)]
    x: Point


class CaseInput(BaseModel):
    """The input file as written, checked."""

    model_config = ConfigDict(extra="forbid")

    name: str | None = None
    units: Literal["US", "SI"] = "US"
    surface: Polyline
    soils: Annotated[dict[str, Soil], Field(min_length=1)]
    layers: Annotated[list[LayerInput], Field(min_length=1)]
    water: WaterInput | None = None
    loads: list[LoadInput] = []
    base: Number | None = None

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
        if self.base is not None:
            _check_base(self.base, self.surface, self.layers, unit)

        if self.water is not None and self.water.piezometric_line is not None:
            line = self.water.piezometric_line
            where = "water.piezometric_line"
            _check_increasing(line, where)
            if line[0][0] > x0 or line[-1][0] < x1:
                raise ValueError(f"{where} must span the whole surface, x = {x0:g} to {x1:g} {unit}")
            x_bad = _first_rise_above(line, self.surface)
            if x_bad is not None:
                raise ValueError(
                    f"{where} rises above the ground surface at x = {x_bad:g} {unit}; "
                    "ponded water is not modelled, so keep the line at or below the ground"
                )

        for i, load in enumerate(self.loads):
            a, b = load.x
            if not b > a:
                raise ValueError(f"loads.{i}.x: give [start, end] with end > start, got [{a:g}, {b:g}]")
            if a < x0 or b > x1:
                raise ValueError(f"loads.{i}.x: [{a:g}, {b:g}] is outside the surface, x = {x0:g} to {x1:g} {unit}")
        return self


def _check_increasing(points: list[Point], what: str) -> None:
    xs = [p[0] for p in points]
    if any(b <= a for a, b in zip(xs, xs[1:], strict=False)):
        raise ValueError(f"{what}: x values must be strictly increasing, left to right")


def _first_rise_above(line: list[Point], upper: list[Point]) -> float | None:
    """The first x (at a vertex of either line) where `line` is above `upper`, or None."""
    a, u = np.array(line, dtype=float), np.array(upper, dtype=float)
    xs = np.unique(np.concatenate([a[:, 0], u[:, 0]]))
    xs = xs[(xs >= u[0, 0]) & (xs <= u[-1, 0])]
    bad = np.interp(xs, a[:, 0], a[:, 1]) > np.interp(xs, u[:, 0], u[:, 1]) + 1e-9
    return float(xs[np.argmax(bad)]) if np.any(bad) else None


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


def _check_base(base: float, surface: list[Point], layers: list[LayerInput], unit: str) -> None:
    """The base must be below the ground everywhere, and no layer bottom may go below it."""
    lowest = min(y for _, y in surface)
    if not base < lowest:
        raise ValueError(
            f"base: y = {base:g} {unit} must be below the lowest point of the surface, y = {lowest:g} {unit}"
        )
    x0, x1 = surface[0][0], surface[-1][0]
    for i, lyr in enumerate(layers):
        if lyr.bottom is None:
            continue
        b = np.array(lyr.bottom, dtype=float)
        xs = np.unique(np.concatenate([[x0, x1], b[:, 0]]))
        xs = xs[(xs >= x0) & (xs <= x1)]
        below = np.interp(xs, b[:, 0], b[:, 1]) < base - 1e-9
        if np.any(below):
            raise ValueError(
                f"layers.{i} ({lyr.soil}): bottom goes below the base (y = {base:g} {unit}) "
                f"at x = {xs[np.argmax(below)]:g} {unit}"
            )


# --------------------------------------------------------------------------
# Loading
# --------------------------------------------------------------------------


def load_model(path: str | Path) -> SlopeModel:
    """Read a slope model from a .yaml, .yml or .json file."""
    path = Path(path)
    return model_from_dict(read_input(path), default_name=path.stem)


def read_input(path: str | Path) -> Any:
    """The parsed contents of a .yaml, .yml or .json input file, not yet checked."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".json":
        try:
            return json.loads(text)
        except json.JSONDecodeError as e:
            raise ModelError(f"not valid JSON: {e}") from None
    if suffix in (".yaml", ".yml"):
        import yaml

        try:
            return yaml.safe_load(text)
        except yaml.YAMLError as e:
            raise ModelError(f"not valid YAML: {e}") from None
    raise ModelError(f"unsupported file type {suffix!r}: use .yaml, .yml or .json")


def model_from_dict(data: Any, default_name: str = "slope") -> SlopeModel:
    """Check parsed YAML/JSON data and build a SlopeModel from it."""
    if not isinstance(data, dict):
        raise ModelError("the input must be a mapping with 'surface', 'soils' and 'layers'")
    try:
        case = CaseInput.model_validate(data)
    except ValidationError as e:
        raise ModelError(_readable(e)) from None

    if case.units == "SI":
        length, stress, unit_weight = FT_PER_M, PSF_PER_KPA, PCF_PER_KN_M3
        gamma_w_default = GAMMA_W_KN_M3
    else:
        length = stress = unit_weight = 1.0
        gamma_w_default = GAMMA_W_PCF

    soils = {
        name: soil.model_copy(
            update={
                "name": name,
                "unit_weight": soil.unit_weight * unit_weight,
                "cohesion": soil.cohesion * stress,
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
    water = Water()
    if case.water is not None:
        w = case.water
        water = Water(
            line=None if w.piezometric_line is None else np.array(w.piezometric_line, dtype=float) * length,
            ru=w.ru,
            unit_weight=(w.unit_weight or gamma_w_default) * unit_weight,
        )
    loads = tuple(
        Surcharge(q=ld.surcharge * stress, x_start=ld.x[0] * length, x_end=ld.x[1] * length) for ld in case.loads
    )

    return SlopeModel(
        name=case.name or default_name,
        surface=np.array(case.surface, dtype=float) * length,
        layers=layers,
        water=water,
        loads=loads,
        base=None if case.base is None else case.base * length,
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
