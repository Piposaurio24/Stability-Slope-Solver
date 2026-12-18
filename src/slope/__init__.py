"""slope: 2D limit-equilibrium slope stability analysis.

US customary units throughout: feet (ft), pounds per cubic foot (pcf) for
unit weight, pounds per square foot (psf) for cohesion and pressure, degrees
for friction angle.

Modules:
    soils      Soil properties (step 4)
    geometry   Ground surface, layers, soil at a point; pore pressure,
               vertical stress and surcharge at a point (steps 4-5)
    water      Pore-water condition: dry, piezometric line or ru (step 5)
    loads      Surface surcharges (step 5)
    inputs     Input file schema, checks and loader (step 4)
    slices     Slip circle, cut into slices (step 6)
    methods/   Ordinary method, Bishop simplified, Spencer (steps 7-9)
    search     Critical slip surface search (step 11)
    benchmarks Run the benchmark cases against published values (step 12)
    plot       Figures (step 13)
    cli        The command line, slope run (step 14)
"""

from .geometry import Layer, SlopeModel
from .inputs import ModelError, load_model, model_from_dict
from .loads import Surcharge
from .methods import (
    BishopResult,
    OrdinaryResult,
    SpencerError,
    SpencerResult,
    bishop_simplified,
    ordinary_method,
    spencer,
)
from .search import Grid, Limits, SearchError, SearchResult, critical_circle, default_grid
from .slices import Circle, SliceError, Slices, slice_circle
from .soils import Soil
from .water import Water

__all__ = [
    "BishopResult",
    "Circle",
    "Grid",
    "Layer",
    "Limits",
    "ModelError",
    "OrdinaryResult",
    "SearchError",
    "SearchResult",
    "SliceError",
    "Slices",
    "SlopeModel",
    "Soil",
    "SpencerError",
    "SpencerResult",
    "Surcharge",
    "Water",
    "bishop_simplified",
    "critical_circle",
    "default_grid",
    "load_model",
    "model_from_dict",
    "ordinary_method",
    "slice_circle",
    "spencer",
]
__version__ = "0.1.0"
