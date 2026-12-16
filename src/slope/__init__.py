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
    plot       Figures (step 13)
"""

from .geometry import Layer, SlopeModel
from .inputs import ModelError, load_model, model_from_dict
from .loads import Surcharge
from .slices import Circle, SliceError, Slices, slice_circle
from .soils import Soil
from .water import Water

__all__ = [
    "Circle",
    "Layer",
    "ModelError",
    "SliceError",
    "Slices",
    "SlopeModel",
    "Soil",
    "Surcharge",
    "Water",
    "load_model",
    "model_from_dict",
    "slice_circle",
]
__version__ = "0.1.0"
