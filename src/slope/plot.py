"""Figures (step 13).

For now one figure: the cross-section with its layers, water line, loads and
model base, and a slip circle cut into slices. It is the check for
checkpoint 2, that slices sit correctly over the layers. Step 13 adds the
FS contour map and the convergence plot, and settles the report style.
"""

from __future__ import annotations

import numpy as np

from .geometry import SlopeModel
from .slices import Slices

LAYER_COLORS = ["#eee6d8", "#d9cdb8", "#c6b89c", "#e4dccd", "#b9a98a"]
LINE = "#191919"
ACCENT = "#257de0"
WATER = "#3a8fd6"


def plot_cross_section(model: SlopeModel, slices: Slices | None = None, ax=None, title: str | None = None):
    """Draw the slope, and the slices if given, on a matplotlib Axes (a new figure if ax is None).

    Returns the Axes. Units are those of the model, ft.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4.5))

    x = np.unique(np.concatenate([model.breakpoints(), np.linspace(model.x_min, model.x_max, 200)]))
    ground = model.ground_elevation(x)
    height = ground.max() - ground.min()
    floor = model.base if model.base is not None else ground.min() - 0.3 * max(height, 1.0)

    upper = ground
    colors: dict[str, str] = {}  # one colour and one legend entry per soil, even if it fills two layers
    for i, layer in enumerate(model.layers):
        lower = np.maximum(layer.bottom_elevation(x), floor)
        name = layer.soil.name
        label = None if name in colors else name
        color = colors.setdefault(name, LAYER_COLORS[len(colors) % len(LAYER_COLORS)])
        ax.fill_between(x, lower, upper, color=color, lw=0, label=label)
        if i < len(model.layers) - 1:
            ax.plot(x, lower, color="#8a7a5f", lw=0.7)
        upper = lower
    ax.plot(x, ground, color=LINE, lw=1.5)
    if model.base is not None:
        ax.plot([model.x_min, model.x_max], [floor, floor], color=LINE, lw=1.0)
        ax.text(model.x_max, floor, " base", va="center", fontsize=8, color="#666666")

    if model.water.line is not None:
        ax.plot(
            x,
            np.interp(x, model.water.line[:, 0], model.water.line[:, 1]),
            color=WATER,
            lw=1.2,
            ls="--",
            label="Piezometric line",
        )
    for load in model.loads:
        xs = np.linspace(load.x_start, load.x_end, 6)
        top = model.ground_elevation(xs) + 0.08 * max(height, 1.0)
        for xi, ti in zip(xs, top, strict=True):
            ax.annotate(
                "",
                (xi, model.ground_elevation(xi)),
                (xi, ti),
                arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8),
            )
        ax.plot(xs, top, color="#666666", lw=0.8)

    if slices is not None:
        c = slices.circle
        edges = np.r_[slices.x_left, slices.x_right[-1]]
        xa = np.linspace(edges[0], edges[-1], 300)
        ax.fill_between(xa, c.base_elevation(xa), model.ground_elevation(xa), color="#d4e5fa", alpha=0.6, lw=0)
        for xe in edges:
            ax.plot([xe, xe], [c.base_elevation(xe), model.ground_elevation(xe)], color=ACCENT, lw=0.6)
        ax.plot(xa, c.base_elevation(xa), color=ACCENT, lw=1.6, label=f"Slip circle, {slices.n} slices")
        ax.plot([c.xc], [c.yc], "o", color=ACCENT, ms=3)
        for xe in (edges[0], edges[-1]):
            ax.plot([c.xc, xe], [c.yc, c.base_elevation(xe)], color=ACCENT, lw=0.5, alpha=0.5)

    ax.set_aspect("equal")
    ax.set_xlabel("x (ft)")
    ax.set_ylabel("Elevation (ft)")
    if title:
        ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="best", frameon=False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    return ax
