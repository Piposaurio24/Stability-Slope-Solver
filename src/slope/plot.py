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
MUTED = "#666666"
GRID = "#e7e7e7"
ACCENT = "#257de0"
WATER = "#3a8fd6"
# One colour per method, the same in every figure (the first three slots of a palette checked for colour blindness).
METHOD_COLORS = {"ordinary": "#257de0", "bishop": "#f47230", "spencer": "#00b894"}
METHOD_NAMES = {"ordinary": "Ordinary", "bishop": "Bishop", "spencer": "Spencer"}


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


def _plain_axes(ax) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=LINE, labelsize=8)
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def plot_convergence(
    n: np.ndarray,
    fs: dict[str, np.ndarray],
    published: dict[str, float] | None = None,
    default_n: int | None = 30,
    ax=None,
    title: str | None = None,
):
    """F against the number of slices, one line per method (step 12).

    n: slices used; fs: method -> F at each n (as slope.benchmarks.convergence
    gives them). published: method -> the published F, drawn as a dotted line;
    a single value for every method is drawn once, in gray. Returns the Axes.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(6, 3.6))
    published = published or {}
    shared = len(set(published.values())) == 1 and len(published) > 1
    for method, values in fs.items():
        color = METHOD_COLORS.get(method, LINE)
        ax.plot(n, values, color=color, lw=2, marker="o", ms=3.5, label=METHOD_NAMES.get(method, method))
        if method in published and not shared:
            ax.axhline(published[method], color=color, lw=1.2, ls=":")
    if shared:
        value = next(iter(published.values()))
        ax.axhline(value, color=MUTED, lw=1.2, ls=":", label=f"Published, {value:.2f}")
    elif published:  # a legend entry for the dotted lines, drawn in each method's colour
        ax.plot([], [], color=MUTED, lw=1.2, ls=":", label="Published, per method")
    if default_n is not None:
        ax.axvline(default_n, color=MUTED, lw=0.8, ls="--")
        ax.annotate(
            f"default, {default_n} slices",
            (default_n, 1),
            xycoords=("data", "axes fraction"),
            xytext=(-3, -2),
            textcoords="offset points",
            ha="right",
            va="top",
            fontsize=7.5,
            color=MUTED,
        )
    values = np.concatenate([np.ravel(v) for v in fs.values()] + [list(published.values())])
    lo, hi = float(values.min()), float(values.max())
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.5 * (hi - lo))  # room above the lines for the legend
    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 50, 100, 200])
    ax.set_xticklabels(["5", "10", "20", "50", "100", "200"])
    ax.set_xlabel("Number of slices", fontsize=9, color=LINE)
    ax.set_ylabel("Factor of safety", fontsize=9, color=LINE)
    if title:
        ax.set_title(title, fontsize=10, color=LINE, loc="left")
    _plain_axes(ax)
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    return ax


def save_figure(fig, stem) -> list:
    """Save a figure as stem.png (200 dpi) and stem.svg; returns the two paths."""
    from pathlib import Path

    stem = Path(stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    paths = [stem.with_suffix(".png"), stem.with_suffix(".svg")]
    fig.savefig(paths[0], dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(paths[1], bbox_inches="tight", facecolor="white", metadata={"Date": None})
    return paths
