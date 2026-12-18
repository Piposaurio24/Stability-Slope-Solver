"""Figures (step 13), in one style.

- plot_cross_section: the slope with its layers, water line, loads and model
  base, and a slip circle cut into slices.
- plot_fs_contours: the lowest factor of safety at each trial centre of a
  search, as a contour map above the slope, with the critical circle.
- plot_convergence: F against the number of slices (step 12).
- save_figure: PNG (200 dpi) and SVG.

The style: white ground, ink text, muted axes and a light grid; lengths in ft
and stresses in psf, the units the solver works in (an SI file is converted
on load). Soils are warm neutrals, the slip surface and the sliding mass
blue, water a dashed lighter blue. Each method has one colour, the same in
every figure. The F map uses a single hue, darkest where F is lowest.
"""

from __future__ import annotations

import numpy as np

from .geometry import SlopeModel
from .slices import Slices
from .soils import Soil

LAYER_COLORS = ["#eee6d8", "#d9cdb8", "#c6b89c", "#e4dccd", "#b9a98a"]
LINE = "#191919"
MUTED = "#666666"
GRID = "#e7e7e7"
ACCENT = "#257de0"
MASS = "#d4e5fa"
WATER = "#3a8fd6"
# One colour per method, the same in every figure (the first three slots of a palette checked for colour blindness).
METHOD_COLORS = {"ordinary": "#257de0", "bishop": "#f47230", "spencer": "#00b894"}
METHOD_NAMES = {"ordinary": "Ordinary", "bishop": "Bishop", "spencer": "Spencer"}
# The F map: one hue from the slip-surface blue, dark (critical) to light (safe).
FS_RAMP = ["#0d3a6e", "#1a5fb0", "#257de0", "#6aa6ea", "#a9cbf3", "#e3eefb"]

LABEL_SIZE = 9
TICK_SIZE = 8
SMALL_SIZE = 7.5
TITLE_SIZE = 10


def soil_label(soil: Soil) -> str:
    """'Clay: γ 120 pcf, c′ 600 psf, φ′ 20°', in the solver's US units."""
    return f"{soil.name}: γ {soil.unit_weight:.0f} pcf, c′ {soil.cohesion:.0f} psf, φ′ {soil.friction_angle:g}°"


def plot_cross_section(
    model: SlopeModel,
    slices: Slices | None = None,
    ax=None,
    title: str | None = None,
    circle_label: str | None = None,
    note: str | None = None,
    legend: str = "right",
):
    """Draw the slope, and the slices if given, on a matplotlib Axes (a new figure if ax is None).

    circle_label: the slip circle's legend entry (default: 'Slip circle, n
    slices'). note: a line of text in the top left corner, such as the factor
    of safety. legend: 'right' (outside the plot), 'below' or 'inside'.
    Returns the Axes. Lengths in ft.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4.5))

    x = np.unique(np.concatenate([model.breakpoints(), np.linspace(model.x_min, model.x_max, 200)]))
    ground = model.ground_elevation(x)
    height = ground.max() - ground.min()
    floor = model.base
    if floor is None:  # no base: draw the ground some way below the toe, and below the slip circle
        floor = ground.min() - 0.3 * max(height, 1.0)
        if slices is not None:
            floor = min(floor, float(slices.y_base.min()) - 0.15 * max(height, 1.0))

    upper = ground
    colors: dict[str, str] = {}  # one colour and one legend entry per soil, even if it fills two layers
    for i, layer in enumerate(model.layers):
        lower = np.maximum(layer.bottom_elevation(x), floor)
        name = layer.soil.name
        label = None if name in colors else soil_label(layer.soil)
        color = colors.setdefault(name, LAYER_COLORS[len(colors) % len(LAYER_COLORS)])
        ax.fill_between(x, lower, upper, color=color, lw=0, label=label)
        if i < len(model.layers) - 1:
            ax.plot(x, lower, color="#8a7a5f", lw=0.7)
        upper = lower
    ax.plot(x, ground, color=LINE, lw=1.5)
    if model.base is not None:
        ax.plot([model.x_min, model.x_max], [floor, floor], color=LINE, lw=1.0, ls=(0, (6, 2)), label="Model base")

    if model.water.line is not None:
        ax.plot(
            x,
            np.interp(x, model.water.line[:, 0], model.water.line[:, 1]),
            color=WATER,
            lw=1.4,
            ls="--",
            label="Piezometric line",
        )
    elif model.water.ru:
        ax.plot([], [], " ", label=f"Pore pressure rᵤ = {model.water.ru:g}")
    for k, load in enumerate(model.loads):
        xs = np.linspace(load.x_start, load.x_end, 6)
        top = model.ground_elevation(xs) + 0.08 * max(height, 1.0)
        for xi, ti in zip(xs, top, strict=True):
            ax.annotate(
                "",
                (xi, model.ground_elevation(xi)),
                (xi, ti),
                arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.8),
            )
        ax.plot(xs, top, color=MUTED, lw=0.8, label=f"Surcharge {load.q:.0f} psf" if k == 0 else None)

    if slices is not None:
        c = slices.circle
        edges = slices.edges
        xa = np.linspace(edges[0], edges[-1], 300)
        ax.fill_between(xa, c.base_elevation(xa), model.ground_elevation(xa), color=MASS, alpha=0.75, lw=0)
        for xe in edges[1:-1]:
            ax.plot([xe, xe], [c.base_elevation(xe), model.ground_elevation(xe)], color=ACCENT, lw=0.5)
        ax.plot(xa, c.base_elevation(xa), color=ACCENT, lw=1.8, label=circle_label or f"Slip circle, {slices.n} slices")
        ax.plot([c.xc], [c.yc], "o", color=ACCENT, ms=3.5)
        for xe in (edges[0], edges[-1]):
            ax.plot([c.xc, xe], [c.yc, c.base_elevation(xe)], color=ACCENT, lw=0.6, alpha=0.5)

    ax.set_aspect("equal")
    ax.set_xlabel("x (ft)", fontsize=LABEL_SIZE, color=LINE)
    ax.set_ylabel("Elevation (ft)", fontsize=LABEL_SIZE, color=LINE)
    if title:
        ax.set_title(title, fontsize=TITLE_SIZE, color=LINE, loc="left")
    if note:
        ax.text(0.01, 0.98, note, transform=ax.transAxes, va="top", fontsize=LABEL_SIZE, color=LINE, weight="bold")
    _plain_axes(ax, grid=False)
    _legend(ax, legend)
    return ax


def plot_fs_contours(model: SlopeModel, search, ax=None, title: str | None = None, span: float = 0.5):
    """The lowest F at each trial centre of a search, contoured above the slope.

    search: a SearchResult (slope.search.critical_circle). Its grid_fs holds
    the lowest F over the radii at each centre, by its grid_method. Contours
    run from the lowest F to (1 + span) times it; centres with no admissible
    circle are left blank, and those above the top level take its lightest
    shade. The critical circle and its centre are drawn on
    top. If the lowest value lay on the edge of the grid, the minimum could
    lie outside it: the map shows where. Returns the Axes.
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))

    s = model.surface
    x = np.linspace(model.x_min, model.x_max, 300)
    ground = model.ground_elevation(x)
    low = min(ground.min(), search.circle.yc - search.circle.radius) - 0.05 * np.ptp(s[:, 1])
    ax.fill_between(x, low, ground, color=LAYER_COLORS[0], lw=0)
    ax.plot(x, ground, color=LINE, lw=1.4)

    fs = np.ma.masked_invalid(search.grid_fs)
    f_min = float(fs.min())
    levels = np.linspace(f_min, f_min * (1 + span), 11)
    cmap = LinearSegmentedColormap.from_list("fs", FS_RAMP).with_extremes(over=FS_RAMP[-1])
    filled = ax.contourf(search.grid_x, search.grid_y, fs, levels=levels, cmap=cmap, extend="max")
    ax.contour(search.grid_x, search.grid_y, fs, levels=levels, colors="white", linewidths=0.4)
    gx, gy = np.meshgrid(search.grid_x, search.grid_y)
    ax.plot(gx.ravel(), gy.ravel(), ".", color=LINE, ms=1.2, alpha=0.35)

    c = search.circle
    xa = np.linspace(search.slices.x_left[0], search.slices.x_right[-1], 300)
    ax.fill_between(xa, c.base_elevation(xa), model.ground_elevation(xa), color=MASS, alpha=0.9, lw=0)
    ax.plot(xa, c.base_elevation(xa), color=LINE, lw=1.6)
    for xe in (xa[0], xa[-1]):
        ax.plot([c.xc, xe], [c.yc, c.base_elevation(xe)], color=LINE, lw=0.7, alpha=0.6)
    ax.plot([c.xc], [c.yc], "o", color=LINE, mec="white", mew=1.2, ms=7)
    ax.annotate(
        f"Critical centre\n{METHOD_NAMES.get(search.method, search.method)} F = {search.fs:.3f}",
        (c.xc, c.yc),
        xytext=(10, 8),
        textcoords="offset points",
        fontsize=SMALL_SIZE + 0.5,
        color=LINE,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85),
    )

    bar = ax.figure.colorbar(filled, ax=ax, shrink=0.8, pad=0.02, format="%.2f", ticks=levels[::2])
    bar.set_label(
        f"Lowest F at each centre ({METHOD_NAMES.get(search.grid_method, search.grid_method)})",
        fontsize=LABEL_SIZE,
        color=LINE,
    )
    bar.ax.tick_params(labelsize=TICK_SIZE, colors=MUTED, labelcolor=LINE)
    bar.outline.set_visible(False)

    ax.set_xlim(min(search.grid_x[0], xa[0]) - 5, max(search.grid_x[-1], xa[-1]) + 5)
    ax.set_ylim(low, search.grid_y[-1] + 0.03 * np.ptp(search.grid_y))
    ax.set_aspect("equal")
    ax.set_xlabel("x (ft)", fontsize=LABEL_SIZE, color=LINE)
    ax.set_ylabel("Elevation (ft)", fontsize=LABEL_SIZE, color=LINE)
    if title:
        ax.set_title(title, fontsize=TITLE_SIZE, color=LINE, loc="left")
    _plain_axes(ax, grid=False)
    return ax


def _legend(ax, where: str) -> None:
    if where == "right":
        ax.legend(fontsize=SMALL_SIZE + 0.5, frameon=False, loc="upper left", bbox_to_anchor=(1.01, 1.0))
    elif where == "below":
        ax.legend(fontsize=SMALL_SIZE + 0.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    else:
        ax.legend(fontsize=SMALL_SIZE + 0.5, frameon=False, loc="best")


def _plain_axes(ax, grid: bool = True) -> None:
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=LINE, labelsize=TICK_SIZE)
    if grid:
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
            fontsize=SMALL_SIZE,
            color=MUTED,
        )
    values = np.concatenate([np.ravel(v) for v in fs.values()] + [list(published.values())])
    lo, hi = float(values.min()), float(values.max())
    ax.set_ylim(lo - 0.08 * (hi - lo), hi + 0.5 * (hi - lo))  # room above the lines for the legend
    ax.set_xscale("log")
    ax.set_xticks([5, 10, 20, 50, 100, 200])
    ax.set_xticklabels(["5", "10", "20", "50", "100", "200"])
    ax.set_xlabel("Number of slices", fontsize=LABEL_SIZE, color=LINE)
    ax.set_ylabel("Factor of safety", fontsize=LABEL_SIZE, color=LINE)
    if title:
        ax.set_title(title, fontsize=TITLE_SIZE, color=LINE, loc="left")
    _plain_axes(ax)
    ax.legend(fontsize=SMALL_SIZE + 0.5, frameon=False, loc="upper right")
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
