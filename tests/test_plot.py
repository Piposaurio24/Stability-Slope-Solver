"""Step 13: the figures draw what they should, in one style, and save as PNG and SVG."""

from dataclasses import replace
from pathlib import Path

import matplotlib
import numpy as np
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from slope import Circle, load_model, slice_circle
from slope.plot import (
    METHOD_COLORS,
    plot_convergence,
    plot_cross_section,
    plot_fs_contours,
    save_figure,
    soil_label,
)
from slope.search import critical_circle, default_grid

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def legend_texts(ax):
    return [t.get_text() for t in ax.get_legend().get_texts()]


def test_cross_section_with_water_loads_and_slices():
    m = load_model(ROOT / "examples" / "water_and_surcharge.yaml")
    s = slice_circle(m, Circle(35, 42, 47.6))
    ax = plot_cross_section(m, s, circle_label="Trial circle", note="F = 1.3", legend="below")
    labels = legend_texts(ax)
    assert labels == [
        "Silty clay: γ 120 pcf, c′ 200 psf, φ′ 20°",
        "Piezometric line",
        "Surcharge 400 psf",
        "Trial circle",
    ]
    assert any(t.get_text() == "F = 1.3" for t in ax.texts)
    assert ax.get_xlabel() == "x (ft)" and ax.get_ylabel() == "Elevation (ft)"
    assert ax.get_ylim()[0] < s.y_base.min()  # the soil is drawn below the slip circle


def test_cross_section_lists_each_soil_once_with_its_properties():
    m = load_model(ROOT / "validation" / "cases" / "acads_1c.yaml")
    labels = legend_texts(plot_cross_section(m))
    assert [label.split(":")[0] for label in labels] == ["Soil 1", "Soil 2", "Soil 3", "Model base"]
    assert labels[0] == "Soil 1: γ 124 pcf, c′ 0 psf, φ′ 38°"  # SI converted to US units


def test_soil_label_in_us_units():
    m = load_model(ROOT / "validation" / "cases" / "fredlund_krahn_1977.yaml")
    assert soil_label(m.layers[0].soil) == "Clay: γ 120 pcf, c′ 600 psf, φ′ 20°"


def test_fs_contours_mark_the_critical_centre():
    m = load_model(ROOT / "validation" / "cases" / "acads_1a.yaml")
    r = critical_circle(m, "bishop", grid=replace(default_grid(m), nx=6, ny=6, n_radii=6))
    ax = plot_fs_contours(m, r, title="map")
    assert any(f"F = {r.fs:.3f}" in t.get_text() for t in ax.texts)
    xs = np.concatenate([line.get_xdata() for line in ax.lines])
    assert np.any(np.isclose(xs, r.circle.xc))  # the centre is drawn
    colorbar = ax.figure.axes[-1]
    assert "Bishop" in colorbar.get_ylabel()


def test_convergence_lines_in_method_colours():
    n = np.array([10, 30, 100])
    fs = {"ordinary": np.array([1.9, 1.92, 1.93]), "bishop": np.array([2.07, 2.08, 2.08])}
    ax = plot_convergence(n, fs, {"ordinary": 1.928, "bishop": 2.080})
    by_label = {line.get_label(): line for line in ax.lines}
    assert matplotlib.colors.same_color(by_label["Ordinary"].get_color(), METHOD_COLORS["ordinary"])
    assert matplotlib.colors.same_color(by_label["Bishop"].get_color(), METHOD_COLORS["bishop"])
    assert "Published, per method" in legend_texts(ax)
    shared = plot_convergence(n, fs, {"ordinary": 1.39, "bishop": 1.39}, ax=plt.subplots()[1])
    assert "Published, 1.39" in legend_texts(shared)


def test_save_figure_writes_png_and_svg(tmp_path):
    fig, ax = plt.subplots()
    ax.plot([0, 1], [0, 1])
    paths = save_figure(fig, tmp_path / "sub" / "figure")
    assert [p.name for p in paths] == ["figure.png", "figure.svg"]
    assert paths[0].read_bytes()[:4] == b"\x89PNG"
    assert "<svg" in paths[1].read_text(encoding="utf-8")
