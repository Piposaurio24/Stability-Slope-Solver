"""Step 6: a slip circle cut into slices."""

from math import acos, sqrt
from pathlib import Path

import numpy as np
import pytest
import yaml

from slope import Circle, SliceError, load_model, model_from_dict, slice_circle
from slope.inputs import FT_PER_M

ROOT = Path(__file__).resolve().parent.parent
FK77 = ROOT / "validation" / "cases" / "fredlund_krahn_1977.yaml"
FK77_CIRCLE = Circle(120, 90, 80)


def one_soil(surface, gamma=100.0, **extra):
    return model_from_dict(
        {
            "surface": surface,
            "soils": {"s": {"unit_weight": gamma, "cohesion": 100, "friction_angle": 30}},
            "layers": [{"soil": "s"}],
            **extra,
        }
    )


def polygon_area(model, circle, xa, xb, n=200_001):
    """Area of the sliding mass as a polygon: the ground from xa to xb, back along a finely drawn arc."""
    top_x = np.unique(np.r_[xa, model.surface[:, 0][(model.surface[:, 0] > xa) & (model.surface[:, 0] < xb)], xb])
    arc_x = np.linspace(xb, xa, n)
    x = np.r_[top_x, arc_x]
    y = np.r_[model.ground_elevation(top_x), circle.base_elevation(arc_x)]
    return 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def column_weight(model, circle, xa, xb, n=400_001):
    """Weight by integrating the soil column above the arc at many x (trapezoid rule), layer by layer."""
    x = np.linspace(xa, xb, n)
    return np.trapezoid(model.vertical_stress(x, circle.base_elevation(x)), x)


# --- geometry of the sliding mass --------------------------------------------------


def test_flat_ground_circular_segment():
    m = one_soil([[-20, 0], [20, 0]])
    s = slice_circle(m, Circle(0, 5, 10))
    half = sqrt(75)
    assert s.n == 30
    assert s.x_left[0] == pytest.approx(-half) and s.x_right[-1] == pytest.approx(half)
    assert s.width == pytest.approx(np.full(30, 2 * half / 30))
    segment = 100 * acos(0.5) - 5 * half  # r^2 acos(d/r) - d sqrt(r^2 - d^2)
    assert s.weight.sum() == pytest.approx(100 * segment, rel=1e-12)


def test_fredlund_krahn_entry_exit_and_edges():
    m = load_model(FK77)
    s = slice_circle(m, FK77_CIRCLE)
    assert s.x_left[0] == pytest.approx(120 - sqrt(80**2 - 30**2))  # on the crest, y = 60
    assert s.x_right[-1] == pytest.approx(120 + sqrt(80**2 - 70**2))  # beyond the toe, y = 20
    edges = np.r_[s.x_left, s.x_right[-1]]
    assert np.min(np.abs(edges - 60)) < 1e-9 and np.min(np.abs(edges - 140)) < 1e-9  # crest and toe
    assert np.all(s.width > 0)
    assert s.x_left[1:] == pytest.approx(s.x_right[:-1])


def test_weight_is_soil_area_times_gamma():
    """Checkpoint 2: the slice weights add up to the area of the sliding mass times gamma."""
    m = load_model(FK77)
    s = slice_circle(m, FK77_CIRCLE)
    area = polygon_area(m, FK77_CIRCLE, s.x_left[0], s.x_right[-1])
    assert s.weight.sum() == pytest.approx(120 * area, rel=1e-6)


def test_weight_does_not_depend_on_slice_count():
    m = load_model(FK77)
    totals = [slice_circle(m, FK77_CIRCLE, n).weight.sum() for n in (1, 5, 30, 200)]
    assert totals == pytest.approx([totals[0]] * 4, rel=1e-12)


def test_slice_count():
    m = load_model(FK77)
    assert slice_circle(m, FK77_CIRCLE, 30).n == 30
    assert slice_circle(m, FK77_CIRCLE, 50).n == 50
    # Crest and toe split the mass into three stretches, and each gets at least one slice.
    assert slice_circle(m, FK77_CIRCLE, 1).n == 3
    with pytest.raises(ValueError, match="at least 1"):
        slice_circle(m, FK77_CIRCLE, 0)


# --- base angle and direction ---------------------------------------------------------


def test_direction_and_alpha_toe_on_the_right():
    s = slice_circle(load_model(FK77), FK77_CIRCLE)
    assert s.direction == 1  # crest on the left: the mass slides toward +x
    assert np.sin(s.alpha) == pytest.approx((120 - s.x) / 80)
    assert s.alpha[0] > 0 > s.alpha[-1]  # base rises under the crest, dips beyond the toe
    assert np.sum(s.weight * np.sin(s.alpha)) > 0


def test_direction_and_alpha_toe_on_the_left():
    m = load_model(ROOT / "examples" / "homogeneous_dry.yaml")  # toe at (20, 0), crest at (60, 20)
    c = Circle(24, 48, sqrt(4**2 + 48**2))  # through the toe
    s = slice_circle(m, c)
    assert s.x_left[0] == pytest.approx(20)
    assert s.direction == -1
    assert np.sin(s.alpha) == pytest.approx((s.x - 24) / c.radius)
    assert s.alpha[-1] > 0  # under the crest
    assert np.sum(s.weight * np.sin(s.alpha)) > 0
    assert s.base_length == pytest.approx(s.width / np.cos(s.alpha))


# --- layers, water and loads ------------------------------------------------------------


def test_layered_slope_one_soil_per_base():
    m = load_model(ROOT / "validation" / "cases" / "acads_1c.yaml")
    c = Circle(34.121 * FT_PER_M, 43.254 * FT_PER_M, 18.781 * FT_PER_M)  # Slide's critical circle
    s = slice_circle(m, c)
    for xl, xr, soil in zip(s.x_left, s.x_right, s.soils, strict=True):
        for x in (xl + 1e-6, xr - 1e-6):  # just inside each side of the slice
            assert m.soil_at(x, c.base_elevation(x)) is soil
    names = {soil.name for soil in s.soils}
    assert names == {"Soil 1", "Soil 2", "Soil 3"}
    assert s.weight.sum() == pytest.approx(column_weight(m, c, s.x_left[0], s.x_right[-1]), rel=1e-7)
    # Slice edges where the circle crosses each layer boundary.
    edges = np.r_[s.x_left, s.x_right[-1]]
    for layer in m.layers[:-1]:
        for x in c.crossings(layer.bottom):
            if s.x_left[0] < x < s.x_right[-1]:
                assert np.min(np.abs(edges - x)) < 1e-9


def test_pore_pressure_at_the_base():
    m = load_model(ROOT / "examples" / "water_and_surcharge.yaml")
    c = Circle(30, 60, 55)
    s = slice_circle(m, c)
    assert s.pore_pressure == pytest.approx(m.pore_pressure(s.x, s.y_base))
    assert s.pore_pressure.max() > 0


def test_ru_pore_pressure():
    m = one_soil([[0, 0], [20, 0], [60, 20], [100, 20]], gamma=120, water={"ru": 0.25})
    s = slice_circle(m, Circle(24, 48, sqrt(4**2 + 48**2)))
    assert s.pore_pressure == pytest.approx(0.25 * 120 * (s.y_top - s.y_base))


def test_surcharge_on_slices():
    m = load_model(ROOT / "examples" / "water_and_surcharge.yaml")  # 400 psf from x = 70 to 90
    c = Circle(40, 80, 75)
    s = slice_circle(m, c)
    xa, xb = s.x_left[0], s.x_right[-1]
    assert xa < 70 < xb < 90  # the mass carries part of the load
    assert s.surcharge.sum() == pytest.approx(400 * (xb - 70))
    loaded = s.surcharge > 0
    assert s.surcharge[loaded] == pytest.approx(400 * s.width[loaded])  # each slice wholly loaded or not
    assert np.all(s.x_left[loaded] >= 70 - 1e-9)


# --- circles that cannot be sliced ------------------------------------------------------

HOMOGENEOUS = [[0, 0], [20, 0], [60, 20], [100, 20]]


@pytest.mark.parametrize(
    "surface, circle, extra, message",
    [
        (HOMOGENEOUS, Circle(500, 0, 10), {}, "outside the model"),
        (HOMOGENEOUS, Circle(50, 100, 10), {}, "does not cut into the ground"),
        (HOMOGENEOUS, Circle(10, 30, 35), {}, "leaves the model through its left edge"),
        (HOMOGENEOUS, Circle(40, 15, 20), {}, "ground on the right rises above the circle's centre"),
        ([[0, 60], [60, 60], [140, 20], [180, 20]], Circle(100, 70, 72), {"base": 0}, "below the model base"),
        (
            [[-30, 12], [10, 6], [20, 0], [30, 6], [70, 12]],
            Circle(20, 40, 39),
            {},
            "more than one sliding mass",
        ),
    ],
)
def test_circles_rejected(surface, circle, extra, message):
    with pytest.raises(SliceError, match=message):
        slice_circle(one_soil(surface, **extra), circle)


def test_circle_needs_a_positive_radius():
    with pytest.raises(ValueError, match="positive"):
        Circle(0, 0, 0)


# --- benchmarks and the figure ------------------------------------------------------------


def benchmark_circles():
    """Each case's circle: the one given, or for a search case the critical circle Slide found."""
    table = yaml.safe_load((ROOT / "validation" / "benchmarks.yaml").read_text(encoding="utf-8"))
    params = []
    for case in table["cases"]:
        if case["slip_surface"] == "search":
            circle = case["other_software"]["slide"]["critical_circle_bishop"]
        else:
            circle = case["slip_surface"]["circle"]
        params.append(pytest.param(case["model"], circle, id=case["id"]))
    return params


@pytest.mark.parametrize("model_file, circle", benchmark_circles())
def test_benchmark_circles_slice(model_file, circle):
    """Every benchmark circle (given, or the one Slide found) cuts into slices whose weight checks out."""
    path = ROOT / "validation" / model_file
    m = load_model(path)
    k = FT_PER_M if yaml.safe_load(path.read_text(encoding="utf-8")).get("units") == "SI" else 1.0
    c = Circle(circle["xc"] * k, circle["yc"] * k, circle["radius"] * k)
    s = slice_circle(m, c)
    assert s.n == 30
    assert s.weight.sum() == pytest.approx(column_weight(m, c, s.x_left[0], s.x_right[-1]), rel=1e-7)


def test_plot_cross_section():
    import matplotlib

    matplotlib.use("Agg")
    from slope.plot import plot_cross_section

    m = load_model(ROOT / "examples" / "water_and_surcharge.yaml")
    ax = plot_cross_section(m, slice_circle(m, Circle(40, 80, 75)), title="check")
    assert ax.get_title(loc="left") == "check"  # titles sit on the left (step 13)
    assert "Piezometric line" in ax.get_legend_handles_labels()[1]
