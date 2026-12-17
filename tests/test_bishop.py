"""Step 8: Bishop's simplified method."""

from math import isnan
from pathlib import Path

import numpy as np
import pytest
import yaml

from slope import Circle, Soil, bishop_simplified, load_model, model_from_dict, ordinary_method, slice_circle
from slope.inputs import FT_PER_M
from slope.slices import Slices

ROOT = Path(__file__).resolve().parent.parent
FK77 = ROOT / "validation" / "cases" / "fredlund_krahn_1977.yaml"
FK77_CIRCLE = Circle(120, 90, 80)
HOMOGENEOUS = ROOT / "examples" / "homogeneous_dry.yaml"


def fk77(**changes):
    data = yaml.safe_load(FK77.read_text())
    data.update(changes)
    return model_from_dict(data)


def fk77_soil(**props):
    return fk77(soils={"Clay": {"unit_weight": 120, "cohesion": 600, "friction_angle": 20, **props}})


def made_up_slices(alpha_deg, weight, pore_force=None, cohesion=0, friction_angle=30):
    """Slices 1 ft wide with chosen base angles, to reach cases a real slope rarely gives."""
    n = len(alpha_deg)
    soil = Soil(name="s", unit_weight=100, cohesion=cohesion, friction_angle=friction_angle)
    return Slices(
        circle=Circle(0, 10, 10),
        direction=1,
        x_left=np.arange(n, dtype=float),
        x_right=np.arange(n, dtype=float) + 1,
        y_top=np.zeros(n),
        y_base=np.zeros(n),
        alpha=np.radians(alpha_deg),
        weight=np.asarray(weight, dtype=float),
        surcharge=np.zeros(n),
        pore_pressure=np.zeros(n) if pore_force is None else np.asarray(pore_force, dtype=float),
        soils=(soil,) * n,
    )


def right_hand_side(s, f):
    load = s.weight + s.surcharge
    m_alpha = np.cos(s.alpha) + np.sin(s.alpha) * s.tan_phi / f
    numerator = s.cohesion * s.width + (load - s.pore_pressure * s.width) * s.tan_phi
    return np.sum(numerator / m_alpha) / np.sum(load * np.sin(s.alpha))


# --- against the benchmark -----------------------------------------------------------


def test_fredlund_krahn_dry():
    r = bishop_simplified(slice_circle(load_model(FK77), FK77_CIRCLE))
    assert r.fs == pytest.approx(2.080, rel=0.005)  # FK77; Slide 2.079
    assert r.converged and r.iterations <= 10
    assert r.warnings == ()


def test_fredlund_krahn_ru():
    r = bishop_simplified(slice_circle(fk77(water={"ru": 0.25}), FK77_CIRCLE))
    assert r.fs == pytest.approx(1.766, rel=0.005)  # FK77; Slide 1.763
    assert r.converged and r.warnings == ()


# --- the iteration --------------------------------------------------------------------


def test_answer_satisfies_its_own_equation():
    s = slice_circle(fk77(water={"ru": 0.25}), FK77_CIRCLE)
    r = bishop_simplified(s, tolerance=1e-10)
    assert right_hand_side(s, r.fs) == pytest.approx(r.fs, abs=1e-9)


def test_starts_from_the_ordinary_method():
    s = slice_circle(load_model(FK77), FK77_CIRCLE)
    assert bishop_simplified(s).start == ordinary_method(s).fs


@pytest.mark.parametrize("start", [0.5, 1.0, 5.0])
def test_answer_does_not_depend_on_the_start(start):
    s = slice_circle(load_model(FK77), FK77_CIRCLE)
    f = bishop_simplified(s, tolerance=1e-9).fs
    assert bishop_simplified(s, tolerance=1e-9, start=start).fs == pytest.approx(f, abs=1e-8)


def test_stops_at_max_iterations():
    s = slice_circle(load_model(FK77), FK77_CIRCLE)
    r = bishop_simplified(s, max_iterations=1)
    assert not r.converged and r.iterations == 1
    assert len(r.warnings) == 1 and "did not converge in 1 iterations" in r.warnings[0]


@pytest.mark.parametrize(
    "kwargs, message",
    [
        ({"tolerance": 0}, "tolerance must be positive"),
        ({"max_iterations": 0}, "max_iterations must be at least 1"),
        ({"start": -1.0}, "start must be a positive number"),
    ],
)
def test_bad_arguments(kwargs, message):
    with pytest.raises(ValueError, match=message):
        bishop_simplified(slice_circle(load_model(FK77), FK77_CIRCLE), **kwargs)


# --- against theory -------------------------------------------------------------------


def test_phi_zero_equals_the_ordinary_method():
    """With phi = 0, m_alpha = cos(alpha) and c b / cos(alpha) = c l: the two methods are the same equation."""
    s = slice_circle(fk77_soil(friction_angle=0), FK77_CIRCLE)
    r = bishop_simplified(s)
    assert r.fs == pytest.approx(ordinary_method(s).fs, rel=1e-12)
    assert r.iterations == 1


def test_phi_zero_is_linear_in_cohesion():
    f1 = bishop_simplified(slice_circle(fk77_soil(friction_angle=0, cohesion=500), FK77_CIRCLE)).fs
    f2 = bishop_simplified(slice_circle(fk77_soil(friction_angle=0, cohesion=1000), FK77_CIRCLE)).fs
    assert f2 == pytest.approx(2 * f1, rel=1e-12)


def benchmark_slices():
    yield "fk77_dry", slice_circle(load_model(FK77), FK77_CIRCLE)
    yield "fk77_ru", slice_circle(fk77(water={"ru": 0.25}), FK77_CIRCLE)
    yield "homogeneous", slice_circle(load_model(HOMOGENEOUS), Circle(24, 48, np.hypot(4, 48)))
    benchmarks = yaml.safe_load((ROOT / "validation" / "benchmarks.yaml").read_text())
    for case in benchmarks["cases"]:
        circle = case.get("other_software", {}).get("slide", {}).get("critical_circle_bishop")
        if circle:
            model = load_model(ROOT / "validation" / case["model"])
            yield case["id"], slice_circle(model, Circle(*(FT_PER_M * circle[k] for k in ("xc", "yc", "radius"))))


@pytest.mark.parametrize("name, s", list(benchmark_slices()))
def test_bishop_is_not_below_the_ordinary_method(name, s):
    assert bishop_simplified(s).fs >= ordinary_method(s).fs


def test_acads_slide_circles():
    """On Slide's critical circles, Bishop gives Slide's Bishop F (0.987 and 1.405)."""
    for case, expected in (("acads_1a", 0.987), ("acads_1c", 1.405)):
        s = dict(benchmark_slices())[case]
        assert bishop_simplified(s).fs == pytest.approx(expected, rel=0.01), case


def test_cohesionless_slope_is_infinite_slope_value_with_a_planar_base():
    beta = np.arctan(0.5)
    m = model_from_dict(
        {
            "surface": [[0, 0], [2000, 1000]],
            "soils": {"sand": {"unit_weight": 110, "cohesion": 0, "friction_angle": 35}},
            "layers": [{"soil": "sand"}],
        }
    )
    radius = 1e5
    nx, ny = -np.sin(beta), np.cos(beta)
    px, py = 1000 - nx, 500 - ny
    r = bishop_simplified(slice_circle(m, Circle(px + radius * nx, py + radius * ny, radius)))
    assert r.fs == pytest.approx(np.tan(np.radians(35)) / np.tan(beta), rel=1e-3)


def test_mirrored_slope_gives_the_same_factor_of_safety():
    data = yaml.safe_load(FK77.read_text())
    mirrored = {**data, "surface": [[180 - x, y] for x, y in reversed(data["surface"])]}
    f = bishop_simplified(slice_circle(load_model(FK77), FK77_CIRCLE), tolerance=1e-10).fs
    g = bishop_simplified(slice_circle(model_from_dict(mirrored), Circle(60, 90, 80)), tolerance=1e-10).fs
    assert g == pytest.approx(f, rel=1e-9)


def test_each_slice_is_in_vertical_equilibrium():
    """N cos(alpha) + S sin(alpha) = W + Q, with N = N' + u l and S = (c' l + N' tan(phi')) / F."""
    s = slice_circle(fk77(water={"ru": 0.25}, loads=[{"surcharge": 500, "x": [20, 60]}]), FK77_CIRCLE)
    r = bishop_simplified(s)
    total_normal = r.normal + s.pore_pressure * s.base_length
    shear = (s.cohesion * s.base_length + r.normal * s.tan_phi) / r.fs
    vertical = total_normal * np.cos(s.alpha) + shear * np.sin(s.alpha)
    assert vertical == pytest.approx(s.weight + s.surcharge, rel=1e-9)


def test_converges_with_more_slices():
    m = load_model(FK77)
    fs = [bishop_simplified(slice_circle(m, FK77_CIRCLE, n), tolerance=1e-9).fs for n in (30, 1000)]
    assert fs[0] == pytest.approx(fs[1], abs=1e-3)


# --- warnings -------------------------------------------------------------------------


def test_small_m_alpha_is_reported():
    """A steep toe slice carried almost entirely by pore pressure: F converges, but m_alpha is 0.17 there."""
    r = bishop_simplified(made_up_slices([40, -60], [1000, 300], pore_force=[0, 297]))
    assert r.converged
    assert 0 < r.m_alpha[1] < 0.2 < r.m_alpha[0]
    assert len(r.warnings) == 1 and "m_alpha below 0.2 on slice(s) 2 (0.17)" in r.warnings[0]


def test_negative_m_alpha_is_reported():
    """The iteration can settle on an F at which m_alpha is negative; that F has no physical meaning."""
    r = bishop_simplified(made_up_slices([60, -70], [1000, 100], friction_angle=40))
    assert r.m_alpha[1] < 0
    assert any("at or below zero on slice(s) 2" in w for w in r.warnings)


def test_iteration_that_breaks_down():
    """Started where m_alpha is just below zero, the next F is negative: no answer, said so."""
    t = np.tan(np.radians(40))
    start = np.sin(np.radians(70)) * t / (np.cos(np.radians(70)) + 0.01)
    r = bishop_simplified(made_up_slices([60, -70], [1000, 100], friction_angle=40), start=start)
    assert isnan(r.fs) and not r.converged
    assert "broke down at iteration 1" in r.warnings[0]


def test_symmetric_mass_has_no_driving_moment():
    m = model_from_dict(
        {
            "surface": [[-20, 0], [20, 0]],
            "soils": {"s": {"unit_weight": 100, "cohesion": 100, "friction_angle": 30}},
            "layers": [{"soil": "s"}],
        }
    )
    r = bishop_simplified(slice_circle(m, Circle(0, 5, 10)))
    assert r.fs == float("inf")
    assert any("no driving moment" in w for w in r.warnings)


def test_table_lists_every_slice():
    r = bishop_simplified(slice_circle(load_model(FK77), FK77_CIRCLE, 5))
    lines = r.table().splitlines()
    assert len(lines) == 2 + 5 + 2
    assert f"({r.iterations} iterations from F = {r.start:.4f})" in lines[-1]
