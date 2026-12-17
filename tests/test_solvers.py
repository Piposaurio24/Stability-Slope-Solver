"""Step 10: tests that pin down the three methods together.

Elsewhere already: Spencer at theta = 0 against Bishop and Janbu (test_spencer.py),
phi = 0 against the exact circle answer (test_ordinary.py), the benchmark
circles (test_ordinary.py, test_bishop.py, test_spencer.py) and the hand
calculation from step 7 (test_ordinary.py, waiting for its value).
"""

from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import minimize

from slope import (
    Circle,
    SliceError,
    SpencerError,
    bishop_simplified,
    load_model,
    model_from_dict,
    ordinary_method,
    slice_circle,
    spencer,
)

ROOT = Path(__file__).resolve().parent.parent
MODELS = [
    "validation/cases/fredlund_krahn_1977.yaml",
    "validation/cases/acads_1a.yaml",
    "validation/cases/acads_1c.yaml",
    "examples/homogeneous_dry.yaml",
    "examples/water_and_surcharge.yaml",
    "examples/two_layer.json",
]
METHODS = {
    "ordinary": lambda s: ordinary_method(s).fs,
    "bishop": lambda s: bishop_simplified(s, tolerance=1e-10).fs,
    "spencer": lambda s: spencer(s).fs,
}


# --- Taylor's chart (phi = 0) ---------------------------------------------------------

H, GAMMA, C = 20.0, 120.0, 600.0  # ft, pcf, psf

# Taylor (1937): stability number m = c / (F gamma H) of the critical toe circle, phi = 0.
# These are the values of his table; an independent calculation with exact circular arcs
# (not this solver) gives 0.1906, 0.1704, 0.1556 and 0.1445, the same to rounding.
TAYLOR_TOE_CIRCLES = {60: 0.191, 45: 0.170, 30: 0.156, 15: 0.145}


def taylor_slope(beta_deg, base=None):
    run = H / np.tan(np.radians(beta_deg))
    data = {
        "surface": [[-100, 0], [0, 0], [run, H], [run + 200, H]],
        "soils": {"clay": {"unit_weight": GAMMA, "cohesion": C, "friction_angle": 0}},
        "layers": [{"soil": "clay"}],
    }
    if base is not None:
        data["base"] = base
    return model_from_dict(data)


def lowest_fs(model, circle_from, starts, n_slices=40):
    """The lowest ordinary-method F over circles (for phi = 0 every method gives the same F)."""

    def fs(p):
        try:
            return ordinary_method(slice_circle(model, circle_from(p), n_slices)).fs
        except SliceError:
            return 1e3

    runs = [minimize(fs, s, method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-8}) for s in starts]
    return min(r.fun for r in runs)


@pytest.mark.parametrize("beta", list(TAYLOR_TOE_CIRCLES))
def test_taylor_chart_toe_circles(beta):
    """The critical circle through the toe of a phi = 0 slope matches Taylor's chart within 2%."""
    model = taylor_slope(beta)
    starts = [(x, y) for x in (0.0, H / np.tan(np.radians(beta))) for y in (1.5 * H, 2.5 * H)]
    f = lowest_fs(model, lambda p: Circle(p[0], p[1], np.hypot(p[0], p[1])), starts)
    assert C / (f * GAMMA * H) == pytest.approx(TAYLOR_TOE_CIRCLES[beta], rel=0.02)


def test_taylor_chart_steep_slope_free_search():
    """Above 53 degrees the critical circle is a toe circle: a free search on (xc, yc, R) finds Taylor's 0.191."""
    model = taylor_slope(60, base=-0.001)  # firm base at toe level (depth factor 1)
    starts = [(x, y, np.hypot(x, y)) for x in (0.0, 8.0) for y in (25.0, 35.0)]
    f = lowest_fs(model, lambda p: Circle(*p), starts)
    assert C / (f * GAMMA * H) == pytest.approx(0.191, rel=0.02)


# --- the methods compared on many circles ---------------------------------------------


def typical_circles(per_model=20, seed=7):
    """Random circles on every example slope where no method warns: the 'typical cases' of the plan."""
    rng = np.random.default_rng(seed)
    for path in MODELS:
        model = load_model(ROOT / path)
        x0, x1 = model.x_min, model.x_max
        top = model.surface[:, 1].max()
        found = 0
        while found < per_model:
            circle = Circle(
                rng.uniform(x0, x1), rng.uniform(model.surface[:, 1].min(), top + x1 - x0), rng.uniform(1, x1 - x0)
            )
            try:
                s = slice_circle(model, circle)
            except SliceError:
                continue
            o, b = ordinary_method(s), bishop_simplified(s)
            if o.warnings or b.warnings or not b.converged or b.fs > 10:
                continue
            found += 1
            yield pytest.param(s, id=f"{Path(path).stem}-{found}")


@pytest.mark.parametrize("s", list(typical_circles()))
def test_bishop_is_not_below_the_ordinary_method(s):
    assert bishop_simplified(s).fs >= ordinary_method(s).fs


@pytest.mark.parametrize("s", list(typical_circles()))
def test_spencer_close_to_bishop(s):
    """Within 3%: the plan's 'about 2%' is a rule of thumb (ACADS 1(c) is 2.2% apart, in Slide too)."""
    try:
        f = spencer(s).fs
    except SpencerError:
        pytest.skip("no Spencer solution on this circle")
    assert f == pytest.approx(bishop_simplified(s).fs, rel=0.03)


# --- properties every method must have -------------------------------------------------


def scaled_fk77(length=1.0, gamma=120.0, cohesion=600.0, friction_angle=20.0):
    points = [[0, 60], [60, 60], [140, 20], [180, 20]]
    return model_from_dict(
        {
            "surface": [[x * length, y * length] for x, y in points],
            "soils": {"clay": {"unit_weight": gamma, "cohesion": cohesion, "friction_angle": friction_angle}},
            "layers": [{"soil": "clay"}],
        }
    )


@pytest.mark.parametrize("method", list(METHODS))
def test_phi_zero_is_linear_in_cohesion(method):
    f = METHODS[method]
    f1 = f(slice_circle(scaled_fk77(cohesion=500, friction_angle=0), Circle(120, 90, 80)))
    f2 = f(slice_circle(scaled_fk77(cohesion=1000, friction_angle=0), Circle(120, 90, 80)))
    assert f2 == pytest.approx(2 * f1, rel=1e-9)


@pytest.mark.parametrize("method", list(METHODS))
def test_phi_zero_methods_agree(method):
    """With phi = 0 there is no friction for the interslice forces to change: all three give the same F."""
    s = slice_circle(scaled_fk77(friction_angle=0), Circle(120, 90, 80))
    assert METHODS[method](s) == pytest.approx(ordinary_method(s).fs, rel=1e-9)


@pytest.mark.parametrize("method", list(METHODS))
def test_only_dimensionless_groups_matter(method):
    """F depends only on c / (gamma H), phi and shape: doubling all lengths and c, or gamma and c, changes nothing."""
    f = METHODS[method]
    base = f(slice_circle(scaled_fk77(), Circle(120, 90, 80)))
    bigger = f(slice_circle(scaled_fk77(length=2, cohesion=1200), Circle(240, 180, 160)))
    heavier = f(slice_circle(scaled_fk77(gamma=240, cohesion=1200), Circle(120, 90, 80)))
    assert bigger == pytest.approx(base, rel=1e-8)
    assert heavier == pytest.approx(base, rel=1e-8)


@pytest.mark.parametrize("method", list(METHODS))
def test_stronger_soil_is_safer(method):
    f = METHODS[method]
    weak = f(slice_circle(scaled_fk77(friction_angle=15), Circle(120, 90, 80)))
    strong = f(slice_circle(scaled_fk77(friction_angle=25), Circle(120, 90, 80)))
    assert strong > weak
