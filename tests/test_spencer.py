"""Step 9: Spencer's method."""

from pathlib import Path

import numpy as np
import pytest
import yaml
from test_bishop import benchmark_slices

from slope import Circle, bishop_simplified, load_model, model_from_dict, slice_circle
from slope.methods import SpencerError, force_fs, moment_fs, spencer

ROOT = Path(__file__).resolve().parent.parent
FK77 = ROOT / "validation" / "cases" / "fredlund_krahn_1977.yaml"
FK77_CIRCLE = Circle(120, 90, 80)
BENCHMARKS = dict(benchmark_slices())


def fk77(**changes):
    data = yaml.safe_load(FK77.read_text())
    data.update(changes)
    return model_from_dict(data)


# --- against the benchmark -----------------------------------------------------------


def test_fredlund_krahn_dry():
    assert spencer(BENCHMARKS["fk77_dry"]).fs == pytest.approx(2.073, rel=0.005)  # FK77; Slide 2.075


def test_fredlund_krahn_ru():
    assert spencer(BENCHMARKS["fk77_ru"]).fs == pytest.approx(1.761, rel=0.005)  # FK77; Slide 1.760


def test_acads_slide_circles():
    """Slide's Spencer values (0.986, 1.375) are for its own Spencer critical circles, close to these Bishop ones."""
    assert spencer(BENCHMARKS["acads_1a"]).fs == pytest.approx(0.986, rel=0.01)
    assert spencer(BENCHMARKS["acads_1c"]).fs == pytest.approx(1.375, rel=0.01)


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_close_to_bishop(name):
    """About 2% on circles, as a rule of thumb: ACADS 1(c) is 2.2% apart, as it is in Slide (1.405 and 1.375)."""
    s = BENCHMARKS[name]
    assert spencer(s).fs == pytest.approx(bishop_simplified(s).fs, rel=0.03)


# --- the two equilibrium equations ----------------------------------------------------


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_moment_equation_at_theta_zero_is_bishop(name):
    s = BENCHMARKS[name]
    assert moment_fs(s, 0.0) == pytest.approx(bishop_simplified(s, tolerance=1e-12).fs, rel=1e-9)


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_force_equation_at_theta_zero_is_janbu_uncorrected(name):
    """F0 = sum{[c' b + (W - u b) tan(phi')] / (cos(alpha) m_alpha)} / sum W tan(alpha), iterated independently."""
    s = BENCHMARKS[name]
    load = s.weight + s.surcharge
    numerator = s.cohesion * s.width + (load - s.pore_pressure * s.width) * s.tan_phi
    f = 1.0
    for _ in range(500):
        m_alpha = np.cos(s.alpha) + np.sin(s.alpha) * s.tan_phi / f
        f = np.sum(numerator / (np.cos(s.alpha) * m_alpha)) / np.sum(load * np.tan(s.alpha))
    assert force_fs(s, 0.0) == pytest.approx(f, rel=1e-9)


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_answer_satisfies_both_equations(name):
    s = BENCHMARKS[name]
    r = spencer(s)
    assert force_fs(s, r.theta, r.fs) == pytest.approx(r.fs, rel=1e-8)
    assert moment_fs(s, r.theta, r.fs) == pytest.approx(r.fs, rel=1e-8)
    scale = np.sum(np.abs(r.interslice))
    assert abs(np.sum(r.interslice)) < 1e-8 * scale
    assert abs(np.sum(r.interslice * np.cos(s.alpha - r.theta))) < 1e-8 * scale


def test_force_and_moment_curves_cross_once():
    """F_m changes little with theta, F_f a lot: the classic Spencer plot."""
    s = BENCHMARKS["fk77_dry"]
    thetas = np.radians([0, 10, 20, 30])
    f_m = np.array([moment_fs(s, t) for t in thetas])
    f_f = np.array([force_fs(s, t) for t in thetas])
    assert np.ptp(f_m) < 0.02 * f_m[0] < np.ptp(f_f)
    assert np.count_nonzero(np.diff(np.sign(f_f - f_m))) == 1


def test_phi_zero_gives_bishop_at_any_theta():
    """With phi = 0 the moment equation does not depend on theta, so Spencer's F is Bishop's."""
    s = slice_circle(fk77(soils={"Clay": {"unit_weight": 120, "cohesion": 600, "friction_angle": 0}}), FK77_CIRCLE)
    r = spencer(s)
    assert r.fs == pytest.approx(bishop_simplified(s).fs, rel=1e-9)
    assert moment_fs(s, np.radians(20)) == pytest.approx(r.fs, rel=1e-9)


# --- each slice in equilibrium --------------------------------------------------------


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_each_slice_is_in_force_equilibrium(name):
    """N n - S t + Q e - W y = 0 on every slice, with N = N' + u l and S = (c' l + N' tan(phi')) / F."""
    s = BENCHMARKS[name]
    r = spencer(s)
    d, a, th = s.direction, s.alpha, r.theta
    total_normal = r.normal + s.pore_pressure * s.base_length
    shear = (s.cohesion * s.base_length + r.normal * s.tan_phi) / r.fs
    fx = total_normal * d * np.sin(a) - shear * d * np.cos(a) + r.interslice * d * np.cos(th)
    fy = total_normal * np.cos(a) + shear * np.sin(a) - r.interslice * np.sin(th) - (s.weight + s.surcharge)
    scale = np.max(s.weight)
    assert np.abs(fx).max() < 1e-9 * scale and np.abs(fy).max() < 1e-9 * scale


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_interslice_forces_add_up(name):
    s = BENCHMARKS[name]
    r = spencer(s)
    assert r.force[0] == 0 and r.force[-1] == 0
    # on slice i the force from its left edge pushes it along the sliding direction when d = +1
    assert s.direction * (r.force[:-1] - r.force[1:]) == pytest.approx(r.interslice, abs=1e-6 * np.abs(r.force).max())


@pytest.mark.parametrize("name", list(BENCHMARKS))
def test_line_of_thrust_balances_each_slice(name):
    """The two interslice forces on a slice have no moment about the middle of its base."""
    s = BENCHMARKS[name]
    r = spencer(s)
    g = s.direction * r.force
    ex, ey = s.direction * np.cos(r.theta), -np.sin(r.theta)
    x = s.edges
    for i in range(1, s.n - 1):
        if not (np.isfinite(r.thrust[i]) and np.isfinite(r.thrust[i + 1])):
            continue
        xm, ym = s.x[i], s.y_base[i]
        left = g[i] * ((x[i] - xm) * ey - (r.thrust[i] - ym) * ex)
        right = g[i + 1] * ((x[i + 1] - xm) * ey - (r.thrust[i + 1] - ym) * ex)
        assert left == pytest.approx(right, abs=1e-6 * np.abs(g).max())


def test_line_of_thrust_near_a_third_of_the_height():
    """In the middle of a mass in compression, the thrust sits near the lower third of each edge."""
    r = spencer(BENCHMARKS["acads_1a"])
    middle = r.thrust_ratio[5:-5]
    assert np.all((middle > 0.2) & (middle < 0.45))
    assert r.warnings == ()


# --- symmetry, warnings and errors ----------------------------------------------------


def test_mirrored_slope_gives_the_same_answer():
    data = yaml.safe_load(FK77.read_text())
    mirrored = {**data, "surface": [[180 - x, y] for x, y in reversed(data["surface"])]}
    r = spencer(BENCHMARKS["fk77_dry"])
    m = spencer(slice_circle(model_from_dict(mirrored), Circle(60, 90, 80)))
    assert m.fs == pytest.approx(r.fs, rel=1e-9)
    assert m.theta == pytest.approx(r.theta, rel=1e-8)
    assert m.force == pytest.approx(r.force[::-1], abs=1e-6 * np.abs(r.force).max())


def test_tension_near_the_crest_is_flagged():
    """The cohesive homogeneous slope pulls apart near the crest on this circle."""
    r = spencer(BENCHMARKS["homogeneous"])
    assert any(w.startswith("tension between slices") for w in r.warnings)
    assert r.force.min() < 0


def test_symmetric_mass_has_no_answer():
    m = model_from_dict(
        {
            "surface": [[-20, 0], [20, 0]],
            "soils": {"s": {"unit_weight": 100, "cohesion": 100, "friction_angle": 30}},
            "layers": [{"soil": "s"}],
        }
    )
    with pytest.raises(SpencerError, match="no driving moment"):
        spencer(slice_circle(m, Circle(0, 5, 10)))


def test_no_crossing_short_of_the_singular_angle():
    """A shallow sliver (F about 7.35) where F_f and F_m only meet next to |alpha - theta| = 90 degrees.

    Found by the step 10 tests: brentq used to stop there with scipy's own error.
    """
    s = slice_circle(
        load_model(ROOT / "validation" / "cases" / "acads_1a.yaml"),
        Circle(152.85169803594422, 201.32018577191627, 88.52516949729228),
    )
    with pytest.raises(SpencerError, match="no interslice angle"):
        spencer(s)


def test_table_lists_every_slice():
    r = spencer(slice_circle(load_model(FK77), FK77_CIRCLE, 5))
    lines = r.table().splitlines()
    assert len(lines) == 2 + 5 + 2
    assert lines[-1] == f"F = {r.fs:.4f}, theta = {r.theta_degrees:.2f} deg"
