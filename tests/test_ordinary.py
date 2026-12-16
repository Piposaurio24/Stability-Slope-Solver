"""Step 7: the ordinary method of slices."""

from pathlib import Path

import numpy as np
import pytest
import yaml

from slope import Circle, load_model, model_from_dict, ordinary_method, slice_circle

ROOT = Path(__file__).resolve().parent.parent
FK77 = ROOT / "validation" / "cases" / "fredlund_krahn_1977.yaml"
FK77_CIRCLE = Circle(120, 90, 80)
HOMOGENEOUS = ROOT / "examples" / "homogeneous_dry.yaml"
HAND_CIRCLE = Circle(24, 48, np.hypot(4, 48))

# Your hand calculation (step 7): examples/homogeneous_dry.yaml on the circle
# through the toe with centre (24, 48) ft, R = sqrt(4^2 + 48^2) = 48.17 ft, in
# the 5 slices slice_circle(..., 5) gives: edges at x = 20, 30, 40, 50, 60 and
# 63.19 ft. Put your F here and the test below runs. To compare slice by slice:
# print(ordinary_method(slice_circle(model, HAND_CIRCLE, 5)).table())
HAND_CALCULATION_FS = None


def fk77(**changes):
    data = yaml.safe_load(FK77.read_text())
    data.update(changes)
    return model_from_dict(data)


def fk77_soil(**props):
    soil = {"unit_weight": 120, "cohesion": 600, "friction_angle": 20, **props}
    return fk77(soils={"Clay": soil})


# --- against the benchmark -----------------------------------------------------------


def test_fredlund_krahn_dry():
    r = ordinary_method(slice_circle(load_model(FK77), FK77_CIRCLE))
    assert r.fs == pytest.approx(1.928, rel=0.005)  # FK77; Slide 1.931
    assert r.warnings == ()


def test_fredlund_krahn_ru_both_forms():
    """The benchmark's open item: FK77 and Slide differ by 5% because they compute N' differently."""
    s = slice_circle(fk77(water={"ru": 0.25}), FK77_CIRCLE)
    assert ordinary_method(s).fs == pytest.approx(1.607, rel=0.005)  # FK77
    assert ordinary_method(s, form="effective_weight").fs == pytest.approx(1.687, rel=0.005)  # Slide


@pytest.mark.skipif(HAND_CALCULATION_FS is None, reason="waiting for your hand calculation (step 7)")
def test_matches_your_hand_calculation():
    s = slice_circle(load_model(HOMOGENEOUS), HAND_CIRCLE, 5)
    assert np.r_[s.x_left, s.x_right[-1]] == pytest.approx([20, 30, 40, 50, 60, 63.192], abs=1e-3)
    assert ordinary_method(s).fs == pytest.approx(HAND_CALCULATION_FS, rel=0.02)


# --- against theory -------------------------------------------------------------------


def test_phi_zero_matches_the_exact_circle_answer():
    """With phi = 0 the method is exact for a circle: F = c R (arc length) / (moment of the weight about the centre)."""
    gamma, c = 120.0, 600.0
    m = fk77_soil(friction_angle=0)
    r = ordinary_method(slice_circle(m, FK77_CIRCLE, 2000))

    s = r.slices
    xa, xb = s.x_left[0], s.x_right[-1]
    xc, radius = FK77_CIRCLE.xc, FK77_CIRCLE.radius
    arc = radius * (np.arcsin((xb - xc) / radius) - np.arcsin((xa - xc) / radius))
    x = np.linspace(xa, xb, 400_001)
    height = m.ground_elevation(x) - FK77_CIRCLE.base_elevation(x)
    moment = gamma * np.trapezoid(height * (xc - x), x) * s.direction
    assert r.fs == pytest.approx(c * radius * arc / moment, rel=1e-5)


def test_phi_zero_is_linear_in_cohesion():
    f1 = ordinary_method(slice_circle(fk77_soil(friction_angle=0, cohesion=500), FK77_CIRCLE)).fs
    f2 = ordinary_method(slice_circle(fk77_soil(friction_angle=0, cohesion=1000), FK77_CIRCLE)).fs
    assert f2 == pytest.approx(2 * f1, rel=1e-12)


def test_cohesionless_slope_is_infinite_slope_value_with_a_planar_base():
    """c = 0, dry, on a very large circle just under a uniform slope: F tends to tan(phi) / tan(beta)."""
    beta = np.arctan(0.5)  # 2H:1V
    m = model_from_dict(
        {
            "surface": [[0, 0], [2000, 1000]],
            "soils": {"sand": {"unit_weight": 110, "cohesion": 0, "friction_angle": 35}},
            "layers": [{"soil": "sand"}],
        }
    )
    radius = 1e5  # centre far up the normal to the slope, through a point 1 ft below its middle
    nx, ny = -np.sin(beta), np.cos(beta)
    px, py = 1000 - nx, 500 - ny
    r = ordinary_method(slice_circle(m, Circle(px + radius * nx, py + radius * ny, radius)))
    assert r.fs == pytest.approx(np.tan(np.radians(35)) / np.tan(beta), rel=1e-3)


def test_mirrored_slope_gives_the_same_factor_of_safety():
    data = yaml.safe_load(FK77.read_text())
    mirrored = {**data, "surface": [[180 - x, y] for x, y in reversed(data["surface"])]}
    f = ordinary_method(slice_circle(load_model(FK77), FK77_CIRCLE)).fs
    g = ordinary_method(slice_circle(model_from_dict(mirrored), Circle(60, 90, 80))).fs
    assert g == pytest.approx(f, rel=1e-9)


def test_forms_agree_when_dry():
    s = slice_circle(load_model(FK77), FK77_CIRCLE)
    assert ordinary_method(s).fs == pytest.approx(ordinary_method(s, form="effective_weight").fs, rel=1e-12)


def test_pore_pressure_lowers_the_factor_of_safety():
    dry = ordinary_method(slice_circle(load_model(FK77), FK77_CIRCLE)).fs
    wet = ordinary_method(slice_circle(fk77(water={"piezometric_line": [[0, 50], [140, 20], [180, 20]]}), FK77_CIRCLE))
    assert wet.fs < dry


def test_sums_and_normal_forces():
    s = slice_circle(fk77(water={"ru": 0.25}), FK77_CIRCLE)
    r = ordinary_method(s)
    load = s.weight + s.surcharge
    normal = load * np.cos(s.alpha) - s.pore_pressure * s.base_length
    assert r.normal == pytest.approx(normal)
    assert r.driving == pytest.approx(np.sum(load * np.sin(s.alpha)))
    assert r.resisting == pytest.approx(np.sum(s.cohesion * s.base_length + normal * s.tan_phi))
    assert r.fs == r.resisting / r.driving


def test_surcharge_adds_to_the_weight():
    base = slice_circle(load_model(FK77), FK77_CIRCLE)
    loaded = slice_circle(fk77(loads=[{"surcharge": 500, "x": [20, 60]}]), FK77_CIRCLE)
    assert loaded.surcharge.sum() == pytest.approx(500 * (60 - 45.838015), rel=1e-6)
    r = ordinary_method(loaded)
    assert r.driving > ordinary_method(base).driving
    load = loaded.weight + loaded.surcharge
    assert r.driving == pytest.approx(np.sum(load * np.sin(loaded.alpha)))


def test_converges_with_more_slices():
    m = load_model(FK77)
    fs = [ordinary_method(slice_circle(m, FK77_CIRCLE, n)).fs for n in (30, 100, 1000)]
    assert abs(fs[1] - fs[2]) < abs(fs[0] - fs[2]) < 2e-3


# --- warnings and errors --------------------------------------------------------------


def test_negative_normal_force_is_kept_and_reported():
    """Where cos^2(alpha) < ru the textbook form gives N' < 0 (N' = W (cos a - ru / cos a))."""
    s = slice_circle(fk77(water={"ru": 0.5}), FK77_CIRCLE)
    r = ordinary_method(s)
    assert (r.normal < 0).any()
    assert np.all((r.normal < 0) == (np.cos(s.alpha) ** 2 < 0.5))
    assert len(r.warnings) == 1 and "negative effective normal force" in r.warnings[0]
    assert ordinary_method(s, form="effective_weight").warnings == ()


def test_symmetric_mass_has_no_driving_moment():
    m = model_from_dict(
        {
            "surface": [[-20, 0], [20, 0]],
            "soils": {"s": {"unit_weight": 100, "cohesion": 100, "friction_angle": 30}},
            "layers": [{"soil": "s"}],
        }
    )
    r = ordinary_method(slice_circle(m, Circle(0, 5, 10)))
    assert r.fs == float("inf")
    assert any("no driving moment" in w for w in r.warnings)


def test_unknown_form():
    with pytest.raises(ValueError, match="form must be one of"):
        ordinary_method(slice_circle(load_model(FK77), FK77_CIRCLE), form="bishop")


def test_table_lists_every_slice():
    r = ordinary_method(slice_circle(load_model(HOMOGENEOUS), HAND_CIRCLE, 5))
    lines = r.table().splitlines()
    assert len(lines) == 2 + 5 + 2
    assert lines[-1] == f"F = {r.resisting:.0f} / {r.driving:.0f} = {r.fs:.4f}"
