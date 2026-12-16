"""Step 5: pore pressure (dry, piezometric line, ru) and surface surcharges."""

import copy

import numpy as np
import pytest

from slope import ModelError, model_from_dict

# Ground: 10 ft on the left, slope from x = 20 to 60, 30 ft on the right.
# Clay (115 pcf) down to y = 5, sand (125 pcf) below.
BASE = {
    "surface": [[0, 10], [20, 10], [60, 30], [100, 30]],
    "soils": {
        "clay": {"unit_weight": 115, "cohesion": 250, "friction_angle": 12},
        "sand": {"unit_weight": 125, "cohesion": 0, "friction_angle": 34},
    },
    "layers": [
        {"soil": "clay", "bottom": [[0, 5], [100, 5]]},
        {"soil": "sand"},
    ],
}


def base(**extra):
    d = copy.deepcopy(BASE)
    d.update(extra)
    return d


# --- pore pressure -------------------------------------------------------------


def test_dry_by_default():
    m = model_from_dict(base())
    assert m.water.kind == "dry"
    assert m.pore_pressure(50, 0) == 0
    assert np.all(m.pore_pressure(np.array([10.0, 50.0]), np.array([0.0, 0.0])) == 0)


def test_piezometric_line():
    m = model_from_dict(base(water={"piezometric_line": [[0, 8], [100, 8]]}))
    assert m.water.kind == "piezometric_line"
    assert m.pore_pressure(10, 0) == pytest.approx(62.4 * 8)
    assert m.pore_pressure(10, 9) == 0  # above the line: no suction
    u = m.pore_pressure(np.array([10.0, 50.0]), np.array([3.0, -2.0]))
    assert u == pytest.approx([62.4 * 5, 62.4 * 10])


def test_piezometric_line_interpolates_and_takes_gamma_w():
    m = model_from_dict(base(water={"piezometric_line": [[0, 0], [100, 20]], "unit_weight": 62.5}))
    assert m.pore_pressure(50, 0) == pytest.approx(62.5 * 10)


def test_vertical_stress_sums_the_layers():
    m = model_from_dict(base())
    # At x = 50 the ground is at 25: 20 ft of clay above y = 5, then sand.
    assert m.vertical_stress(50, 10) == pytest.approx(115 * 15)
    assert m.vertical_stress(50, 0) == pytest.approx(115 * 20 + 125 * 5)
    assert m.vertical_stress(50, 25) == pytest.approx(0)
    assert m.vertical_stress(np.array([50.0, 10.0]), np.array([0.0, 0.0])) == pytest.approx(
        [115 * 20 + 125 * 5, 115 * 5 + 125 * 5]
    )


def test_ru():
    m = model_from_dict(base(water={"ru": 0.25}))
    assert m.water.kind == "ru"
    assert m.pore_pressure(50, 0) == pytest.approx(0.25 * (115 * 20 + 125 * 5))


def test_points_above_ground_are_rejected():
    m = model_from_dict(base(water={"ru": 0.25}))
    with pytest.raises(ValueError, match="above the ground"):
        m.pore_pressure(50, 26)
    with pytest.raises(ValueError, match="above the ground"):
        m.vertical_stress(50, 26)


# --- loads -----------------------------------------------------------------------


def test_surcharge_force():
    m = model_from_dict(base(loads=[{"surcharge": 500, "x": [70, 90]}]))
    assert m.surcharge_force(60, 80) == pytest.approx(500 * 10)
    assert m.surcharge_force(70, 90) == pytest.approx(500 * 20)
    assert m.surcharge_force(0, 70) == 0
    assert model_from_dict(base()).surcharge_force(0, 100) == 0


def test_overlapping_surcharges_add():
    m = model_from_dict(base(loads=[{"surcharge": 500, "x": [70, 90]}, {"surcharge": 200, "x": [80, 100]}]))
    assert m.surcharge_force(80, 90) == pytest.approx(700 * 10)


def test_breakpoints_include_water_and_loads():
    m = model_from_dict(
        base(water={"piezometric_line": [[0, 8], [45, 9], [100, 9]]}, loads=[{"surcharge": 500, "x": [70, 85]}])
    )
    assert list(m.breakpoints()) == [0, 20, 45, 60, 70, 85, 100]


# --- SI ------------------------------------------------------------------------------


def test_si_water_and_loads_are_converted():
    d = base(
        units="SI",
        water={"piezometric_line": [[0, 3.048], [100, 3.048]]},
        loads=[{"surcharge": 10.0, "x": [70, 90]}],  # kPa, m
    )
    m = model_from_dict(d)
    assert m.water.unit_weight == pytest.approx(62.45, abs=0.01)  # 9.81 kN/m3 in pcf
    assert m.water.line[0, 1] == pytest.approx(10.0)
    (load,) = m.loads
    assert load.q == pytest.approx(208.85, abs=0.01)
    assert load.x_start == pytest.approx(70 / 0.3048)

    d["water"]["unit_weight"] = 10.0
    assert model_from_dict(d).water.unit_weight == pytest.approx(63.66, abs=0.01)


# --- input checks ------------------------------------------------------------------


@pytest.mark.parametrize(
    "extra, message",
    [
        ({"water": {}}, r"water: give either 'piezometric_line' or 'ru'"),
        ({"water": {"ru": 0.2, "piezometric_line": [[0, 5], [100, 5]]}}, r"give either"),
        ({"water": {"ru": 0.2, "unit_weight": 62.4}}, r"used only with 'piezometric_line'"),
        ({"water": {"ru": 1.0}}, r"water\.ru: .*less than 1"),
        ({"water": {"ru": -0.1}}, r"water\.ru: .*greater than or equal to 0"),
        ({"water": {"piezometric_line": [[0, 5], [100, 5]], "unit_weight": 0}}, r"water\.unit_weight"),
        ({"water": {"phreatic": [[0, 5], [100, 5]]}}, r"water\.phreatic: unknown key"),
        ({"water": {"piezometric_line": [[10, 5], [100, 5]]}}, r"must span the whole surface"),
        ({"water": {"piezometric_line": [[0, 5], [0, 6], [100, 5]]}}, r"strictly increasing"),
        ({"water": {"piezometric_line": [[0, 12], [100, 12]]}}, r"rises above the ground surface at x = 0 ft"),
        ({"loads": [{"surcharge": 0, "x": [70, 90]}]}, r"loads\.0\.surcharge: .*greater than 0"),
        ({"loads": [{"surcharge": 500, "x": [90, 70]}]}, r"loads\.0\.x: give \[start, end\]"),
        ({"loads": [{"surcharge": 500, "x": [90, 110]}]}, r"loads\.0\.x: .*outside the surface"),
        ({"loads": [{"q": 500, "x": [70, 90]}]}, r"loads\.0\.q: unknown key"),
    ],
)
def test_bad_water_and_loads_are_rejected(extra, message):
    with pytest.raises(ModelError, match=message):
        model_from_dict(base(**extra))


def test_line_on_the_ground_is_allowed():
    # A water table that comes out at the toe and runs along the ground.
    m = model_from_dict(base(water={"piezometric_line": [[0, 10], [20, 10], [60, 20], [100, 20]]}))
    assert m.pore_pressure(10, 10) == 0
