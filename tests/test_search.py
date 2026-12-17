"""Step 11: the critical circle search."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
import yaml

from slope import Circle, bishop_simplified, load_model, model_from_dict, slice_circle
from slope.inputs import FT_PER_M
from slope.search import Grid, Limits, SearchError, critical_circle, default_grid

ROOT = Path(__file__).resolve().parent.parent
CASES = ROOT / "validation" / "cases"


def small(model):
    """The default grid with fewer points, to keep the tests quick."""
    return replace(default_grid(model), nx=8, ny=8, n_radii=8)


# --- against the benchmarks -----------------------------------------------------------


def test_acads_1a_bishop():
    m = load_model(CASES / "acads_1a.yaml")
    r = critical_circle(m, "bishop", grid=small(m))
    slide_circle = Circle(29.104 * FT_PER_M, 55.527 * FT_PER_M, 30.527 * FT_PER_M)
    assert r.fs <= bishop_simplified(slice_circle(m, slide_circle)).fs + 1e-6  # at least as low as on Slide's circle
    assert r.fs == pytest.approx(0.987, rel=0.01)  # Slide
    assert r.fs == pytest.approx(1.00, rel=0.03)  # ACADS referee
    assert r.warnings == ()


def test_acads_1c_bishop_and_spencer():
    m = load_model(CASES / "acads_1c.yaml")
    b = critical_circle(m, "bishop", grid=small(m))
    s = critical_circle(m, "spencer", grid=small(m))
    assert b.fs == pytest.approx(1.405, rel=0.01)  # Slide
    assert s.fs == pytest.approx(1.375, rel=0.01)  # Slide
    assert s.fs == pytest.approx(1.39, rel=0.03)  # ACADS referee
    assert s.grid_method == "bishop" and s.method == "spencer"


def test_fredlund_krahn_search_beats_the_given_circle():
    m = load_model(CASES / "fredlund_krahn_1977.yaml")
    r = critical_circle(m, "bishop", grid=small(m))
    assert r.fs < bishop_simplified(slice_circle(m, Circle(120, 90, 80))).fs


def test_taylor_chart_by_search():
    """A phi = 0 slope at 60 degrees, firm base at toe level: the search finds Taylor's 0.191."""
    h, gamma, c = 20.0, 120.0, 600.0
    run = h / np.tan(np.radians(60))
    m = model_from_dict(
        {
            "surface": [[-60, 0], [0, 0], [run, h], [run + 80, h]],
            "soils": {"clay": {"unit_weight": gamma, "cohesion": c, "friction_angle": 0}},
            "layers": [{"soil": "clay"}],
            "base": -0.001,
        }
    )
    r = critical_circle(m, "ordinary", grid=small(m))
    assert c / (r.fs * gamma * h) == pytest.approx(0.191, rel=0.02)


# --- the search itself ----------------------------------------------------------------


def test_refinement_is_no_worse_than_the_grid():
    m = load_model(CASES / "acads_1a.yaml")
    r = critical_circle(m, "bishop", grid=small(m))
    assert r.fs <= np.min(r.grid_fs) + 1e-9
    assert r.grid_fs.shape == (8, 8)
    assert r.evaluations > 8 * 8 * 8 // 2
    assert r.seconds > 0


def test_mirrored_slope_gives_the_same_answer():
    data = yaml.safe_load((CASES / "acads_1a.yaml").read_text())
    mirrored = {**data, "surface": [[90 - x, y] for x, y in reversed(data["surface"])]}
    m = load_model(CASES / "acads_1a.yaml")
    a = critical_circle(m, "bishop", grid=small(m))
    g = small(m)
    flipped = replace(g, x=(90 * FT_PER_M - g.x[1], 90 * FT_PER_M - g.x[0]))
    b = critical_circle(model_from_dict(mirrored), "bishop", grid=flipped)
    assert b.fs == pytest.approx(a.fs, rel=1e-4)
    assert b.circle.xc == pytest.approx(90 * FT_PER_M - a.circle.xc, abs=2.0)


def sand_slope():
    return model_from_dict(
        {
            "surface": [[0, 0], [20, 0], [60, 20], [100, 20]],  # 2H:1V, 20 ft high
            "soils": {"sand": {"unit_weight": 120, "cohesion": 0, "friction_angle": 32}},
            "layers": [{"soil": "sand"}],
        }
    )


def test_sand_without_a_depth_limit_runs_to_shallow_circles():
    """c' = 0: the lowest F is the infinite-slope value tan(phi) / tan(beta), on a very shallow circle."""
    m = sand_slope()
    r = critical_circle(m, "bishop", grid=small(m), limits=Limits())
    assert r.fs == pytest.approx(np.tan(np.radians(32)) / 0.5, rel=0.02)
    assert np.max(r.slices.y_top - r.slices.y_base) < 1.0


def test_minimum_depth_is_respected():
    m = sand_slope()
    r = critical_circle(m, "bishop", grid=small(m), limits=Limits(min_depth=3.0))
    assert np.max(r.slices.y_top - r.slices.y_base) >= 3.0
    assert r.fs > np.tan(np.radians(32)) / 0.5


def test_default_minimum_depth_is_5_percent_of_the_height():
    m = sand_slope()
    r = critical_circle(m, "bishop", grid=small(m))
    assert r.limits.min_depth == pytest.approx(1.0)
    assert np.max(r.slices.y_top - r.slices.y_base) >= 1.0


def test_entry_and_exit_limits():
    """Make the mass leave the face above the toe and enter close to the crest."""
    m = load_model(ROOT / "examples" / "homogeneous_dry.yaml")  # toe at x = 20 on the left, crest at x = 60
    limits = Limits(entry=(60.0, 64.0), exit=(28.0, 32.0))
    r = critical_circle(m, "bishop", grid=small(m), limits=limits)
    s = r.slices
    assert s.direction == -1  # slides toward -x: the crest end is on the right
    assert 60.0 <= s.x_right[-1] <= 64.0
    assert 28.0 <= s.x_left[0] <= 32.0


def test_grid_too_small_is_flagged():
    m = load_model(CASES / "acads_1a.yaml")
    g = default_grid(m)
    tight = Grid(x=(g.x[0], g.x[0] + 0.1 * (g.x[1] - g.x[0])), y=g.y, nx=4, ny=4, n_radii=6)
    r = critical_circle(m, "bishop", grid=tight)
    assert any("widen the grid" in w for w in r.warnings)


def test_no_admissible_circle():
    m = load_model(CASES / "acads_1a.yaml")
    with pytest.raises(SearchError, match="no circle on the grid"):
        critical_circle(m, "bishop", grid=small(m), limits=Limits(min_depth=1000))


def test_bad_arguments():
    m = load_model(CASES / "acads_1a.yaml")
    with pytest.raises(ValueError, match="method must be one of"):
        critical_circle(m, "janbu")
    with pytest.raises(ValueError, match="max > min"):
        Grid(x=(10, 0), y=(0, 10))
    with pytest.raises(ValueError, match="at least 2 points"):
        Grid(x=(0, 10), y=(0, 10), nx=1)


def test_summary():
    m = load_model(CASES / "acads_1a.yaml")
    r = critical_circle(m, "bishop", grid=small(m))
    text = r.summary()
    assert text.startswith(f"Bishop: F = {r.fs:.3f}")
    assert f"{r.evaluations} circles in" in text
