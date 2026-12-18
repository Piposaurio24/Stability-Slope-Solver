"""Step 12: every benchmark case with each method, against its published factor of safety."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from slope import Circle
from slope.benchmarks import (
    EXPLAINED,
    METHOD_NAMES,
    OPEN,
    OUTSIDE,
    TOLERANCE,
    WITHIN,
    Comparison,
    _judge,
    convergence,
    load_benchmarks,
    markdown_table,
    run_benchmarks,
    run_case,
    summary_counts,
)
from slope.search import METHODS

BENCHMARKS = Path(__file__).resolve().parent.parent / "validation" / "benchmarks.yaml"


@pytest.fixture(scope="module")
def cases():
    return {c.id: c for c in load_benchmarks(BENCHMARKS)}


@pytest.fixture(scope="module")
def rows(cases):
    """Every case and method; the ACADS searches on a coarser grid to keep the test quick."""
    return run_benchmarks(list(cases.values()), grid_points=8)


def test_benchmarks_file_reads(cases):
    assert set(cases) == {"fk77_dry", "fk77_ru", "fk77_water_table", "acads_1a", "acads_1c"}
    for case in cases.values():
        assert set(case.reference) >= set(METHODS), case.id
        assert set(case.explained) <= set(METHODS), case.id
    assert cases["fk77_dry"].circle == Circle(120, 90, 80)
    assert cases["acads_1a"].circle is None and cases["acads_1a"].length_unit == "m"
    assert cases["acads_1c"].reference["spencer"] == 1.39  # one referee value for every method


def test_every_result_within_three_percent_or_explained(rows):
    counts = summary_counts(rows)
    assert counts[OUTSIDE] == 0, [r for r in rows if r.status == OUTSIDE]
    for r in rows:
        if r.status == WITHIN:
            assert abs(r.difference) <= TOLERANCE
    assert counts[WITHIN] >= 10


def test_bishop_and_spencer_are_within_two_percent_everywhere(rows):
    for r in rows:
        if r.method in ("bishop", "spencer") and r.status != OPEN:
            assert abs(r.difference) < 0.02, (r.case, r.method, r.fs)


def test_explained_outliers_are_the_ordinary_method_on_the_acads_searches(rows):
    explained = {(r.case, r.method) for r in rows if r.status == EXPLAINED}
    assert explained == {("acads_1a", "ordinary"), ("acads_1c", "ordinary")}
    for r in rows:
        if r.status == EXPLAINED:
            assert r.fs < r.reference  # the ordinary method runs low
            assert r.note


def test_water_table_case_is_open_until_its_line_is_digitized(cases, rows):
    assert cases["fk77_water_table"].model is None
    assert "piezometric_line" in cases["fk77_water_table"].open_reason
    open_rows = [r for r in rows if r.status == OPEN]
    assert {r.case for r in open_rows} == {"fk77_water_table"}
    assert all(r.fs is None and r.difference is None for r in open_rows)


def test_fixed_circle_cases_match_fredlund_and_krahn(cases):
    for case_id in ("fk77_dry", "fk77_ru"):
        for r in run_case(cases[case_id]):
            assert r.surface == "given circle" and r.status == WITHIN
            assert abs(r.difference) < 0.005, (case_id, r.method, r.fs)  # all within 0.5%


def test_a_result_outside_the_target_without_a_reason_fails():
    row = Comparison("case", "bishop", "given circle", 2.0, 2.1, None, WITHIN)
    assert row.difference == pytest.approx(0.05)
    assert _judge(row, "").status == OUTSIDE
    assert _judge(row, "a reason").status == EXPLAINED
    assert _judge(replace(row, fs=2.05), "").status == WITHIN  # +2.5%


def test_thirty_slices_are_enough(cases):
    fk = cases["fk77_dry"]
    n, fs = convergence(fk.model, fk.circle, [30, 200])
    assert list(n) == [30, 200]
    for m in METHODS:
        assert fs[m][0] == pytest.approx(fs[m][1], rel=1e-3)


def test_convergence_reports_the_slices_actually_used(cases):
    acads = cases["acads_1c"]
    circle = Circle(113.0, 140.5, 60.5)  # near Bishop's critical circle, ft
    n, fs = convergence(acads.model, circle, [2, 30], methods=("bishop",))
    assert n[0] > 2  # forced edges at the layer boundaries and bends
    assert np.all(np.isfinite(fs["bishop"]))


def test_markdown_table_has_a_line_per_result(rows):
    text = markdown_table(rows)
    assert len(text.splitlines()) == len(rows) + 2
    assert all(name in text for name in METHOD_NAMES.values())
    assert "open ²" in text and "explained ¹" in text
