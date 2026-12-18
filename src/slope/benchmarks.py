"""Run the benchmark cases and compare with their published factors of safety (step 12).

The cases are listed in a benchmarks file (validation/benchmarks.yaml): each
names a model file, an optional water block added to it, a slip surface (a
given circle, or ``search``) and the published factor of safety, one per
method or one for all. run_benchmarks() solves every case with each method
and returns one Comparison per case and method:

    from slope.benchmarks import load_benchmarks, run_benchmarks, markdown_table
    rows = run_benchmarks(load_benchmarks("validation/benchmarks.yaml"))
    print(markdown_table(rows))

The target is agreement within +/-3%. A result outside that is either listed
under the case's ``explained`` key, with the reason, or counts as a failure.
A case whose input is not complete yet (a piezometric line still to digitize)
is reported as open rather than run.

convergence() gives the factor of safety of one circle against the number of
slices, to show that the slice count is not what sets the answer.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np
import yaml

from .geometry import SlopeModel
from .inputs import FT_PER_M, model_from_dict
from .search import METHODS, Grid, _solve, critical_circle, default_grid
from .slices import Circle, slice_circle

TOLERANCE = 0.03  # the target: within +/-3% of the published value

WITHIN, EXPLAINED, OUTSIDE, OPEN = "within", "explained", "outside", "open"


@dataclass(frozen=True)
class Case:
    """One benchmark case, read from the benchmarks file."""

    id: str
    model: SlopeModel | None  # None when the input is not complete (open)
    length_unit: str  # of the case's model file: "ft" or "m"
    circle: Circle | None  # the given slip circle in ft, or None for a search
    reference: dict[str, float]  # published F per method
    slide: dict[str, Any]  # Slide's results, for comparison only
    explained: dict[str, str]  # method -> why the result may lie outside the target
    open_reason: str = ""


@dataclass(frozen=True)
class Comparison:
    """This solver's factor of safety for one case and method, against the published value."""

    case: str
    method: str
    surface: str  # "given circle" or "search"
    reference: float | None
    fs: float | None  # None when the case is open
    slide: float | None
    status: str  # within, explained, outside or open
    note: str = ""  # the explanation, or why the case is open
    circle: Circle | None = None  # the circle solved, in ft
    seconds: float = 0.0

    @property
    def difference(self) -> float | None:
        """(this solver - published) / published."""
        if self.fs is None or self.reference is None:
            return None
        return self.fs / self.reference - 1.0


def load_benchmarks(path: str | Path) -> list[Case]:
    """Read the benchmarks file. Model paths in it are relative to the file."""
    path = Path(path)
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    return [_case(entry, path.parent) for entry in data["cases"]]


def _case(entry: dict, root: Path) -> Case:
    model_data = yaml.safe_load((root / entry["model"]).read_text(encoding="utf-8"))
    scale = FT_PER_M if model_data.get("units", "US") == "SI" else 1.0
    water = entry.get("water")
    open_reason = ""
    model = None
    if water is not None and all(v is None for v in water.values()):
        open_reason = "water input not complete: " + ", ".join(k for k, v in water.items() if v is None)
    else:
        if water is not None:
            model_data = {**model_data, "water": water}
        model = model_from_dict(model_data, default_name=entry["id"])

    surface = entry["slip_surface"]
    circle = None
    if surface != "search":
        c = surface["circle"]
        circle = Circle(c["xc"] * scale, c["yc"] * scale, c["radius"] * scale)

    reference = entry["reference_fs"]
    if not isinstance(reference, dict):  # one value for the critical surface, whatever the method
        reference = dict.fromkeys(METHODS, float(reference))
    return Case(
        id=entry["id"],
        model=model,
        length_unit="m" if scale != 1.0 else "ft",
        circle=circle,
        reference={k: float(v) for k, v in reference.items()},
        slide=(entry.get("other_software") or {}).get("slide") or {},
        explained=entry.get("explained") or {},
        open_reason=open_reason,
    )


def run_case(case: Case, methods: tuple[str, ...] = METHODS, grid: Grid | None = None) -> list[Comparison]:
    """Solve one case with each method: on its given circle, or by searching for the critical circle."""
    rows = []
    for method in methods:
        reference = case.reference.get(method)
        slide = case.slide.get(method)
        surface = "search" if case.circle is None else "given circle"
        if case.model is None:
            rows.append(Comparison(case.id, method, surface, reference, None, slide, OPEN, case.open_reason))
            continue
        if case.circle is None:
            found = critical_circle(case.model, method, grid=grid)
            fs, circle, seconds = found.fs, found.circle, found.seconds
        else:
            fs, circle, seconds = float(_solve(slice_circle(case.model, case.circle), method).fs), case.circle, 0.0
        row = Comparison(case.id, method, surface, reference, fs, slide, WITHIN, circle=circle, seconds=seconds)
        rows.append(_judge(row, case.explained.get(method, "")))
    return rows


def _judge(row: Comparison, explanation: str) -> Comparison:
    d = row.difference
    if d is None or abs(d) <= TOLERANCE:
        return row
    if explanation:
        return replace(row, status=EXPLAINED, note=explanation)
    return replace(row, status=OUTSIDE)


def run_benchmarks(cases: list[Case], methods: tuple[str, ...] = METHODS, grid_points: int | None = None):
    """Every case with each method. grid_points, if given, sets a coarser search grid (for quick tests)."""
    rows = []
    for case in cases:
        grid = None
        if grid_points is not None and case.model is not None:
            g = default_grid(case.model)
            grid = Grid(g.x, g.y, grid_points, grid_points, grid_points)
        rows += run_case(case, methods, grid)
    return rows


def convergence(model: SlopeModel, circle: Circle, counts, methods: tuple[str, ...] = METHODS):
    """F on one circle against the number of slices.

    Returns (n, F) where n is the number of slices actually used for each
    requested count (it can be a few more, where edges are forced) and F is a
    dict of arrays, one per method.
    """
    n, fs = [], {m: [] for m in methods}
    for k in counts:
        s = slice_circle(model, circle, int(k))
        n.append(s.n)
        for m in methods:
            fs[m].append(float(_solve(s, m).fs))
    return np.array(n), {m: np.array(v) for m, v in fs.items()}


# --- the report --------------------------------------------------------------------------------

METHOD_NAMES = {"ordinary": "Ordinary", "bishop": "Bishop", "spencer": "Spencer"}


def _f(x: float | None, digits: int = 3) -> str:
    return "–" if x is None else f"{x:.{digits}f}"


def _pct(x: float | None) -> str:
    return "–" if x is None else f"{100 * x:+.1f}%"


def markdown_table(rows: list[Comparison]) -> str:
    """The validation table: published F, this solver's F, the difference and the verdict."""
    lines = [
        "| Case | Method | Slip surface | Published F | This solver | Difference | Slide | Result |",
        "|---|---|---|---|---|---|---|---|",
    ]
    status = {WITHIN: "within ±3%", EXPLAINED: "explained ¹", OUTSIDE: "**outside ±3%**", OPEN: "open ²"}
    for r in rows:
        published = _f(r.reference, 2 if r.surface == "search" else 3)  # the referee values have two decimals
        lines.append(
            f"| `{r.case}` | {METHOD_NAMES[r.method]} | {r.surface} | {published} "
            f"| {_f(r.fs)} | {_pct(r.difference)} | {_f(r.slide)} | {status[r.status]} |"
        )
    return "\n".join(lines)


def summary_counts(rows: list[Comparison]) -> dict[str, int]:
    """How many results are within, explained, outside and open."""
    return {k: sum(r.status == k for r in rows) for k in (WITHIN, EXPLAINED, OUTSIDE, OPEN)}
