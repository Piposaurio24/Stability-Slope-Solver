"""The command line (step 14).

    slope run CASE [options]

reads a slope from an input file (YAML or JSON, see slope.inputs), finds the
factor of safety by each method and prints a table. Without --circle it
searches for each method's critical circle; with it, it solves that circle.
It then saves two figures, as PNG and SVG, to output/<case>/ (or --out): the
cross-section with the critical circle of the most complete method run
(Spencer, else Bishop, else the ordinary method), and, after a search, the
map of the lowest F at each trial centre (from the Bishop search when Bishop
was run, since Spencer's search maps its grid with Bishop).

Lengths on the command line and in the table are in the input file's units
(ft, or m for an SI file); the figures are in ft, as everywhere in the
package. `python -m slope` runs the same command.

Exit status: 0 when every method gave an answer, 1 when one did not (a search
that found no circle, or no valid answer on the given circle), 2 for a bad
input file or command line.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import __version__
from .geometry import SlopeModel
from .inputs import FT_PER_M, LENGTH_UNIT, ModelError, model_from_dict, read_input
from .methods import SpencerError, SpencerResult
from .search import METHODS, Grid, SearchError, SearchResult, critical_circle, solve
from .slices import Circle, SliceError, slice_circle

METHOD_NAMES = {"ordinary": "Ordinary", "bishop": "Bishop", "spencer": "Spencer"}
PREFERENCE = ("spencer", "bishop", "ordinary")  # the method whose circle the figure shows, first one run


@dataclass
class Row:
    """One method's answer, lengths in ft."""

    method: str
    fs: float | None = None
    circle: Circle | None = None
    result: object = None  # the method's full answer on the circle
    search: SearchResult | None = None
    error: str = ""
    warnings: tuple[str, ...] = field(default=())


def main(argv: list[str] | None = None) -> int:
    parser = _parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 2
    try:
        return args.func(args, parser)
    except ModelError as e:
        print(f"slope: {args.case}: {e}", file=sys.stderr)
        return 2
    except OSError as e:
        print(f"slope: {e.strerror or e}: {e.filename or args.case}", file=sys.stderr)
        return 2


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="slope",
        description="2D limit-equilibrium slope stability: the ordinary method, Bishop simplified and Spencer.",
    )
    parser.add_argument("--version", action="version", version=f"slope {__version__}")
    sub = parser.add_subparsers(dest="command", metavar="command")

    run = sub.add_parser(
        "run",
        help="factor of safety of a slope by each method, and figures",
        description="Find the factor of safety of a slope by each method: on the critical circle (a search), "
        "or on a given circle. Prints a table and saves the figures.",
        epilog="Lengths are in the input file's units: ft, or m for a file with 'units: SI'. "
        "Example: slope run examples/acads_1c.yaml",
    )
    run.add_argument("case", help="input file, .yaml, .yml or .json")
    run.add_argument(
        "-m",
        "--methods",
        default=",".join(METHODS),
        help="comma-separated, from: ordinary, bishop, spencer (default: all three)",
    )
    run.add_argument(
        "--circle",
        nargs=3,
        type=float,
        metavar=("XC", "YC", "R"),
        help="solve this circle (centre and radius) instead of searching",
    )
    run.add_argument(
        "--grid",
        nargs=4,
        type=float,
        metavar=("XMIN", "XMAX", "YMIN", "YMAX"),
        help="the search's rectangle of trial centres (default: above the slope face, from its size)",
    )
    run.add_argument("--slices", type=int, default=30, help="number of slices (default: 30)")
    run.add_argument("-o", "--out", type=Path, help="folder for the figures (default: output/<case>)")
    run.add_argument("--no-figures", action="store_true", help="print the table only")
    run.add_argument("--json", action="store_true", help="print the results as JSON instead of the table")
    run.set_defaults(func=_run)
    return parser


def _run(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    methods = _methods(args.methods, parser)
    if args.slices < 2:
        parser.error("--slices must be at least 2")
    path = Path(args.case)
    data = read_input(path)
    model = model_from_dict(data, default_name=path.stem)
    unit = LENGTH_UNIT[data.get("units", "US")]
    scale = FT_PER_M if unit == "m" else 1.0  # file units -> ft

    if args.circle and not args.circle[2] > 0:
        parser.error("--circle: the radius must be positive")
    circle = Circle(*(v * scale for v in args.circle)) if args.circle else None
    grid = None
    if args.grid:
        x0, x1, y0, y1 = (v * scale for v in args.grid)
        try:
            grid = Grid(x=(x0, x1), y=(y0, y1))
        except ValueError as e:
            parser.error(f"--grid: {e}")
    if grid is not None and circle is not None:
        parser.error("--grid is for a search; leave it out with --circle")

    progress = sys.stderr if not args.json else None
    rows = [_solve_one(model, m, circle, grid, args.slices, progress) for m in methods]

    figures = []
    if not args.no_figures and any(r.fs is not None for r in rows):
        out = args.out if args.out is not None else Path("output") / path.stem
        figures = _figures(model, rows, out, path.stem, circle is None)

    if args.json:
        print(json.dumps(_as_json(model, path, unit, scale, rows, args.slices, circle is None, figures), indent=2))
    else:
        print(_table(model, path, unit, scale, rows, args.slices, circle is None))
        if figures:
            print()
            print("Figures: " + ", ".join(str(p) for p in figures))
    return 0 if all(r.fs is not None for r in rows) else 1


def _methods(text: str, parser: argparse.ArgumentParser) -> tuple[str, ...]:
    chosen = [m.strip().lower() for m in text.split(",") if m.strip()]
    unknown = [m for m in chosen if m not in METHODS]
    if unknown or not chosen:
        parser.error(f"--methods: choose from {', '.join(METHODS)} (got {text!r})")
    return tuple(m for m in METHODS if m in chosen)  # in the usual order, each once


def _solve_one(model: SlopeModel, method: str, circle: Circle | None, grid: Grid | None, n: int, progress) -> Row:
    name = METHOD_NAMES[method]
    if circle is None:
        if progress:
            print(f"{name}: searching for the critical circle...", end=" ", file=progress, flush=True)
        try:
            found = critical_circle(model, method, grid=grid, n_slices=n)
        except SearchError as e:
            if progress:
                print("none found", file=progress)
            return Row(method, error=str(e))
        if progress:
            print(f"F = {found.fs:.3f} ({found.evaluations} circles, {found.seconds:.1f} s)", file=progress)
        return Row(method, found.fs, found.circle, found.result, found, warnings=found.warnings)
    try:
        result = solve(slice_circle(model, circle, n), method)
    except (SliceError, SpencerError, ValueError) as e:
        return Row(method, circle=circle, error=str(e))
    fs = float(result.fs)
    if not (np.isfinite(fs) and fs > 0):
        return Row(method, circle=circle, result=result, error="no valid factor of safety on this circle")
    return Row(method, fs, circle, result, warnings=tuple(result.warnings))


def _table(model: SlopeModel, path: Path, unit: str, scale: float, rows: list[Row], n: int, searched: bool) -> str:
    how = "critical circle search" if searched else "given circle"
    lines = [
        model.name,
        f"{path.name} · {'SI' if unit == 'm' else 'US'} units · {how} · {n} slices",
        "",
        f"{'Method':<10}{'F':>8}{'x_c':>10}{'y_c':>10}{'R':>10}",
        f"{'':<10}{'':>8}{f'({unit})':>10}{f'({unit})':>10}{f'({unit})':>10}",
    ]
    for r in rows:
        name = METHOD_NAMES[r.method]
        if r.fs is None:
            lines.append(f"{name:<10}{'-':>8}   no answer: {r.error}")
            continue
        c = r.circle
        lines.append(f"{name:<10}{r.fs:>8.3f}{c.xc / scale:>10.2f}{c.yc / scale:>10.2f}{c.radius / scale:>10.2f}")
    notes = []
    for r in rows:
        if isinstance(r.result, SpencerResult) and r.fs is not None:
            notes.append(f"Spencer's interslice force angle: {r.result.theta_degrees:.1f}°")
        notes += [f"{METHOD_NAMES[r.method]}: {w}" for w in r.warnings]
    if searched and len({_rounded(r.circle, scale) for r in rows if r.fs is not None}) > 1:
        notes.append("Each method has its own critical circle.")
    if notes:
        lines += ["", *notes]
    return "\n".join(lines)


def _rounded(c: Circle, scale: float) -> tuple[float, float, float]:
    return round(c.xc / scale, 2), round(c.yc / scale, 2), round(c.radius / scale, 2)


def _as_json(
    model: SlopeModel,
    path: Path,
    unit: str,
    scale: float,
    rows: list[Row],
    n: int,
    searched: bool,
    figures: list[Path],
) -> dict:
    results = {}
    for r in rows:
        entry: dict = {"fs": r.fs}
        if r.circle is not None:
            entry["circle"] = {"xc": r.circle.xc / scale, "yc": r.circle.yc / scale, "radius": r.circle.radius / scale}
        if isinstance(r.result, SpencerResult) and r.fs is not None:
            entry["theta_degrees"] = r.result.theta_degrees
        if r.search is not None:
            entry["circles_tried"] = r.search.evaluations
            entry["seconds"] = round(r.search.seconds, 2)
        if r.error:
            entry["error"] = r.error
        entry["warnings"] = list(r.warnings)
        results[r.method] = entry
    return {
        "name": model.name,
        "file": str(path),
        "length_unit": unit,
        "slip_surface": "search" if searched else "given circle",
        "slices": n,
        "methods": results,
        "figures": [str(p) for p in figures],
    }


def _figures(model: SlopeModel, rows: list[Row], out: Path, stem: str, searched: bool) -> list[Path]:
    """The cross-section with the preferred method's circle, and after a search the F map; PNG and SVG."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .plot import plot_cross_section, plot_fs_contours, save_figure

    solved = {r.method: r for r in rows if r.fs is not None}
    main_row = solved[next(m for m in PREFERENCE if m in solved)]
    others = [f"{METHOD_NAMES[m]} {solved[m].fs:.3f}" for m in PREFERENCE if m in solved and m != main_row.method]
    note = "   ·   ".join([f"{METHOD_NAMES[main_row.method]} F = {main_row.fs:.3f}", *others])
    label = "Critical circle" if searched else "Slip circle"
    slices = main_row.result.slices

    paths = []
    fig, ax = plt.subplots(figsize=(9, 4))
    plot_cross_section(model, slices, ax=ax, circle_label=f"{label}, {slices.n} slices", note=note, title=model.name)
    paths += save_figure(fig, out / f"{stem}_cross_section")
    plt.close(fig)

    # The map is of the grid's method, Bishop for a Spencer search; show Bishop's own circle on it when run.
    mapped = solved["bishop"].search if "bishop" in solved else main_row.search
    if mapped is not None:
        fig, ax = plt.subplots(figsize=(8, 5.2))
        plot_fs_contours(model, mapped, ax=ax, title=f"{model.name}: factor of safety over the trial centres")
        paths += save_figure(fig, out / f"{stem}_fs_map")
        plt.close(fig)
    return paths


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
