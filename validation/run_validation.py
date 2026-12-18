"""Run every benchmark case with each method and write the validation results (step 12).

    python validation/run_validation.py

Writes validation/results.md (the validation table, the critical circles and
the slice-count study) and docs/figures/convergence.png and .svg. Takes about
15 s: the ACADS cases search for the critical circle with each method.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from slope.benchmarks import (
    EXPLAINED,
    METHOD_NAMES,
    OPEN,
    convergence,
    load_benchmarks,
    markdown_table,
    run_benchmarks,
    summary_counts,
)
from slope.inputs import FT_PER_M
from slope.plot import plot_convergence, save_figure

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = HERE / "results.md"
FIGURE = ROOT / "docs" / "figures" / "convergence"
COUNTS = [4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200]


def main() -> None:
    cases = {c.id: c for c in load_benchmarks(HERE / "benchmarks.yaml")}
    rows = run_benchmarks(list(cases.values()))
    counts = summary_counts(rows)
    run = len(rows) - counts[OPEN]

    out = [
        "# Validation results",
        "",
        "Written by `python validation/run_validation.py` from [benchmarks.yaml](benchmarks.yaml) (step 12); "
        "rerun it rather than editing this file. The cases and sources are described in [README.md](README.md).",
        "",
        f"**{run} results run: {counts['within']} within ±3% of the published value, "
        f"{counts['explained']} outside it and explained, {counts['outside']} unexplained. "
        f"{counts[OPEN]} open.**",
        "",
        "Published F: Fredlund & Krahn (1977) give one value per method on a given circle; ACADS gives one referee "
        "value for the critical surface, whatever the method. Slide's results are for comparison only.",
        "",
        markdown_table(rows),
        "",
    ]
    explained = [r for r in rows if r.status == EXPLAINED]
    if explained:
        out.append("¹ Explained, from `explained` in benchmarks.yaml (the full reasoning is in README.md):")
        out.append("")
        out += [f"- `{r.case}`, {METHOD_NAMES[r.method]}: {r.note}" for r in explained]
        out.append("")
    opened = sorted({(r.case, r.note) for r in rows if r.status == OPEN})
    if opened:
        out.append("² Open, not run yet:")
        out.append("")
        out += [f"- `{case}`: {note}." for case, note in opened]
        out.append("")

    out += [
        "## Critical circles",
        "",
        "Found by the search (step 11) with its default grid and limits. Lengths in m, as in the ACADS files.",
        "",
        "| Case | Method | Centre x | Centre y | Radius | F |",
        "|---|---|---|---|---|---|",
    ]
    for r in rows:
        if r.surface == "search" and r.circle is not None:
            c = r.circle
            out.append(
                f"| `{r.case}` | {METHOD_NAMES[r.method]} | {c.xc / FT_PER_M:.2f} | {c.yc / FT_PER_M:.2f} "
                f"| {c.radius / FT_PER_M:.2f} | {r.fs:.3f} |"
            )
    for case in cases.values():
        slide = case.slide.get("critical_circle_bishop")
        if slide:
            out.append(
                f"| `{case.id}` | Slide, Bishop | {slide['xc']:.2f} | {slide['yc']:.2f} | {slide['radius']:.2f} "
                f"| {case.slide['bishop']:.3f} |"
            )
    out.append("")

    # Slice-count study: Fredlund & Krahn's given circle, and the layered ACADS 1(c) on its Bishop critical circle.
    fk = cases["fk77_dry"]
    acads = cases["acads_1c"]
    acads_circle = next(r.circle for r in rows if r.case == "acads_1c" and r.method == "bishop")
    n_fk, fs_fk = convergence(fk.model, fk.circle, COUNTS)
    n_ac, fs_ac = convergence(acads.model, acads_circle, COUNTS)

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    plot_convergence(n_fk, fs_fk, fk.reference, ax=axes[0], title="Fredlund & Krahn (1977), given circle")
    plot_convergence(n_ac, fs_ac, acads.reference, ax=axes[1], title="ACADS 1(c), Bishop's critical circle")
    fig.tight_layout()
    save_figure(fig, FIGURE)
    plt.close(fig)

    out += [
        "## Slice count",
        "",
        "![F against the number of slices](../docs/figures/convergence.png)",
        "",
        "F on a fixed circle as the number of slices grows. On ACADS 1(c) the slicer forces edges at every layer "
        "boundary and bend, so a few small counts give more slices than asked for.",
        "",
    ]
    for title, n, fs in (("Fredlund & Krahn, dry, given circle", n_fk, fs_fk), ("ACADS 1(c)", n_ac, fs_ac)):
        out += [f"**{title}**", "", "| Slices | Ordinary | Bishop | Spencer |", "|---|---|---|---|"]
        seen = set()
        for i, k in enumerate(n):
            if k in seen:
                continue
            seen.add(k)
            out.append(f"| {k} | {fs['ordinary'][i]:.4f} | {fs['bishop'][i]:.4f} | {fs['spencer'][i]:.4f} |")
        out.append("")
        at_30 = list(n).index(min(n, key=lambda v: abs(v - 30)))
        worst = max(abs(fs[m][at_30] / fs[m][-1] - 1) for m in fs)
        out += [f"At {n[at_30]} slices every method is within {100 * worst:.2f}% of its value at {n[-1]}.", ""]

    RESULTS.write_text("\n".join(out), encoding="utf-8", newline="\n")
    print(markdown_table(rows))
    print(f"\nwrote {RESULTS.relative_to(ROOT)} and {FIGURE.relative_to(ROOT)}.png/.svg")


if __name__ == "__main__":
    main()
