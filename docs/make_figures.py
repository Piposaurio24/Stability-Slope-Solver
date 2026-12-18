"""Draw the project's figures into docs/figures/, as PNG and SVG (step 13).

    python docs/make_figures.py

- cross_section_acads_1c: the hero figure. ACADS 1(c), three soils, with
  Spencer's critical circle cut into slices.
- fs_contours_acads_1c: the lowest factor of safety at each trial centre of
  a Bishop search on ACADS 1(c), with the critical circle; from a 24 x 24
  grid, twice as fine as the default, so the contours are smooth.
- cross_section_water: the example slope with a water table and a surcharge,
  and its critical circle by Bishop.
- convergence: F against the number of slices (the step 12 study).

All in one style (slope.plot), lengths in ft. Takes about 30 s.
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from slope import load_model
from slope.benchmarks import convergence, load_benchmarks
from slope.plot import plot_convergence, plot_cross_section, plot_fs_contours, save_figure
from slope.search import critical_circle, default_grid

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "figures"
COUNTS = [4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100, 150, 200]


def hero_and_contours() -> None:
    cases = {c.id: c for c in load_benchmarks(ROOT / "validation" / "benchmarks.yaml")}
    model = cases["acads_1c"].model
    spencer = critical_circle(model, "spencer")
    bishop = critical_circle(model, "bishop")
    referee = cases["acads_1c"].reference["spencer"]

    fig, ax = plt.subplots(figsize=(9, 4))
    plot_cross_section(
        model,
        spencer.slices,
        ax=ax,
        circle_label=f"Critical circle, {spencer.slices.n} slices",
        note=f"Spencer F = {spencer.fs:.3f}   ·   Bishop {bishop.fs:.3f}   ·   ACADS referee {referee:.2f}",
        title="ACADS 1(c): a three-soil slope and its critical slip circle",
    )
    ax.set_xlim(85, 205)  # the slope and its surroundings; the model runs from 66 to 230 ft
    ax.set_ylim(64, 150)
    save_figure(fig, OUT / "cross_section_acads_1c")
    plt.close(fig)

    # The map from a grid twice as fine as the search's default, for smoother contours.
    fine = replace(default_grid(model), nx=24, ny=24)
    mapped = critical_circle(model, "bishop", grid=fine)
    fig, ax = plt.subplots(figsize=(8, 5.2))
    plot_fs_contours(model, mapped, ax=ax, title="ACADS 1(c): factor of safety over the grid of trial centres")
    save_figure(fig, OUT / "fs_contours_acads_1c")
    plt.close(fig)


def water_example() -> None:
    model = load_model(ROOT / "examples" / "water_and_surcharge.yaml")
    found = critical_circle(model, "bishop")
    fig, ax = plt.subplots(figsize=(9, 3.6))
    plot_cross_section(
        model,
        found.slices,
        ax=ax,
        circle_label=f"Critical circle, {found.slices.n} slices",
        note=f"Bishop F = {found.fs:.3f}",
        title="Example slope with a water table and a surcharge",
    )
    save_figure(fig, OUT / "cross_section_water")
    plt.close(fig)


def convergence_figure() -> None:
    cases = {c.id: c for c in load_benchmarks(ROOT / "validation" / "benchmarks.yaml")}
    fk, acads = cases["fk77_dry"], cases["acads_1c"]
    acads_circle = critical_circle(acads.model, "bishop").circle
    n_fk, fs_fk = convergence(fk.model, fk.circle, COUNTS)
    n_ac, fs_ac = convergence(acads.model, acads_circle, COUNTS)

    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    plot_convergence(n_fk, fs_fk, fk.reference, ax=axes[0], title="Fredlund & Krahn (1977), given circle")
    plot_convergence(n_ac, fs_ac, acads.reference, ax=axes[1], title="ACADS 1(c), Bishop's critical circle")
    fig.tight_layout()
    save_figure(fig, OUT / "convergence")
    plt.close(fig)


def main() -> None:
    hero_and_contours()
    water_example()
    convergence_figure()
    print(f"wrote 4 figures to {OUT.relative_to(ROOT)}, PNG and SVG")


if __name__ == "__main__":
    main()
