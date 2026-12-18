# Slope Stability Solver

[![tests](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml/badge.svg)](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml)
![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

**The factor of safety of a soil slope by three limit-equilibrium methods, with an automatic search for the critical slip circle, checked against published benchmark problems.**

![ACADS 1(c): a three-soil slope and its critical slip circle by Spencer's method, F = 1.372 against the referee's 1.39](docs/figures/cross_section_acads_1c.png)

Will this slope slide? Geotechnical engineers answer that with the method of slices: cut a trial slip surface into vertical slices, balance the forces on each, and compare the soil's strength with what it takes to hold the mass up. That ratio is the factor of safety, F; below 1 the slope fails. The answer is the lowest F over all possible slip surfaces. This program does that for 2D cross-sections with layered soils, groundwater and surface loads, by the **ordinary method**, **Bishop's simplified method** and **Spencer's method**, the same calculation commercial programs such as Slide2 and SLOPE/W run. It was built from scratch in Python as a portfolio project, with the emphasis on showing that the numbers are right. The [one-page write-up](docs/writeup.md) tells the story: what it does, how it was checked, and what Bishop and Spencer taught along the way.

## Quick start

Python 3.11 or newer:

```bash
git clone https://github.com/Piposaurio24/Stability-Slope-Solver.git && cd Stability-Slope-Solver
pip install .
slope run examples/acads_1c.yaml
```

```
ACADS 1(c), three-layer slope
acads_1c.yaml · SI units · critical circle search · 30 slices

Method           F       x_c       y_c         R
                         (m)       (m)       (m)
Ordinary     1.227     35.60     39.40     15.74
Bishop       1.403     34.45     42.82     18.45
Spencer      1.372     34.47     42.54     18.10

Figures: output/acads_1c/acads_1c_cross_section.png, ...
```

It searches for each method's critical circle in about 15 s, prints the table and saves the figures. To use it on your own slope, describe it in a YAML file ([input format](#input-format)) and run `slope run my_slope.yaml`. Installing into a virtual environment is a good idea, and some Linux systems require one before `pip install`; [Development](#development) shows how.

## Validation

Every benchmark case, run with each method. Fredlund & Krahn (1977) give one factor of safety per method on a given circle; ACADS (Giam & Donald 1989) gives one referee value for the critical surface, which the solver finds by its own search.

| Case | Ordinary | Bishop | Spencer |
|---|---|---|---|
| Fredlund & Krahn, dry | 1.927 (1.928) | 2.076 (2.080) | 2.072 (2.073) |
| Fredlund & Krahn, rᵤ = 0.25 | 1.605 (1.607) | 1.759 (1.766) | 1.757 (1.761) |
| ACADS 1(a), search | 0.942 (1.00) ¹ | 0.986 (1.00) | 0.985 (1.00) |
| ACADS 1(c), three soils, search | 1.227 (1.39) ¹ | 1.403 (1.39) | 1.372 (1.39) |

Published values in brackets. Bishop and Spencer are within 1.5% of every published value (target ±3%) and within 0.4% of the commercial program Slide2 on the same problems.
¹ The ordinary method ignores the forces between slices and runs low on deep circles through frictional soil, as it is known to; 30 slices are within 0.1% of 200, so it is not the slice count. [validation/README.md](validation/README.md) has the reasoning and [validation/results.md](validation/results.md) the full table, the critical circles and the slice-count study. A test fails if any result leaves ±3% without a written reason.

## What it does

- **Three methods** on any circular slip surface:

  | Method | Equilibrium satisfied | Forces between slices |
  |---|---|---|
  | Ordinary (Fellenius) | moment | ignored |
  | Bishop simplified | moment, and vertical force | horizontal |
  | Spencer | moment and force, fully | parallel, at an angle it solves for |

- **Critical circle search:** a grid of trial centres with a range of radii at each, then Nelder-Mead refinement of the best few. A minimum depth keeps it off trivially shallow surface skins; it warns if the minimum lies on the edge of the grid, and maps the lowest F at each centre.
- **Layered soils**, each with unit weight γ, effective cohesion c′ and friction angle φ′, separated by boundaries of any shape; an optional firm base that no circle may cut.
- **Groundwater** as a piezometric line or a pore pressure ratio rᵤ, and **surface surcharges** such as a stockpile or traffic.
- **Input in US or SI units** (YAML or JSON), checked when it loads: a mistake stops with one line naming the key and the problem.
- **Checks you can follow:** every result prints its calculation slice by slice, and warns where it should not be trusted (Bishop's m_α small or negative near the toe, a negative normal force on a slice, Spencer's line of thrust outside the mass).
- **A command line, a Python API and figures** (cross-section, F map, convergence), as PNG and SVG.

## Limits

These are deliberate limits of version 1. It is not a design tool: designs need checked commercial software and an engineer's judgment.

- **Circular slip surfaces only.** A slide along a thin weak layer follows a non-circular surface, which this solver will not find; its F can then be too high.
- **Two dimensions:** one cross-section, as if the slope were infinitely long. Real slides are 3D, and 2D analysis is usually somewhat conservative.
- **No earthquake loading, reinforcement, anchors or tension cracks.**
- **Water is given, not computed:** no seepage analysis, no suction above the water table, and no water ponded against the slope.
- **Very steep slopes** (above about 60°): the sliding mass runs between the circle's two crossings of the ground, so it can include soil in front of the toe, and F comes out higher than Taylor's chart: 2.5% at 75°, 11% on a vertical cut. Up to 60° the two agree within 0.2%.
- **Drained strength (c′, φ′).** An undrained analysis can be run by entering the undrained strength as c with φ = 0 and no water.

## Command line

```bash
slope run CASE [options]
```

Without `--circle`, it searches for each method's critical circle; with it, it solves that circle. It prints the table and saves two figures as PNG and SVG to `output/<case>/`: the cross-section with the critical circle of the most complete method run, and the map of the lowest F at each trial centre.

| Option | What it does |
|---|---|
| `--circle XC YC R` | solve this circle instead of searching |
| `-m bishop,spencer` | only these methods (default: all three) |
| `--grid XMIN XMAX YMIN YMAX` | the rectangle of trial centres (default: above the slope face, sized from the slope) |
| `--slices N` | number of slices (default 30) |
| `-o DIR`, `--no-figures` | where to save the figures, or none |
| `--json` | the results as JSON, for scripts |

Lengths are in the input file's units: ft, or m for an SI file. The exit status is 0 when every method gave an answer, 1 when one did not, and 2 for a bad input file. `python -m slope` is the same command. [examples/](examples/) gives the command that reproduces each benchmark.

## Input format

A slope is described in a YAML or JSON file, in US units (ft, pcf, psf, degrees) or, with `units: SI`, in m, kN/m³, kPa and degrees: the ground surface as a line of points from left to right, each soil once by name, then the layers from top to bottom with the line of each one's lower boundary.

```yaml
name: Homogeneous dry slope
surface: [[0, 0], [20, 0], [60, 20], [100, 20]]   # [x, y] ft
soils:
  Silty clay:
    unit_weight: 120     # pcf
    cohesion: 200        # c', psf
    friction_angle: 20   # phi', degrees
layers:
  - soil: Silty clay     # the last layer has no bottom
```

Optional blocks add water, loads and a firm base:

```yaml
water:
  piezometric_line: [[0, 5], [20, 5], [60, 15], [100, 15]]   # ft; or instead: ru: 0.25
loads:
  - surcharge: 400     # psf, uniform and vertical
    x: [70, 90]        # ft, where it acts
base: -10              # ft, e.g. rock: no slip circle may go below it
```

A layered slope gives each layer but the last a `bottom: [[x, y], ...]`. [examples/](examples/) has one of each kind, and the docstring of [src/slope/inputs.py](src/slope/inputs.py) has the full format. A mistake stops the load with one line per problem, for example `soils.clay.cohesion: Input should be greater than or equal to 0`.

## Python

```python
from slope import Circle, bishop_simplified, critical_circle, load_model, ordinary_method, slice_circle, spencer
from slope.plot import plot_cross_section, plot_fs_contours, save_figure

m = load_model("examples/fredlund_krahn_1977.yaml")
s = slice_circle(m, Circle(xc=120, yc=90, radius=80))  # 30 slices by default
r = ordinary_method(s)
r.fs  # 1.927 (Fredlund & Krahn: 1.928)
print(r.table())  # the calculation slice by slice
b = bishop_simplified(s)
b.fs, b.iterations  # 2.076 in 4 iterations (Fredlund & Krahn: 2.080)
sp = spencer(s)
sp.fs, sp.theta_degrees  # 2.072 at 14.6 degrees (Fredlund & Krahn: 2.073)

a = load_model("examples/acads_1a.yaml")
c = critical_circle(a, "bishop")  # grid of centres and radii, then Nelder-Mead
print(c.summary())  # Bishop: F = 0.986 ... (ACADS referee 1.00, Slide 0.987)
ax = plot_cross_section(a, c.slices, note=f"Bishop F = {c.fs:.3f}")
plot_fs_contours(a, c)  # lowest F at each trial centre
save_figure(ax.figure, "acads_1a")  # acads_1a.png and acads_1a.svg
```

The [demo notebook](examples/demo.ipynb) goes further: one circle by the three methods, the search and its F map, how F falls as the water rises, and the validation table.

## How it works

1. **Read and check** the input file, and convert SI to US units.
2. **Slice** the circle into vertical slices, 30 by default, with an edge wherever something changes: a bend in the ground, a layer boundary, the water line, the end of a load, or where the circle crosses a boundary. Each slice's base then lies in one soil and its weight is exact. Each slice gets its weight, the load on top, the base angle, and the pore pressure and soil strength at the middle of its base. Where the circle meets a line is solved exactly, not from a polygon.
3. **Solve** with each method. The ordinary method is closed-form; Bishop iterates on F; Spencer solves for F and the interslice angle θ together, so that force and moment equilibrium both hold.
4. **Search** for the circle with the lowest F.

Every equation the code uses is written out in [docs/theory.md](docs/theory.md). The [project guide (PDF)](docs/Slope_Stability_Solver_project_guide.pdf) explains the terms, the design and how the project was built, step by step.

## Development

```bash
git clone https://github.com/Piposaurio24/Stability-Slope-Solver.git
cd Stability-Slope-Solver
python -m venv .venv            # Windows, if `python` is not found: py -m venv .venv
.venv\Scripts\activate          # macOS/Linux: source .venv/bin/activate
pip install -e ".[dev]"
pytest                               # about 500 tests, 2 minutes
ruff check . && ruff format --check .
python validation/run_validation.py  # rewrites validation/results.md
python docs/make_figures.py          # redraws docs/figures/
python docs/build_guide.py           # rebuilds the project guide PDF
```

GitHub Actions runs ruff and the tests on Python 3.11 and 3.13 on every push, and installs the built package into a clean Python on Linux and Windows to run an example. See [CONTRIBUTING.md](CONTRIBUTING.md).

| Path | Contents |
|---|---|
| `src/slope/` | The package: `inputs` (file format and checks), `soils`, `geometry`, `water`, `loads`, `slices`, `methods/` (`oms`, `bishop`, `spencer`), `search`, `benchmarks` (the validation runner), `plot`, `cli` (`slope run`) |
| `examples/` | Input files, the benchmark slopes among them, and the demo notebook; [examples/README.md](examples/README.md) gives the command for each |
| `validation/` | The benchmark cases with their published values and sources, and the results |
| `tests/` | pytest: hand-checkable cases, Taylor's chart, properties every method must satisfy, the benchmarks, the command line and the notebook |
| `docs/` | Theory notes, the project guide and its build script, the figures and the script that draws them |

## Status

Version 1.0.0 is released: the solver, search, validation, figures, command line and write-up are complete. Still open:

- the Fredlund & Krahn case with a water table, whose piezometric line is still to be digitized from the paper;
- a hand calculation of one circle by the ordinary method, to compare with the code (a test waits for its value);
- Bishop's equation derived by hand in docs/theory.md.

Ideas for version 2 (non-circular surfaces, a seismic coefficient, Morgenstern–Price, tension cracks and more) are at the end of the [write-up](docs/writeup.md#limits-and-version-2).

<details>
<summary>The 16 planned steps</summary>

**Stage 1 · Theory, benchmarks and repo**
- [ ] 1. Refresh the theory: notes and assumptions table in [docs/theory.md](docs/theory.md); hand derivation still to add
- [ ] 2. Pick the benchmark cases: five cases from Fredlund & Krahn (1977) and ACADS (1989) in [validation/](validation/); the Fredlund & Krahn water-table line is still to digitize
- [x] 3. Set up the repo

**Stage 2 · Model the slope**
- [x] 4. Input file and validation
- [x] 5. Water and loads
- [x] 6. Slice generator

**Stage 3 · Build the solvers**
- [ ] 7. Ordinary method: written and checked against Fredlund & Krahn; hand calculation still to compare
- [x] 8. Bishop simplified
- [x] 9. Spencer
- [x] 10. Solver tests

**Stage 4 · Search, validate and chart**
- [x] 11. Critical surface search
- [x] 12. Validate against benchmarks: [validation/results.md](validation/results.md)
- [x] 13. Figures: [docs/figures/](docs/figures/), drawn by `python docs/make_figures.py`

**Stage 5 · Package and publish**
- [x] 14. Package it: `slope run`, the [examples](examples/) and the v1.0.0 release
- [x] 15. README and the [demo notebook](examples/demo.ipynb)
- [ ] 16. Write-up and sharing: the [write-up](docs/writeup.md) is done; the post is still to come

</details>

## References

- Duncan, J. M., Wright, S. G. and Brandon, T. L. (2014). *Soil Strength and Slope Stability*, 2nd ed. Wiley. The main reference for this project.
- Bishop, A. W. (1955). The use of the slip circle in the stability analysis of slopes. *Géotechnique*, 5(1), 7–17.
- Spencer, E. (1967). A method of analysis of the stability of embankments assuming parallel inter-slice forces. *Géotechnique*, 17(1), 11–26.
- Fredlund, D. G. and Krahn, J. (1977). Comparison of slope stability methods of analysis. *Canadian Geotechnical Journal*, 14(3), 429–439.
- Giam, P. S. K. and Donald, I. B. (1989). *Example problems for testing soil slope stability programs*. Civil Engineering Research Report 8/1989, Monash University.
- Taylor, D. W. (1937). Stability of earth slopes. *Journal of the Boston Society of Civil Engineers*, 24(3), 197–246.
- Whitman, R. V. and Bailey, W. A. (1967). Use of computers for slope stability analysis. *Journal of the Soil Mechanics and Foundations Division*, ASCE, 93(SM4), 475–498.
- US Army Corps of Engineers (2003). *Slope Stability*. Engineer Manual EM 1110-2-1902.
- Rocscience, *Slide2 Slope Stability Verification Manual*, and Seequent, *GeoStudio Slope Stability Verification Manual*: the source of the benchmark geometry and comparison values.

## License

MIT. See [LICENSE](LICENSE).
