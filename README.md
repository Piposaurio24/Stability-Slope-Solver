# Slope Stability Solver

[![tests](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml/badge.svg)](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml)

A 2D limit-equilibrium slope stability program in Python. It computes the factor of safety of a slope by the **ordinary method of slices**, **Bishop's simplified method** and **Spencer's method**, searches automatically for the critical circular slip surface, and is validated against published benchmark problems.

![ACADS 1(c): a three-soil slope and its critical slip circle by Spencer's method, F = 1.372 against the referee's 1.39](docs/figures/cross_section_acads_1c.png)

> Work in progress: steps 1–14 of 16 are built. The README and the write-up come next.

## Validation

Every benchmark case, run with each method (step 12). Fredlund & Krahn (1977) give one factor of safety per method on a given circle; ACADS (Giam & Donald 1989) gives one referee value for the critical surface, which the solver finds by its own search.

| Case | Ordinary | Bishop | Spencer |
|---|---|---|---|
| Fredlund & Krahn, dry | 1.927 (1.928) | 2.076 (2.080) | 2.072 (2.073) |
| Fredlund & Krahn, rᵤ = 0.25 | 1.605 (1.607) | 1.759 (1.766) | 1.757 (1.761) |
| ACADS 1(a), search | 0.942 (1.00) ¹ | 0.986 (1.00) | 0.985 (1.00) |
| ACADS 1(c), three soils, search | 1.227 (1.39) ¹ | 1.403 (1.39) | 1.372 (1.39) |

Published values in brackets. Bishop and Spencer are within 1.5% everywhere (target ±3%) and within 0.4% of Slide.
¹ The ordinary method ignores interslice forces and runs low on deep circles in frictional soil, as expected; see [validation/README.md](validation/README.md). The Fredlund & Krahn water-table case waits on its piezometric line. Full table, critical circles and the slice-count study: [validation/results.md](validation/results.md).

The [project guide (PDF)](docs/Slope_Stability_Solver_project_guide.pdf) explains what the project is for, the terms it uses, how it works and how it was built, step by step. Rebuild it with `python docs/build_guide.py`.

## Status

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
- [x] 12. Validate against benchmarks: [validation/results.md](validation/results.md); the Fredlund & Krahn water-table case runs once its line is digitized (step 2)
- [x] 13. Figures: [docs/figures/](docs/figures/), drawn by `python docs/make_figures.py`

**Stage 5 · Package and publish**
- [x] 14. Package it: `slope run` and the [examples](examples/)
- [ ] 15. README
- [ ] 16. Write-up and sharing

## Command line

```bash
pip install git+https://github.com/Piposaurio24/Stability-Slope-Solver.git
slope run my_slope.yaml
```

To try it on the examples, clone the repository and install it instead (see [Setup](#setup)), then:

```
$ slope run examples/acads_1c.yaml
Ordinary: searching for the critical circle... F = 1.227 (2261 circles, 3.1 s)
Bishop: searching for the critical circle... F = 1.403 (2200 circles, 3.5 s)
Spencer: searching for the critical circle... F = 1.372 (2388 circles, 7.2 s)
ACADS 1(c), three-layer slope
acads_1c.yaml · SI units · critical circle search · 30 slices

Method           F       x_c       y_c         R
                         (m)       (m)       (m)
Ordinary     1.227     35.60     39.40     15.74
Bishop       1.403     34.45     42.82     18.45
Spencer      1.372     34.47     42.54     18.10

Spencer's interslice force angle: 21.2°
Each method has its own critical circle.

Figures: output/acads_1c/acads_1c_cross_section.png, ...
```

It searches for each method's critical circle, prints the table, and saves two figures as PNG and SVG to `output/<case>/`: the cross-section with the critical circle, and the map of the lowest F at each trial centre. Options:

| Option | What it does |
|---|---|
| `--circle XC YC R` | solve this circle instead of searching |
| `-m bishop,spencer` | only these methods (default: all three) |
| `--grid XMIN XMAX YMIN YMAX` | the rectangle of trial centres (default: above the slope face, sized from the slope) |
| `--slices N` | number of slices (default 30) |
| `-o DIR`, `--no-figures` | where to save the figures, or none |
| `--json` | the results as JSON, for scripts |

Lengths are in the input file's units: ft, or m for an SI file. The exit status is 0 when every method gave an answer, 1 when one did not, and 2 for a bad input file. `python -m slope` is the same command. [examples/](examples/) lists the command for each benchmark.

## Input format

A slope is described in a YAML or JSON file, in US units (ft, pcf, psf, degrees) or, with `units: SI`, in m, kN/m³, kPa and degrees: the ground surface as a line of points, each soil once by name, then the layers from top to bottom with the line of each one's lower boundary. See [examples/](examples/) and the docstring in [src/slope/inputs.py](src/slope/inputs.py).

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

Two optional blocks add water and loads:

```yaml
water:
  piezometric_line: [[0, 5], [20, 5], [60, 15], [100, 15]]   # ft; or instead: ru: 0.25
loads:
  - surcharge: 400     # psf, uniform and vertical
    x: [70, 90]        # ft, where it acts
```

An optional `base: 0` gives the elevation of the bottom of the model (rock, say); no slip circle may go below it.

A mistake in the file stops the load with one line per problem, for example `soils.clay.cohesion: Input should be greater than or equal to 0`.

## Setup

```bash
git clone https://github.com/Piposaurio24/Stability-Slope-Solver.git
cd Stability-Slope-Solver
python -m venv .venv            # Windows, if `python` is not found: py -m venv .venv
.venv\Scripts\activate          # macOS/Linux: source .venv/bin/activate
pip install -e ".[dev]"
pytest
```

The program loads a slope, finds the factor of safety of a trial circle by the ordinary method, Bishop's simplified method and Spencer's method, and searches for the critical circle. `slope run` does all of it from the command line, `python validation/run_validation.py` reruns the validation and `python docs/make_figures.py` redraws the figures.

```python
from slope import Circle, bishop_simplified, load_model, ordinary_method, slice_circle, spencer
from slope.plot import plot_cross_section, plot_fs_contours, save_figure

m = load_model("examples/fredlund_krahn_1977.yaml")
s = slice_circle(m, Circle(xc=120, yc=90, radius=80))  # 30 slices by default
s.weight.sum()  # 257,479 lb/ft
r = ordinary_method(s)
r.fs  # 1.927 (Fredlund & Krahn: 1.928)
print(r.table())  # the calculation slice by slice
b = bishop_simplified(s)
b.fs, b.iterations  # 2.076 in 4 iterations (Fredlund & Krahn: 2.080)
sp = spencer(s)
sp.fs, sp.theta_degrees  # 2.072 at 14.6 degrees (Fredlund & Krahn: 2.073)
plot_cross_section(m, s)

from slope import critical_circle

a = load_model("examples/acads_1a.yaml")
c = critical_circle(a, "bishop")  # grid of centres and radii, then Nelder-Mead
print(c.summary())  # Bishop: F = 0.986 ... (ACADS referee 1.00, Slide 0.987)
ax = plot_cross_section(a, c.slices, note=f"Bishop F = {c.fs:.3f}")
plot_fs_contours(a, c)  # lowest F at each trial centre
save_figure(ax.figure, "acads_1a")  # acads_1a.png and acads_1a.svg
```

## Project layout

| Path | Contents |
|---|---|
| `src/slope/` | The package: `soils`, `geometry`, `water`, `loads`, `inputs` (file format and checks), `slices`, `methods/` (`oms`, `bishop`, `spencer`), `search`, `benchmarks` (the validation runner), `plot` (cross-section, F contour map, convergence plot), `cli` (`slope run`). |
| `examples/` | Example input files, the benchmark inputs among them; [examples/README.md](examples/README.md) gives the command for each |
| `validation/` | Benchmark cases, their published factors of safety, and the validation results (`run_validation.py`, `results.md`) |
| `tests/` | pytest tests |
| `docs/` | Theory notes, the project guide and the script that builds it, the figures and `make_figures.py` |
| `.github/workflows/` | CI: ruff and pytest on every push, and a clean install of the built wheel that runs an example on Linux and Windows |

See [CONTRIBUTING.md](CONTRIBUTING.md) for the checks to run before a pull request.

## License

MIT. See [LICENSE](LICENSE).
