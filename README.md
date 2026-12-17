# Slope Stability Solver

[![tests](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml/badge.svg)](https://github.com/Piposaurio24/Stability-Slope-Solver/actions/workflows/tests.yml)

A 2D limit-equilibrium slope stability program in Python. It computes the factor of safety of a slope by the **ordinary method of slices**, **Bishop's simplified method** and **Spencer's method**, searches automatically for the critical circular slip surface, and is validated against published benchmark problems.

> Work in progress. The validation table will go here once the solver is finished.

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
- [ ] 12. Validate against benchmarks
- [ ] 13. Figures

**Stage 5 · Package and publish**
- [ ] 14. Package it
- [ ] 15. README
- [ ] 16. Write-up and sharing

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

The program loads a slope, finds the factor of safety of a trial circle by the ordinary method, Bishop's simplified method and Spencer's method, and searches for the critical circle. The validation table (step 12) and the command line (step 14) come next.

```python
from slope import Circle, bishop_simplified, load_model, ordinary_method, slice_circle, spencer
from slope.plot import plot_cross_section

m = load_model("validation/cases/fredlund_krahn_1977.yaml")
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

a = load_model("validation/cases/acads_1a.yaml")
c = critical_circle(a, "bishop")  # grid of centres and radii, then Nelder-Mead
print(c.summary())  # Bishop: F = 0.986 ... (ACADS referee 1.00, Slide 0.987)
plot_cross_section(a, c.slices)
```

## Project layout

| Path | Contents |
|---|---|
| `src/slope/` | The package: `soils`, `geometry`, `water`, `loads`, `inputs` (file format and checks), `slices`, `methods/` (`oms`, `bishop`, `spencer`), `search`, `plot` (a first version; step 13 adds the rest of the figures). |
| `examples/` | Example input files |
| `validation/` | Benchmark cases and their published factors of safety |
| `tests/` | pytest tests |
| `docs/` | Theory notes, the project guide and the script that builds it |
| `.github/workflows/` | CI: ruff and pytest on every push |

See [CONTRIBUTING.md](CONTRIBUTING.md) for the checks to run before a pull request.

## License

MIT. See [LICENSE](LICENSE).
