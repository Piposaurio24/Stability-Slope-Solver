# Validation

The benchmark problems this solver is checked against (plan step 2), and the validation results (step 12).

- [benchmarks.yaml](benchmarks.yaml): each case with its `water` block (in the input format, added to the model file for that case), slip surface and published factors of safety, and a short reason for each result allowed outside ±3%.
- [results.md](results.md): the validation table, the critical circles and the slice-count study, written by `python validation/run_validation.py` (about 15 s).
- [../examples/](../examples/): the slope of each case, in the solver's input format (`fredlund_krahn_1977.yaml`, `acads_1a.yaml`, `acads_1c.yaml`), which `slope run` also reads. Each has the model base Slide uses (y = 0 ft for Fredlund & Krahn, y = 20 m for ACADS), so circles through it are rejected as Slide would.

## Benchmark table

| Case | Model | Tests | Water | Slip surface | Reference FS |
|---|---|---|---|---|---|
| `fk77_dry` | Fredlund & Krahn (1977), 2H:1V, 40 ft, one soil | dry, all methods on a given circle | dry | circle (120, 90), R 80 ft | OMS 1.928, Bishop 2.080, Spencer 2.073 |
| `fk77_ru` | same | pore pressure by rᵤ | rᵤ = 0.25 | same | OMS 1.607, Bishop 1.766, Spencer 1.761 |
| `fk77_water_table` | same | pore pressure from a piezometric line | piezometric line, **open** | same | OMS 1.693, Bishop 1.834, Spencer 1.830 |
| `acads_1a` | ACADS 1(a), one soil, SI | the critical-circle search | dry | search | 1.00 (referee) |
| `acads_1c` | ACADS 1(c), three soils, SI | layers, and search across them | dry | search | 1.39 (referee) |

Fredlund & Krahn give a factor of safety per method on one fixed circle, so those cases test the solvers directly (steps 7–10) before the search exists. The ACADS cases give a single referee value for the critical surface, so they test the search (step 11). Slide's critical circles for them are in `benchmarks.yaml` and work as fixed-circle checks before then.

## Results (step 12)

12 of the 15 case–method results can be run today. **10 are within ±3% of the published value, and Bishop and Spencer are within 1.5% everywhere.** The other 2 are the ordinary method on the ACADS searches, explained below. The water-table case is open until its piezometric line is digitized. The full table is in [results.md](results.md); `tests/test_validation.py` fails if any result leaves ±3% without an explanation in benchmarks.yaml.

| Case | Ordinary | Bishop | Spencer |
|---|---|---|---|
| `fk77_dry` (given circle) | −0.1% | −0.2% | −0.1% |
| `fk77_ru` (given circle) | −0.1% | −0.4% | −0.2% |
| `fk77_water_table` | open | open | open |
| `acads_1a` (search, referee 1.00) | −5.8%, explained | −1.4% | −1.5% |
| `acads_1c` (search, referee 1.39) | −11.7%, explained | +0.9% | −1.3% |

Against Slide on the same problems, Bishop and Spencer agree within 0.4% throughout.

### Why the outliers are where they are

The plan names three possible causes for an outlier: slice count, search limits and method assumptions. Here it is the third.

- **Not the slice count.** On Fredlund & Krahn's circle and on ACADS 1(c)'s critical circle, every method at the default 30 slices is within 0.1% of its value at 200 ([results.md](results.md#slice-count), [figure](../docs/figures/convergence.png)). Below about 12 slices the answer moves, by up to 3% on Fredlund & Krahn and 9% on the layered 1(c), which is why 30 is the default.
- **Not the search.** Bishop's and Spencer's critical circles land next to Slide's (centres within 1 m on 1(c), within 4 m on the flat 1(a) minimum) with F within 0.3% of Slide's. On Slide's own circles the solver gives Slide's values to 0.1% (step 8). Each method also searches for its own minimum, so the ordinary method's low F is not a circle the other methods missed: Bishop on the ordinary method's critical circle gives 0.996 (1(a)) and 1.434 (1(c)), above Bishop's minimum.
- **The method's assumption.** The ordinary method sets the interslice forces to zero, which leaves each slice out of force equilibrium. It is known to run low, by more on deep circles that sweep a wide arc and in frictional soil, where the interslice forces it ignores carry more of the normal stress (Whitman & Bailey 1967; Duncan, Wright & Brandon 2014, ch. 6). On one circle the gap is easy to measure. On Bishop's critical circle the ordinary method gives 4% less than Bishop on 1(a), a 49° arc in one soil, and 11% less on 1(c), a 75° arc partly through the c′ = 0, φ′ = 38° sand. Its own minimum is a little lower again: 5.8% and 11.7% below the referee.
- **The referee's value is not an ordinary-method value.** ACADS gives one F for the critical surface (1.00 and 1.39), which Bishop and Spencer match. Nothing in these sources gives an ordinary-method answer to compare with. On Fredlund & Krahn's circle, where an ordinary-method value is published, the solver matches it to 0.1%.

So the ordinary-method results are reported as they are, not tuned: the method is meant to be conservative, and the size of the gap is what the textbooks lead one to expect.

## Open items

- **Fredlund & Krahn water table.** Neither verification manual prints the piezometric line's coordinates. Digitize them from the original paper (doi:10.1139/t77-045), then fill in `piezometric_line`.

## Settled

- **Very steep slopes** (found in step 10, decided in step 11). Above about 60° Taylor's critical toe circle runs on under the ground in front of the toe, and the solver, which takes the whole mass between the circle's two ground crossings, gives a lowest F 2.5% (75°) to 11% (vertical cut) higher than Taylor's. None of the benchmarks is that steep, and Slide treats a circle the same way, so this stays a known limitation of version 1 rather than adding an exit point at the toe. See [docs/theory.md](../docs/theory.md), step 10.

- **Ordinary method under pore pressure** (step 7). For `fk77_ru`, Fredlund & Krahn's 1.607 and Slide's 1.687 differ by 5% because they compute N′ differently: N′ = W cos α − u l gives 1.605, N′ = (W − u b) cos α gives 1.684. The solver offers both and defaults to the first, Fredlund & Krahn's, which is the reference value. See [docs/theory.md](../docs/theory.md).

## Candidates not used yet

- Fredlund & Krahn (1977) with a weak layer (Slide #22). Its references disagree on where the weak layer is, and the critical surface is composite, not circular.
- ACADS 1(b) (tension crack), 1(d) (seismic) and 3(a) (weak layer and water table): these need features outside version 1.
- Duncan, Wright & Brandon worked examples: these give slice-by-slice tables, so use them to check the step 1 derivation and the step 7 hand calculation rather than as validation cases.
