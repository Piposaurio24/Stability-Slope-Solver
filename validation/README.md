# Validation

The benchmark problems this solver is checked against (plan step 2), and later the validation results (step 12).

- [benchmarks.yaml](benchmarks.yaml): each case with its pore-pressure condition, slip surface and published factors of safety. Step 12 reads this file.
- [cases/](cases/): the slope of each case, in the solver's input format.

## Benchmark table

| Case | Model | Tests | Water | Slip surface | Reference FS |
|---|---|---|---|---|---|
| `fk77_dry` | Fredlund & Krahn (1977), 2H:1V, 40 ft, one soil | dry, all methods on a given circle | dry | circle (120, 90), R 80 ft | OMS 1.928, Bishop 2.080, Spencer 2.073 |
| `fk77_ru` | same | pore pressure by rᵤ | rᵤ = 0.25 | same | OMS 1.607, Bishop 1.766, Spencer 1.761 |
| `fk77_water_table` | same | pore pressure from a piezometric line | piezometric line, **open** | same | OMS 1.693, Bishop 1.834, Spencer 1.830 |
| `acads_1a` | ACADS 1(a), one soil, SI | the critical-circle search | dry | search | 1.00 (referee) |
| `acads_1c` | ACADS 1(c), three soils, SI | layers, and search across them | dry | search | 1.39 (referee) |

Fredlund & Krahn give a factor of safety per method on one fixed circle, so those cases test the solvers directly (steps 7–10) before the search exists. The ACADS cases give a single referee value for the critical surface, so they test the search (step 11). Slide's critical circles for them are in `benchmarks.yaml` and work as fixed-circle checks before then.

## Open items

- **Fredlund & Krahn water table.** Neither verification manual prints the piezometric line's coordinates. Digitize them from the original paper (doi:10.1139/t77-045), then fill in `piezometric_line`.
- **Model base.** Slide bounds each model below (y = 0 ft for Fredlund & Krahn, y = 20 m for ACADS). The input format has no base yet; step 6 needs one to reject circles that pass through it.
- **Unit weight of water.** The SI cases with water will assume γw = 9.81 kN/m³, which is 62.45 pcf, not the 62.4 pcf in docs/theory.md. Take γw from the file's unit system (step 5).
- **Ordinary method under pore pressure.** For `fk77_ru`, Fredlund & Krahn's 1.607 and Slide's 1.687 differ by 5%, likely because they compute N′ differently. Step 7 can confirm this by running both forms.

## Candidates not used yet

- Fredlund & Krahn (1977) with a weak layer (Slide #22). Its references disagree on where the weak layer is, and the critical surface is composite, not circular.
- ACADS 1(b) (tension crack), 1(d) (seismic) and 3(a) (weak layer and water table): these need features outside version 1.
- Duncan, Wright & Brandon worked examples: these give slice-by-slice tables, so use them to check the step 1 derivation and the step 7 hand calculation rather than as validation cases.
