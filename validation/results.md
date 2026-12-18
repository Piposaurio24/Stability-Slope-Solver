# Validation results

Written by `python validation/run_validation.py` from [benchmarks.yaml](benchmarks.yaml) (step 12); rerun it rather than editing this file. The cases and sources are described in [README.md](README.md).

**12 results run: 10 within ±3% of the published value, 2 outside it and explained, 0 unexplained. 3 open.**

Published F: Fredlund & Krahn (1977) give one value per method on a given circle; ACADS gives one referee value for the critical surface, whatever the method. Slide's results are for comparison only.

| Case | Method | Slip surface | Published F | This solver | Difference | Slide | Result |
|---|---|---|---|---|---|---|---|
| `fk77_dry` | Ordinary | given circle | 1.928 | 1.927 | -0.1% | 1.931 | within ±3% |
| `fk77_dry` | Bishop | given circle | 2.080 | 2.076 | -0.2% | 2.079 | within ±3% |
| `fk77_dry` | Spencer | given circle | 2.073 | 2.072 | -0.1% | 2.075 | within ±3% |
| `fk77_ru` | Ordinary | given circle | 1.607 | 1.605 | -0.1% | 1.687 | within ±3% |
| `fk77_ru` | Bishop | given circle | 1.766 | 1.759 | -0.4% | 1.763 | within ±3% |
| `fk77_ru` | Spencer | given circle | 1.761 | 1.757 | -0.2% | 1.760 | within ±3% |
| `fk77_water_table` | Ordinary | given circle | 1.693 | – | – | 1.716 | open ² |
| `fk77_water_table` | Bishop | given circle | 1.834 | – | – | 1.833 | open ² |
| `fk77_water_table` | Spencer | given circle | 1.830 | – | – | 1.831 | open ² |
| `acads_1a` | Ordinary | search | 1.00 | 0.942 | -5.8% | – | explained ¹ |
| `acads_1a` | Bishop | search | 1.00 | 0.986 | -1.4% | 0.987 | within ±3% |
| `acads_1a` | Spencer | search | 1.00 | 0.985 | -1.5% | 0.986 | within ±3% |
| `acads_1c` | Ordinary | search | 1.39 | 1.227 | -11.7% | – | explained ¹ |
| `acads_1c` | Bishop | search | 1.39 | 1.403 | +0.9% | 1.405 | within ±3% |
| `acads_1c` | Spencer | search | 1.39 | 1.372 | -1.3% | 1.375 | within ±3% |

¹ Explained, from `explained` in benchmarks.yaml (the full reasoning is in README.md):

- `acads_1a`, Ordinary: The ordinary method ignores the interslice forces and is known to run low; on Bishop's critical circle it gives 4% less than Bishop. The referee's 1.00 is one value for the critical surface, not an ordinary-method value.
- `acads_1c`, Ordinary: The ordinary method ignores the interslice forces; its error grows with the circle's central angle and with friction, and this deep circle runs 75 degrees of arc, partly through c' = 0 sand. On Bishop's critical circle it gives 11% less than Bishop.

² Open, not run yet:

- `fk77_water_table`: water input not complete: piezometric_line.

## Critical circles

Found by the search (step 11) with its default grid and limits. Lengths in m, as in the ACADS files.

| Case | Method | Centre x | Centre y | Radius | F |
|---|---|---|---|---|---|
| `acads_1a` | Ordinary | 31.95 | 48.06 | 23.14 | 0.942 |
| `acads_1a` | Bishop | 30.13 | 51.88 | 26.88 | 0.986 |
| `acads_1a` | Spencer | 30.13 | 51.88 | 26.88 | 0.985 |
| `acads_1c` | Ordinary | 35.60 | 39.40 | 15.74 | 1.227 |
| `acads_1c` | Bishop | 34.45 | 42.82 | 18.45 | 1.403 |
| `acads_1c` | Spencer | 34.47 | 42.54 | 18.10 | 1.372 |
| `acads_1a` | Slide, Bishop | 29.10 | 55.53 | 30.53 | 0.987 |
| `acads_1c` | Slide, Bishop | 34.12 | 43.25 | 18.78 | 1.405 |

## Slice count

![F against the number of slices](../docs/figures/convergence.png)

The figure is drawn by `python docs/make_figures.py`.

F on a fixed circle as the number of slices grows. On ACADS 1(c) the slicer forces edges at every layer boundary and bend, so a few small counts give more slices than asked for.

**Fredlund & Krahn, dry, given circle**

| Slices | Ordinary | Bishop | Spencer |
|---|---|---|---|
| 4 | 1.9834 | 2.1321 | 2.1271 |
| 5 | 1.9406 | 2.0963 | 2.0907 |
| 6 | 1.9270 | 2.0846 | 2.0788 |
| 8 | 1.9178 | 2.0766 | 2.0706 |
| 10 | 1.9111 | 2.0686 | 2.0625 |
| 12 | 1.9268 | 2.0779 | 2.0734 |
| 15 | 1.9249 | 2.0763 | 2.0717 |
| 20 | 1.9267 | 2.0762 | 2.0721 |
| 25 | 1.9259 | 2.0754 | 2.0712 |
| 30 | 1.9268 | 2.0756 | 2.0716 |
| 40 | 1.9270 | 2.0756 | 2.0716 |
| 50 | 1.9272 | 2.0756 | 2.0717 |
| 60 | 1.9275 | 2.0756 | 2.0718 |
| 80 | 1.9275 | 2.0756 | 2.0718 |
| 100 | 1.9276 | 2.0756 | 2.0718 |
| 150 | 1.9276 | 2.0756 | 2.0718 |
| 200 | 1.9277 | 2.0756 | 2.0718 |

At 30 slices every method is within 0.04% of its value at 200.

**ACADS 1(c)**

| Slices | Ordinary | Bishop | Spencer |
|---|---|---|---|
| 6 | 1.3452 | 1.5229 | 1.4816 |
| 7 | 1.2652 | 1.4200 | 1.3887 |
| 8 | 1.2516 | 1.4020 | 1.3718 |
| 10 | 1.2565 | 1.4061 | 1.3758 |
| 12 | 1.2547 | 1.4042 | 1.3738 |
| 15 | 1.2546 | 1.4035 | 1.3732 |
| 20 | 1.2542 | 1.4032 | 1.3728 |
| 25 | 1.2539 | 1.4028 | 1.3724 |
| 30 | 1.2539 | 1.4027 | 1.3724 |
| 40 | 1.2547 | 1.4028 | 1.3728 |
| 50 | 1.2548 | 1.4029 | 1.3728 |
| 60 | 1.2548 | 1.4028 | 1.3728 |
| 80 | 1.2549 | 1.4028 | 1.3728 |
| 100 | 1.2549 | 1.4028 | 1.3728 |
| 150 | 1.2549 | 1.4028 | 1.3728 |
| 200 | 1.2549 | 1.4028 | 1.3728 |

At 30 slices every method is within 0.08% of its value at 200.
