# Examples

Input files for `slope run`, in the format described in the main [README](../README.md#input-format) and in [src/slope/inputs.py](../src/slope/inputs.py). Each can be run as it is:

```bash
slope run examples/acads_1c.yaml
```

[demo.ipynb](demo.ipynb) is a tour of the solver in a notebook: a slope, one circle by the three methods, the critical circle search and its F map, the effect of pore water, and the validation table. Open it in Jupyter (`pip install jupyter`) from the repository, or read it on GitHub with its outputs.

## The benchmark inputs

The slopes the solver is validated against ([validation/](../validation/)). Running them reproduces the validation table.

| File | Slope | Command | Published F |
|---|---|---|---|
| `fredlund_krahn_1977.yaml` | Fredlund & Krahn (1977): 2H:1V, 40 ft, one soil, dry | `slope run examples/fredlund_krahn_1977.yaml --circle 120 90 80` | ordinary 1.928, Bishop 2.080, Spencer 2.073 |
| `fredlund_krahn_1977_ru.yaml` | the same slope with rᵤ = 0.25 | `slope run examples/fredlund_krahn_1977_ru.yaml --circle 120 90 80` | 1.607, 1.766, 1.761 |
| `acads_1a.yaml` | ACADS 1(a): homogeneous slope, SI units | `slope run examples/acads_1a.yaml` | 1.00 (referee, critical circle) |
| `acads_1c.yaml` | ACADS 1(c): the same slope in three soils, SI units | `slope run examples/acads_1c.yaml` | 1.39 (referee, critical circle) |

Fredlund & Krahn give a factor of safety for one circle, so their cases take `--circle` (ft). ACADS give one for the critical circle, which `slope run` finds by searching. For an SI file, `--circle` and the table use metres.

The Fredlund & Krahn case with a water table is not here yet: its piezometric line is still to be digitized from the paper.

## Other examples

| File | What it shows | Critical F: ordinary, Bishop, Spencer |
|---|---|---|
| `homogeneous_dry.yaml` | the simplest input: one soil, no water | 1.565, 1.660, 1.656 |
| `two_layer.json` | two soils, in JSON | 1.359, 1.434, 1.432 |
| `water_and_surcharge.yaml` | a water table and a strip load behind the crest | 1.098, 1.309, 1.310 |

These have no published answer; the values are this solver's, from a search with 30 slices.
