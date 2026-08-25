# Electrolysis surrogate samples

This folder contains the six target-specific sample models distributed with
GM1.0, updated to run through the current ISYMREG engine. They are six
regression tasks, not six symbolic-regression algorithms.

| Sample | Inputs | Response | Rows | Train/validation/test |
|---|---|---|---:|---:|
| `eCO2_VTU_FE` | Gas flow, temperature, cell voltage | Faradaic efficiency | 41 | 29/6/6 |
| `eCO2_VTU_J` | Gas flow, temperature, cell voltage | Current density | 41 | 29/6/6 |
| `eCO2_VTU_SPCE` | Gas flow, temperature, cell voltage | Single-pass conversion | 41 | 29/6/6 |
| `eH2O_PTJ_FE` | Pressure, temperature, current density | Faradaic efficiency | 16 | 11/3/2 |
| `eH2O_PTJ_HTO` | Pressure, temperature, current density | Hydrogen-to-oxygen response | 54 | 38/8/8 |
| `eH2O_PTJ_V` | Pressure, temperature, current density | Cell voltage | 32 | 22/5/5 |

The CSV files under `data/` contain only the four columns required by each
task. Splits use fixed seeds 42--47 and a 70/15/15 ratio. Scaling is fitted on
the training partition only and is then applied unchanged to validation and
test data.

Run one lightweight verification:

```matlab
addpath(genpath(pwd));
isr = isymreg_run(@(isr) eH2O_PTJ_HTO(isr,'smoke'),42);
```

Run all six lightweight verifications:

```matlab
results = run_all_electrolysis_samples('smoke',42);
```

Use profile `production` to recover the archived population, run-count,
timeout, tournament, tree-depth, gene-count and physical-output settings.
These samples have no Aspen, gPROMS or techno-economic-analysis dependency.
