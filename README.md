# ISYMREG

[![MATLAB R2021b tests](https://github.com/Isoching/GM_isymreg/actions/workflows/matlab-tests.yml/badge.svg)](https://github.com/Isoching/GM_isymreg/actions/workflows/matlab-tests.yml)

ISYMREG is a MATLAB engine for interpretable multigene symbolic regression. It evolves nonlinear expression trees, fits their linear coefficients with regularised least squares, and selects a final model using validation performance, feasibility, complexity, and deterministic tie-breaks.

This repository contains the reusable symbolic-regression engine, its automated tests, and the six target-specific electrolysis surrogate examples distributed with GM1.0. The repository contains no Aspen or gPROMS model, has no techno-economic-analysis (TEA) dependency, and does not require any external process simulator to run the examples.

**Project author and maintainer:** Yuanjing Zhao. Citation metadata are
provided in `CITATION.cff`, and the scope of this attribution is recorded in
`AUTHORS.md`. Copyright (c) 2026 Yuanjing Zhao for original ISYMREG-specific
contributions.

## Main capabilities

- Multigene symbolic regression with subtree mutation, subtree crossover, multigene crossover, elitism, and tournament selection.
- Validation-locked final model selection followed by a single sealed-test audit.
- Safe abstract-syntax-tree parsing and execution without arbitrary expression evaluation.
- Canonical expression hashing, gene-output caching, and a run-wide deduplicated Hall of Fame.
- Ridge-stabilised linear coefficient fitting and optional sparse gene pruning.
- Constrained NSGA-II environmental selection with explicit feasibility and complexity handling.
- Optional dimensional, monotonicity, conservation, and output-bound constraints.
- Optional island populations, migration, simulated annealing, adaptive operators, and diversity recovery.
- Multi-output shared-gene regression, repeated cross-validation, ensemble prediction, and active learning.
- HTML/CSV/MAT report generation and symbolic/MATLAB export utilities.

## Model form

For a single response, ISYMREG represents the surrogate as

```text
y_hat(x) = theta_0 + theta_1 g_1(x) + ... + theta_M g_M(x)
```

where the nonlinear genes `g_1 ... g_M` are evolved expression trees and the coefficients `theta` are fitted numerically. For multiple responses, the genes are shared and the coefficient vector becomes one matrix column per output.

## Repository layout

| Directory | Purpose |
|---|---|
| `core/` | Evolution engine, model selection, prediction, constraints, refinement, reports, ensembles, and active learning |
| `core/private/` | Internal AST, variation, caching, Hall-of-Fame, and report-rendering implementations |
| `conversion/` | Model conversion to structures, symbolic objects, MATLAB functions, M-files, and HTML equations |
| `fitness/` | Regression fitness adapters and numerical fitting utilities |
| `nodefcn/` | Protected arithmetic, nonlinear, logical, and multivariate expression nodes |
| `rules/` | Optional structural evolution rules |
| `legacy/` | Optional interactive analysis and visualisation utilities retained for compatibility |
| `sample/` | Six compact electrolysis surrogate examples, their datasets, configurations, and batch runner |
| `tests/` | Unit, integration, and end-to-end engine tests |

Generated reports and benchmark outputs are written under `Results/`, which is intentionally excluded from version control.

## Requirements

- MATLAB R2021b or a compatible newer release.
- Symbolic Math Toolbox is optional and is used for symbolic simplification/export.
- Statistics and Machine Learning Toolbox is optional and is used for selected diagnostics.
- Parallel Computing Toolbox is optional and is used for parallel population evaluation.

Core serial symbolic regression does not require the optional toolboxes when their corresponding features are disabled.

## Quick start

From the repository root:

```matlab
addpath(genpath(pwd));

isr = isymreg_run(@(isr) eH2O_PTJ_HTO(isr,'smoke'),42);

model = isymreg_model_to_struct(isr,'selected');
audit = isymreg_get_test_audit(isr,'selected');
disp(model);
disp(audit.metrics);
```

The `smoke` profile uses a deliberately small search budget for installation checks. To exercise all six examples in sequence, run:

```matlab
results = run_all_electrolysis_samples('smoke',42);
```

Use the `production` profile only when its larger computational budget is appropriate.

## GM1.0 electrolysis sample suite

The tracked sample suite restores the six small, target-specific surrogate-modelling cases from GM1.0. Every case uses three inputs and one response. The tabulated partition sizes are deterministic train/validation/sealed-test counts:

| Sample configuration | Inputs | Response | Rows | Train / validation / test |
|---|---|---|---:|---:|
| `eCO2_VTU_FE` | eCO2R gas flow, temperature, cell voltage | Faradaic efficiency | 41 | 29 / 6 / 6 |
| `eCO2_VTU_J` | eCO2R gas flow, temperature, cell voltage | Current density | 41 | 29 / 6 / 6 |
| `eCO2_VTU_SPCE` | eCO2R gas flow, temperature, cell voltage | Single-pass conversion efficiency | 41 | 29 / 6 / 6 |
| `eH2O_PTJ_FE` | WE pressure, temperature, current density | Faradaic efficiency | 16 | 11 / 3 / 2 |
| `eH2O_PTJ_HTO` | WE pressure, temperature, current density | Hydrogen crossover to oxygen (HTO) | 54 | 38 / 8 / 8 |
| `eH2O_PTJ_V` | WE pressure, temperature, current density | Cell voltage | 32 | 22 / 5 / 5 |

These are six response-specific uses of the same ISYMREG symbolic-regression engine, not six different regression algorithms. They provide compact examples of configuration, deterministic splitting, train-only scaling, model fitting, and sealed-test auditing. They are not ISAMO CU/SEC/CAPEX data, and they do not constitute Aspen, gPROMS, or TEA validation.

Run any one configuration directly, or run the complete suite:

```matlab
addpath(genpath(pwd));
isr = isymreg_run(@(isr) eCO2_VTU_FE(isr,'smoke'),42);
results = run_all_electrolysis_samples('smoke',42);
```

## Configuration

`isymreg_defaults` creates the complete configuration structure. A user configuration function receives that structure and returns the modified version:

```matlab
function isr = my_configuration(isr)
    isr.userdata.xtrain = X_train;
    isr.userdata.ytrain = y_train;
    isr.userdata.xval = X_validation;
    isr.userdata.yval = y_validation;
    isr.userdata.xtest = X_test;
    isr.userdata.ytest = y_test;

    isr.nodes.inputs.names = {'x1','x2'};
    isr.nodes.output.name = 'response';
    isr.nodes.functions.name = {'plus','minus','times','pdiv','square'};
    isr.runcontrol.pop_size = 100;
    isr.runcontrol.num_gen = 50;
end
```

Run it with a fixed random seed:

```matlab
isr = isymreg_run(@my_configuration,42);
```

Training, validation, and test arrays must be prepared independently. Scaling parameters should be fitted using training data only.

## Validation and test isolation

During evolution, validation and test responses are not exposed to fitness functions or variation operators. The Hall of Fame preserves feasible candidates across the run. Final selection uses validation RMSE when a valid validation partition exists, with deterministic complexity and provenance tie-breaks. Once selection is locked, the selected model is evaluated on the sealed test partition at most once.

Use the stored audit rather than recomputing test performance during model selection:

```matlab
audit = isymreg_get_test_audit(isr,'selected');
```

## Physical constraints

Physical constraints are optional and disabled by default. The constraint layer supports dimensional consistency, monotonicity, conservation residuals, and response bounds. Constraints are evaluated on training or explicitly supplied probe inputs, not on validation or test responses.

Example output bounds and monotonicity configuration:

```matlab
isr.fitness.physical.enable = true;
isr.fitness.physical.output_bounds.enable = true;
isr.fitness.constraints.output_bounds = [0 1];

rule = struct('input_index',1,'output_index',1, ...
    'direction','increasing','tolerance',1e-8, ...
    'scale',1,'weight',1);
isr.fitness.physical.monotonicity.enable = true;
isr.fitness.physical.monotonicity.constraints = rule;
```

## Reports and prediction

Predict on original-scale inputs when the fitted scaler is stored with the model:

```matlab
prediction = isymreg_predict(isr,new_inputs,'selected',true);
```

Generate a self-contained validation report:

```matlab
report_base = fullfile(pwd,'Results','example_report');
files = isymreg_model_report(isr,'selected',report_base,true);
```

The output directory is generated locally and is not tracked by Git.

## Verification

Run the complete engine test suite from the repository root:

```matlab
addpath(genpath(pwd));
results = runtests('tests');
assertSuccess(results);
```

The suite covers expression parsing and evaluation, tree metrics, protected nodes, deterministic splitting, scaling, regression fitting, model selection, test isolation, constraints, refinement, environmental selection, diversity recovery, multi-output regression, active learning, reports, ensembles, repeated cross-validation, and the six electrolysis sample configurations.

## Release status, provenance, and licensing

This repository is a public development snapshot of the ISYMREG engine. Formal distribution licensing and the associated file-level provenance review remain in preparation. The absence of a root `LICENSE` does not grant permission to redistribute the source under a permissive licence; see `THIRD_PARTY_NOTICES.md` for the current provenance record.

ISYMREG-specific authorship is attributed to Yuanjing Zhao. This attribution
identifies the project author and maintainer; it is not itself a software
licence and does not supersede any applicable third-party rights.

The pre-slim source history is retained in the maintainers' private archive. Application-specific data and generated results are intentionally excluded from this public engine repository.
