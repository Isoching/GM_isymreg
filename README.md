# ISYMREG

[![MATLAB R2021b tests](https://github.com/Isoching/GM_isymreg/actions/workflows/matlab-tests.yml/badge.svg)](https://github.com/Isoching/GM_isymreg/actions/workflows/matlab-tests.yml)

ISYMREG is a MATLAB engine for interpretable multigene symbolic regression. It evolves nonlinear expression trees, fits their linear coefficients with regularised least squares, and selects a final model using validation performance, feasibility, complexity, and deterministic tie-breaks.

This repository contains the reusable symbolic-regression engine, its automated tests, and a deterministic synthetic benchmark. Process-specific Aspen models, techno-economic calculations, green-methanol datasets, and previously generated reports are maintained outside the engine repository.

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
| `sample/` | Deterministic synthetic project benchmark and optional PySR/stability runners |
| `tests/` | Unit, integration, and end-to-end engine tests |

Generated reports and benchmark outputs are written under `Results/`, which is intentionally excluded from version control.

## Requirements

- MATLAB R2021b or a compatible newer release.
- Symbolic Math Toolbox is optional and is used for symbolic simplification/export.
- Statistics and Machine Learning Toolbox is optional and is used for selected diagnostics.
- Parallel Computing Toolbox is optional and is used for parallel population evaluation.

Core serial symbolic regression does not require the optional toolboxes when their corresponding features are disabled.

The PySR comparison is an optional benchmark, not a dependency of the ISYMREG engine. Its pinned Python dependency is recorded in `sample/requirements-pysr.txt`.

## Quick start

From the repository root:

```matlab
addpath(genpath(pwd));

configuration = @(isr) isymreg_project_sample_config(isr,'CU','test');
isr = isymreg_run(configuration,20260814);

model = isymreg_model_to_struct(isr,'selected');
audit = isymreg_get_test_audit(isr,'selected');
disp(model);
disp(audit.metrics);
```

The `test` profile uses a deliberately small search budget for installation checks. Use `quick`, `benchmark`, or `fair_budget` only when the corresponding computational cost is appropriate.

## Canonical synthetic benchmark

The tracked benchmark fixture is `sample/isymreg_project_sample.mat`. It contains 3,000 deterministic synthetic cases generated from a scrambled Sobol design:

- 1,920 training cases;
- 480 validation cases;
- 600 sealed test cases;
- eight decision variables and seven derived features;
- three responses labelled CU, SEC, and CAPEX proxy.

The benchmark is a synthetic regression fixture. It is not a set of raw gPROMS simulations and must not be presented as physical-model validation data.

Regenerate the fixture and sampling audit with:

```matlab
addpath(genpath(pwd));
isymreg_generate_project_sample(fullfile(pwd,'sample'));
isymreg_generate_figure_2(fullfile(pwd,'Results','sample_benchmark'));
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

## Optional benchmarks

The scripts in `sample/` support:

- a fixed-budget ISYMREG project-sample run;
- an optional comparison with PySR;
- paired wall-clock sensitivity runs;
- training-only stability and diversity-recovery experiments.

These experiments are not required to use the engine. Generated benchmark results must be interpreted for their exact dataset, seed, operator set, and computational budget; they do not establish universal superiority over another symbolic-regression method.

## Verification

Run the complete engine test suite from the repository root:

```matlab
addpath(genpath(pwd));
results = runtests('tests');
assertSuccess(results);
```

The suite covers expression parsing and evaluation, tree metrics, protected nodes, deterministic splitting, scaling, regression fitting, model selection, test isolation, constraints, refinement, environmental selection, diversity recovery, multi-output regression, active learning, reports, ensembles, repeated cross-validation, and the canonical synthetic benchmark.

## Release status, provenance, and licensing

This repository is a public development snapshot of the ISYMREG engine. Formal distribution licensing and the associated file-level provenance review remain in preparation. The absence of a root `LICENSE` does not grant permission to redistribute the source under a permissive licence; see `THIRD_PARTY_NOTICES.md` for the current provenance record.

The pre-slim source history is retained in the maintainers' private archive. Application-specific data and generated results are intentionally excluded from this public engine repository.
