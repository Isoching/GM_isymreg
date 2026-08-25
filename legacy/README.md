# Legacy visualisation tools

This directory contains optional interactive and browser-based tools retained for compatibility with existing ISYMREG workflows. They are not required by the training, validation, prediction, optimisation, or current offline validation-report pipeline.

The public function names are unchanged:

- `isymreg_population_browser`
- `isymreg_gene_browser`
- `isymreg_compare_error_curves`
- `isymreg_demo`
- `isymreg_draw_trees`
- `isymreg_pareto_report`
- `isymreg_plot_regression_fit`

Add the repository recursively before calling them:

```matlab
repo_root = fileparts(mfilename('fullpath'));
addpath(genpath(repo_root));
```

`isymreg_draw_trees` and `isymreg_pareto_report` generate historical HTML views that depend on browser access and external Google visualisation services. Prefer `isymreg_model_report` for the maintained offline validation report.

`isymreg_plot_regression_fit` is loaded only when `isr.userdata.showgraphs` is enabled. Numerical fitness evaluation remains available without this optional plotting layer.

Computational helpers such as `isymreg_model_filter`, `isymreg_pareto_rank_one`, and `isymreg_regression_error_curve` remain in `core/` so numerical workflows do not depend on this directory.
