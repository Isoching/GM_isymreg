from __future__ import annotations

import argparse
import gc
import json
import math
import platform
import sys
import time
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
from typing import Any

from run_pysr_project_sample import (
    DATASET_ID,
    OPERATOR_SET,
    PROJECT_ROOT,
    SCALER_NAME,
    Selection,
    define_evaluation_logger,
    file_sha256,
    json_compatible,
    load_development_data,
    load_untouched_test_data,
    make_model,
    package_version,
    regression_metrics,
    run_warmup,
    select_on_validation,
    training_max_absolute_scale,
)

import numpy as np
import pandas as pd


PROTOCOL_ID = "isymreg-pysr-wallclock-v1"
SCHEMA_VERSION = 1
CANONICAL_SEEDS = tuple(range(20260814, 20260819))
CANONICAL_WALL_TIME_SECONDS = 60.0


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the five-seed equal-wall-clock PySR benchmark."
    )
    parser.add_argument(
        "--sample",
        type=Path,
        default=Path(__file__).with_name("isymreg_project_sample.mat"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "Results" / "sample_benchmark",
    )
    parser.add_argument("--response", default="CU")
    parser.add_argument("--wall-time-seconds", type=float, default=CANONICAL_WALL_TIME_SECONDS)
    parser.add_argument("--seeds", default=",".join(str(seed) for seed in CANONICAL_SEEDS))
    parser.add_argument("--diagnostic-noncanonical", action="store_true")
    return parser.parse_args()


def parse_seeds(value: str) -> tuple[int, ...]:
    try:
        seeds = tuple(int(item.strip()) for item in value.split(",") if item.strip())
    except ValueError as exception:
        raise ValueError("--seeds must be a comma-separated list of integers") from exception
    if not seeds or len(set(seeds)) != len(seeds):
        raise ValueError("--seeds must contain distinct integer values")
    return seeds


def protocol_deviations(
    arguments: argparse.Namespace,
    response_name: str,
    sample_seed: int,
    seeds: tuple[int, ...],
) -> list[str]:
    deviations = []
    if response_name != "CU":
        deviations.append(f"response={response_name!r}, expected 'CU'")
    if sample_seed != CANONICAL_SEEDS[0]:
        deviations.append(
            f"sample seed={sample_seed}, expected {CANONICAL_SEEDS[0]}"
        )
    if seeds != CANONICAL_SEEDS:
        deviations.append(f"seeds={seeds!r}, expected {CANONICAL_SEEDS!r}")
    if arguments.wall_time_seconds != CANONICAL_WALL_TIME_SECONDS:
        deviations.append(
            f"wall time={arguments.wall_time_seconds!r}, expected {CANONICAL_WALL_TIME_SECONDS!r}"
        )
    return deviations


def model_arguments(seed: int) -> SimpleNamespace:
    return SimpleNamespace(
        iteration_ceiling=1_000_000,
        maxsize=30,
        maxdepth=4,
        ncycles_per_iteration=10,
        seed=seed,
    )


def version_record(julia_main: Any) -> dict[str, str]:
    return {
        "pysr": package_version("pysr"),
        "symbolic_regression_jl": str(
            julia_main.seval("string(Base.pkgversion(SymbolicRegression))")
        ),
        "julia": str(julia_main.seval("string(VERSION)")),
        "juliacall": package_version("juliacall"),
        "python": platform.python_version(),
        "numpy": package_version("numpy"),
        "pandas": package_version("pandas"),
        "scipy": package_version("scipy"),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python_executable": sys.executable,
    }


def train_and_freeze(
    pysr_regressor: type,
    abstract_logger_spec: type,
    julia_main: Any,
    seed: int,
    wall_time_seconds: float,
    x_train: np.ndarray,
    y_train: np.ndarray,
    x_validation: np.ndarray,
    y_validation: np.ndarray,
    response_scale: float,
    feature_names: list[str],
) -> dict[str, Any]:
    arguments = model_arguments(seed)
    logger_spec = define_evaluation_logger(abstract_logger_spec, julia_main)
    model = make_model(
        pysr_regressor,
        logger_spec,
        arguments,
        max_evals=None,
        population_size=100,
        populations=1,
        seed=seed,
        timeout_in_seconds=wall_time_seconds,
    )
    search_started = time.perf_counter()
    model.fit(x_train, y_train, variable_names=feature_names)
    search_seconds = time.perf_counter() - search_started
    actual_evaluations = float(logger_spec.evaluation_count())
    callback_count = int(logger_spec.callback_count())
    if not math.isfinite(actual_evaluations) or callback_count < 1:
        raise RuntimeError("The PySR evaluation logger did not capture the wall-clock run")
    selection_started = time.perf_counter()
    selection, candidate_count, validation_evaluation_count = select_on_validation(
        model,
        x_validation,
        y_validation,
        response_scale,
    )
    selection_seconds = time.perf_counter() - selection_started
    return {
        "model": model,
        "selection": Selection(**asdict(selection)),
        "seed": seed,
        "search_seconds": search_seconds,
        "actual_search_evaluations": actual_evaluations,
        "logger_callback_count": callback_count,
        "candidate_count": candidate_count,
        "validation_evaluation_count": validation_evaluation_count,
        "validation_selection_seconds": selection_seconds,
    }


def test_frozen_run(
    frozen: dict[str, Any],
    x_test: np.ndarray,
    y_test_raw: np.ndarray,
    response_scale: float,
    response_range: float,
) -> dict[str, Any]:
    selection = frozen["selection"]
    test_started = time.perf_counter()
    prediction_scaled = np.asarray(
        frozen["model"].predict(x_test, index=selection.index),
        dtype=np.float64,
    ).reshape(-1)
    test_seconds = time.perf_counter() - test_started
    prediction = prediction_scaled * response_scale
    metrics = regression_metrics(y_test_raw, prediction)
    model_scale_metrics = regression_metrics(
        y_test_raw / response_scale,
        prediction_scaled,
    )
    normalised_rmse = (
        metrics["rmse"] / response_range if response_range > 0.0 else float("nan")
    )
    return {
        "test_evaluation_count": 1,
        "test_seconds": test_seconds,
        "r2": metrics["r2"],
        "original_rmse": metrics["rmse"],
        "original_mae": metrics["mae"],
        "normalised_rmse": normalised_rmse,
        "model_scale_rmse": model_scale_metrics["rmse"],
    }


def aggregate_rows(rows: list[dict[str, Any]]) -> dict[str, Any]:
    metrics = (
        "actual_search_evaluations",
        "search_seconds",
        "validation_rmse",
        "r2",
        "original_rmse",
        "original_mae",
        "normalised_rmse",
        "complexity",
    )
    aggregate: dict[str, Any] = {"run_count": len(rows)}
    for name in metrics:
        values = np.asarray([float(row[name]) for row in rows], dtype=np.float64)
        aggregate[name] = {
            "median": float(np.median(values)),
            "q1": float(np.quantile(values, 0.25)),
            "q3": float(np.quantile(values, 0.75)),
            "minimum": float(np.min(values)),
            "maximum": float(np.max(values)),
        }
    return aggregate


def main() -> None:
    arguments = parse_arguments()
    if not math.isfinite(arguments.wall_time_seconds) or arguments.wall_time_seconds <= 0.0:
        raise ValueError("--wall-time-seconds must be finite and positive")
    seeds = parse_seeds(arguments.seeds)
    sample_path = arguments.sample.expanduser().resolve()
    output_path = arguments.output.expanduser().resolve()
    sample_sha256 = file_sha256(sample_path)
    development = load_development_data(sample_path, arguments.response)
    response_name = development["response_name"]
    deviations = protocol_deviations(
        arguments,
        response_name,
        development["sample_seed"],
        seeds,
    )
    if deviations and not arguments.diagnostic_noncanonical:
        raise ValueError(
            "Non-canonical settings cannot be labelled as the wall-clock baseline. "
            "Use the canonical defaults or add --diagnostic-noncanonical: "
            + "; ".join(deviations)
        )
    protocol_id = PROTOCOL_ID if not deviations else f"{PROTOCOL_ID}-diagnostic"
    status = "Measured" if not deviations else "Diagnostic"
    feature_names = development["feature_names"]
    response_names = development["response_names"]
    x_train_raw = development.pop("x_train")
    x_validation_raw = development.pop("x_validation")
    y_train_raw = development.pop("y_train")
    y_validation_raw = development.pop("y_validation")
    feature_scale = training_max_absolute_scale(x_train_raw, axis=0)
    response_scale = float(training_max_absolute_scale(y_train_raw))
    x_train = x_train_raw / feature_scale
    x_validation = x_validation_raw / feature_scale
    y_train = y_train_raw / response_scale
    y_validation = y_validation_raw / response_scale
    response_range = float(np.max(y_train_raw) - np.min(y_train_raw))
    del x_train_raw
    del x_validation_raw
    del y_validation_raw
    gc.collect()

    try:
        from pysr import AbstractLoggerSpec, PySRRegressor
        from juliacall import Main as jl
    except ImportError as exception:
        raise SystemExit("Run this benchmark with the installed .venv-pysr environment") from exception

    jl.seval("using SymbolicRegression")
    warmup_arguments = model_arguments(seeds[0])
    warmup_seconds = run_warmup(
        PySRRegressor,
        AbstractLoggerSpec,
        jl,
        warmup_arguments,
        x_train,
        y_train,
        feature_names,
    )
    frozen_runs = []
    for position, seed in enumerate(seeds, start=1):
        frozen = train_and_freeze(
            PySRRegressor,
            AbstractLoggerSpec,
            jl,
            seed,
            arguments.wall_time_seconds,
            x_train,
            y_train,
            x_validation,
            y_validation,
            response_scale,
            feature_names,
        )
        frozen_runs.append(frozen)
        print(
            f"PySR wall-clock search {position}/{len(seeds)} seed={seed} "
            f"evaluations={frozen['actual_search_evaluations']:.0f} "
            f"seconds={frozen['search_seconds']:.3f}",
            flush=True,
        )

    del x_validation
    del y_validation
    gc.collect()
    x_test_raw, y_test_raw = load_untouched_test_data(
        sample_path,
        sample_sha256,
        feature_names,
        response_names,
        response_name,
    )
    x_test = x_test_raw / feature_scale
    versions = version_record(jl)
    rows = []
    for frozen in frozen_runs:
        test_result = test_frozen_run(
            frozen,
            x_test,
            y_test_raw,
            response_scale,
            response_range,
        )
        selection = frozen["selection"]
        row = {
            "protocol_id": protocol_id,
            "schema_version": SCHEMA_VERSION,
            "engine": "PySR",
            "status": status,
            "dataset": DATASET_ID,
            "response": response_name,
            "partition": "Untouched test",
            "sample_count": int(y_test_raw.size),
            "sample_sha256": sample_sha256,
            "seed": frozen["seed"],
            "wall_time_seconds": arguments.wall_time_seconds,
            "actual_search_evaluations": frozen["actual_search_evaluations"],
            "population_size": 100,
            "populations": 1,
            "ncycles_per_iteration": 10,
            "max_depth": 4,
            "maxsize": 30,
            "precision": 64,
            "constant_optimization": False,
            "parallel_mode": "serial",
            "deterministic_search_settings": True,
            "wall_clock_reproducible": False,
            "scaler": SCALER_NAME,
            "train_count": int(x_train.shape[0]),
            "validation_count": len(development["validation_indices_matlab"]),
            "test_count": int(y_test_raw.size),
            "candidate_count": frozen["candidate_count"],
            "validation_evaluation_count": frozen["validation_evaluation_count"],
            "test_evaluation_count": test_result["test_evaluation_count"],
            "warmup_seconds": warmup_seconds,
            "search_seconds": frozen["search_seconds"],
            "validation_selection_seconds": frozen["validation_selection_seconds"],
            "test_seconds": test_result["test_seconds"],
            "runtime_seconds": frozen["search_seconds"]
            + frozen["validation_selection_seconds"]
            + test_result["test_seconds"],
            "selected_equation_index": selection.index,
            "selected_equation_index_base": 0,
            "selected_equation_sha256": selection.equation_sha256,
            "selection_fingerprint_sha256": selection.fingerprint_sha256,
            "selected_equation": selection.equation,
            "complexity": selection.complexity,
            "training_loss": selection.training_loss,
            "validation_rmse": selection.validation_rmse,
            "validation_model_scale_rmse": selection.validation_model_scale_rmse,
            "r2": test_result["r2"],
            "original_rmse": test_result["original_rmse"],
            "normalised_rmse": test_result["normalised_rmse"],
            "model_scale_rmse": test_result["model_scale_rmse"],
            "response_range": response_range,
            "original_mae": test_result["original_mae"],
            "genes": 1,
            "nodes": float("nan"),
            "operator_set": OPERATOR_SET,
            "pysr_version": versions["pysr"],
            "symbolic_regression_version": versions["symbolic_regression_jl"],
            "julia_version": versions["julia"],
            "python_version": versions["python"],
            "platform": versions["platform"],
            "feature_count": len(feature_names),
        }
        rows.append(row)

    aggregate = aggregate_rows(rows)
    manifest = {
        "protocol_id": protocol_id,
        "schema_version": SCHEMA_VERSION,
        "status": status,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "engine": "PySR",
        "response": response_name,
        "seeds": list(seeds),
        "wall_time_seconds_per_seed": arguments.wall_time_seconds,
        "sample_sha256": sample_sha256,
        "test_policy": {
            "all_selections_frozen_before_test": True,
            "test_evaluations_per_seed": 1,
            "seed_selection_on_test": False,
        },
        "configuration": {
            "population_size": 100,
            "populations": 1,
            "ncycles_per_iteration": 10,
            "maxsize": 30,
            "maxdepth": 4,
            "precision": 64,
            "parallelism": "serial",
            "operators": ["+", "-", "*", "square"],
            "constant_optimization": False,
            "annealing": False,
        },
        "warmup_seconds_excluded": warmup_seconds,
        "aggregate": aggregate,
        "versions": versions,
        "runs": rows,
    }
    output_path.mkdir(parents=True, exist_ok=True)
    csv_path = output_path / "pysr_project_sample_wallclock_runs.csv"
    manifest_path = output_path / "pysr_project_sample_wallclock_manifest.json"
    pd.DataFrame(rows).to_csv(csv_path, index=False, lineterminator="\n")
    manifest_path.write_text(
        json.dumps(json_compatible(manifest), indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(
        json.dumps(
            json_compatible(
                {
                    "protocol_id": protocol_id,
                    "run_count": len(rows),
                    "median_test_rmse": aggregate["original_rmse"]["median"],
                    "median_test_r2": aggregate["r2"]["median"],
                    "median_search_evaluations": aggregate["actual_search_evaluations"]["median"],
                    "output": str(output_path),
                }
            ),
            indent=2,
            sort_keys=True,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
