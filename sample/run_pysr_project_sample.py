from __future__ import annotations

import argparse
import gc
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import sys
import time
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

os.environ.setdefault("JULIA_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("PYTHONHASHSEED", "0")

PROJECT_ROOT = Path(__file__).resolve().parents[1]
LOCAL_JULIA_DEPOT = PROJECT_ROOT / ".venv-pysr" / "julia_depot"
if LOCAL_JULIA_DEPOT.is_dir():
    os.environ.setdefault("JULIA_DEPOT_PATH", str(LOCAL_JULIA_DEPOT))

import numpy as np
import pandas as pd
from scipy.io import loadmat


PROTOCOL_ID = "isymreg-pysr-fair-v2"
SCHEMA_VERSION = 2
DATASET_ID = "ISYMREG_PROJECT_SAMPLE"
OPERATOR_SET = "+;-;*;square"
SCALER_NAME = "training-max-absolute"
CANONICAL_SEED = 20260814


@dataclass(frozen=True)
class Selection:
    index: int
    equation: str
    equation_sha256: str
    fingerprint_sha256: str
    complexity: float
    training_loss: float
    validation_rmse: float
    validation_model_scale_rmse: float


class EvaluationLoggerSpec:
    def __init__(self, abstract_logger_spec: type, julia_main: Any) -> None:
        self._abstract_logger_spec = abstract_logger_spec
        self._julia_main = julia_main
        self.logger: Any | None = None

    def build(self) -> Any:
        abstract_logger_spec = self._abstract_logger_spec
        julia_main = self._julia_main

        class ConcreteEvaluationLoggerSpec(abstract_logger_spec):
            def __init__(inner_self: Any) -> None:
                inner_self.logger = None

            def create_logger(inner_self: Any) -> Any:
                inner_self.logger = julia_main.ISYMREGEvalLogger(0.0, 0)
                return inner_self.logger

            def write_hparams(inner_self: Any, logger: Any, hparams: dict[str, Any]) -> None:
                return None

            def close(inner_self: Any, logger: Any) -> None:
                return None

            def evaluation_count(inner_self: Any) -> float:
                if inner_self.logger is None:
                    return float("nan")
                return float(inner_self.logger.num_evals)

            def callback_count(inner_self: Any) -> int:
                if inner_self.logger is None:
                    return 0
                return int(inner_self.logger.callback_calls)

        return ConcreteEvaluationLoggerSpec()


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run the fixed-budget PySR side of the ISYMREG-PySR fair CU benchmark."
    )
    parser.add_argument(
        "--sample",
        type=Path,
        default=Path(__file__).with_name("isymreg_project_sample.mat"),
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=PROJECT_ROOT / "Results" / "sample_benchmark" / "fair_budget_v2",
    )
    parser.add_argument("--response", default="CU")
    parser.add_argument("--max-evals", type=int, default=3000)
    parser.add_argument("--population-size", type=int, default=100)
    parser.add_argument("--populations", type=int, default=1)
    parser.add_argument("--ncycles-per-iteration", type=int, default=10)
    parser.add_argument("--maxsize", type=int, default=30)
    parser.add_argument("--maxdepth", type=int, default=4)
    parser.add_argument("--seed", type=int, default=CANONICAL_SEED)
    parser.add_argument("--iteration-ceiling", type=int, default=1_000_000)
    parser.add_argument("--diagnostic-noncanonical", action="store_true")
    return parser.parse_args()


def validate_arguments(arguments: argparse.Namespace) -> None:
    positive_names = (
        "max_evals",
        "population_size",
        "populations",
        "ncycles_per_iteration",
        "maxsize",
        "maxdepth",
        "iteration_ceiling",
    )
    for name in positive_names:
        if int(getattr(arguments, name)) <= 0:
            raise ValueError(f"--{name.replace('_', '-')} must be positive")
    if arguments.population_size < 5:
        raise ValueError("--population-size must be at least 5")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def text_sha256(value: str) -> str:
    return hashlib.sha256(value.encode("utf-8")).hexdigest()


def string_list(value: Any) -> list[str]:
    return [str(item) for item in np.asarray(value, dtype=object).reshape(-1)]


def matlab_indices(value: Any, row_count: int, name: str) -> np.ndarray:
    indices = np.asarray(value, dtype=np.int64).reshape(-1) - 1
    if indices.size == 0 or np.any(indices < 0) or np.any(indices >= row_count):
        raise ValueError(f"Invalid MATLAB indices for the {name} partition")
    if np.unique(indices).size != indices.size:
        raise ValueError(f"Duplicate rows in the {name} partition")
    return indices


def load_development_data(path: Path, response_name: str) -> dict[str, Any]:
    loaded = loadmat(path, simplify_cells=True)
    if "sample" not in loaded or not isinstance(loaded["sample"], dict):
        raise ValueError("The MAT file does not contain the canonical sample structure")
    sample = loaded["sample"]
    required = {
        "schema_version",
        "name",
        "seed",
        "feature_names",
        "feature_values",
        "response_names",
        "response_values",
        "indices",
    }
    missing = sorted(required.difference(sample))
    if missing:
        raise ValueError(f"The canonical sample is missing fields: {', '.join(missing)}")
    feature_names = string_list(sample["feature_names"])
    response_names = string_list(sample["response_names"])
    matching_responses = [name for name in response_names if name.casefold() == response_name.casefold()]
    if len(matching_responses) != 1:
        raise ValueError(f"Unknown response {response_name!r}; available responses: {response_names}")
    response_name = matching_responses[0]
    feature_values = np.asarray(sample["feature_values"], dtype=np.float64)
    response_values = np.asarray(sample["response_values"], dtype=np.float64)
    if feature_values.ndim != 2 or response_values.ndim != 2:
        raise ValueError("Feature and response matrices must both be two-dimensional")
    row_count = feature_values.shape[0]
    if row_count != 3000 or feature_values.shape[1] != 15:
        raise ValueError("The fair protocol requires the canonical 3000-by-15 feature matrix")
    if response_values.shape != (row_count, len(response_names)):
        raise ValueError("The response matrix dimensions do not match the response names")
    indices = sample["indices"]
    if not isinstance(indices, dict):
        raise ValueError("The canonical split indices are missing")
    train_indices = matlab_indices(indices.get("train"), row_count, "train")
    validation_indices = matlab_indices(indices.get("validation"), row_count, "validation")
    test_indices = matlab_indices(indices.get("test"), row_count, "test")
    if not np.array_equal(train_indices, np.arange(0, 1920)):
        raise ValueError("The fair protocol requires canonical training rows 1:1920")
    if not np.array_equal(validation_indices, np.arange(1920, 2400)):
        raise ValueError("The fair protocol requires canonical validation rows 1921:2400")
    if not np.array_equal(test_indices, np.arange(2400, 3000)):
        raise ValueError("The fair protocol requires canonical untouched-test rows 2401:3000")
    response_index = response_names.index(response_name)
    x_train = feature_values[train_indices].copy()
    x_validation = feature_values[validation_indices].copy()
    y_train = response_values[train_indices, response_index].copy()
    y_validation = response_values[validation_indices, response_index].copy()
    if not all(np.all(np.isfinite(array)) for array in (x_train, x_validation, y_train, y_validation)):
        raise ValueError("Training and validation data must be finite")
    metadata = {
        "sample_schema_version": int(sample["schema_version"]),
        "sample_name": str(sample["name"]),
        "sample_seed": int(sample["seed"]),
        "feature_names": feature_names,
        "response_names": response_names,
        "response_name": response_name,
        "response_index": response_index,
        "train_indices_matlab": (train_indices + 1).tolist(),
        "validation_indices_matlab": (validation_indices + 1).tolist(),
        "test_indices_matlab": (test_indices + 1).tolist(),
        "x_train": x_train,
        "x_validation": x_validation,
        "y_train": y_train,
        "y_validation": y_validation,
    }
    del feature_values
    del response_values
    del sample
    del loaded
    gc.collect()
    return metadata


def load_untouched_test_data(
    path: Path,
    expected_sha256: str,
    expected_feature_names: list[str],
    expected_response_names: list[str],
    response_name: str,
) -> tuple[np.ndarray, np.ndarray]:
    if file_sha256(path) != expected_sha256:
        raise RuntimeError("The canonical MAT file changed after model selection was frozen")
    loaded = loadmat(path, simplify_cells=True)
    sample = loaded["sample"]
    feature_names = string_list(sample["feature_names"])
    response_names = string_list(sample["response_names"])
    if feature_names != expected_feature_names or response_names != expected_response_names:
        raise RuntimeError("The canonical MAT schema changed after model selection was frozen")
    feature_values = np.asarray(sample["feature_values"], dtype=np.float64)
    response_values = np.asarray(sample["response_values"], dtype=np.float64)
    test_indices = matlab_indices(sample["indices"]["test"], feature_values.shape[0], "test")
    if not np.array_equal(test_indices, np.arange(2400, 3000)):
        raise RuntimeError("The untouched-test partition changed after model selection was frozen")
    response_index = response_names.index(response_name)
    x_test = feature_values[test_indices].copy()
    y_test = response_values[test_indices, response_index].copy()
    if not np.all(np.isfinite(x_test)) or not np.all(np.isfinite(y_test)):
        raise ValueError("Untouched-test data must be finite")
    return x_test, y_test


def training_max_absolute_scale(values: np.ndarray, axis: int | None = None) -> np.ndarray:
    scale = np.max(np.abs(values), axis=axis)
    scale = np.asarray(scale, dtype=np.float64)
    return np.where(scale <= np.finfo(np.float64).eps, 1.0, scale)


def noncanonical_settings(arguments: argparse.Namespace, response_name: str, sample_seed: int) -> list[str]:
    expected = {
        "response": (response_name, "CU"),
        "sample seed": (sample_seed, CANONICAL_SEED),
        "search seed": (arguments.seed, CANONICAL_SEED),
        "max evaluations": (arguments.max_evals, 3000),
        "population size": (arguments.population_size, 100),
        "populations": (arguments.populations, 1),
        "cycles per iteration": (arguments.ncycles_per_iteration, 10),
        "maximum expression size": (arguments.maxsize, 30),
        "maximum expression depth": (arguments.maxdepth, 4),
        "iteration ceiling": (arguments.iteration_ceiling, 1_000_000),
    }
    return [
        f"{name}={actual!r}, expected {target!r}"
        for name, (actual, target) in expected.items()
        if actual != target
    ]


def regression_metrics(actual: np.ndarray, predicted: np.ndarray) -> dict[str, float]:
    actual = np.asarray(actual, dtype=np.float64).reshape(-1)
    predicted = np.asarray(predicted, dtype=np.float64).reshape(-1)
    if actual.shape != predicted.shape or not np.all(np.isfinite(predicted)):
        raise ValueError("Predictions are non-finite or have the wrong shape")
    residual = actual - predicted
    sse = float(np.sum(residual**2))
    denominator = float(np.sum((actual - np.mean(actual)) ** 2))
    return {
        "rmse": float(np.sqrt(np.mean(residual**2))),
        "mae": float(np.mean(np.abs(residual))),
        "r2": float(1.0 - sse / denominator) if denominator > 0.0 else float("nan"),
    }


def define_evaluation_logger(abstract_logger_spec: type, julia_main: Any) -> Any:
    julia_main.seval(
        """
        using SymbolicRegression
        if !isdefined(Main, :ISYMREGEvalLogger)
            mutable struct ISYMREGEvalLogger <: SymbolicRegression.AbstractSRLogger
                num_evals::Float64
                callback_calls::Int
            end
            function SymbolicRegression.logging_callback!(logger::ISYMREGEvalLogger; state, datasets, ropt, options)
                logger.num_evals = sum(sum, state.num_evals)
                logger.callback_calls += 1
                return nothing
            end
        end
        """
    )
    return EvaluationLoggerSpec(abstract_logger_spec, julia_main).build()


def make_model(
    pysr_regressor: type,
    logger_spec: Any,
    arguments: argparse.Namespace,
    max_evals: int | None,
    population_size: int,
    populations: int,
    seed: int,
    timeout_in_seconds: float | None = None,
) -> Any:
    tournament_size = min(15, population_size)
    topn = min(12, population_size)
    return pysr_regressor(
        model_selection="accuracy",
        binary_operators=["+", "-", "*"],
        unary_operators=["square"],
        niterations=arguments.iteration_ceiling,
        populations=populations,
        population_size=population_size,
        max_evals=max_evals,
        timeout_in_seconds=timeout_in_seconds,
        maxsize=arguments.maxsize,
        maxdepth=arguments.maxdepth,
        ncycles_per_iteration=arguments.ncycles_per_iteration,
        should_optimize_constants=False,
        optimize_probability=0.0,
        weight_optimize=0.0,
        tournament_selection_n=tournament_size,
        topn=topn,
        annealing=False,
        precision=64,
        random_state=seed,
        deterministic=True,
        parallelism="serial",
        progress=False,
        verbosity=0,
        input_stream="devnull",
        temp_equation_file=True,
        delete_tempfiles=True,
        logger_spec=logger_spec,
    )


def run_warmup(
    pysr_regressor: type,
    abstract_logger_spec: type,
    julia_main: Any,
    arguments: argparse.Namespace,
    x_train: np.ndarray,
    y_train: np.ndarray,
    feature_names: list[str],
) -> float:
    warmup_rows = min(64, x_train.shape[0])
    warmup_population_size = 20
    logger_spec = define_evaluation_logger(abstract_logger_spec, julia_main)
    model = make_model(
        pysr_regressor,
        logger_spec,
        arguments,
        max_evals=30,
        population_size=warmup_population_size,
        populations=1,
        seed=arguments.seed - 1,
    )
    started = time.perf_counter()
    model.fit(x_train[:warmup_rows], y_train[:warmup_rows], variable_names=feature_names)
    elapsed = time.perf_counter() - started
    del model
    gc.collect()
    return elapsed


def select_on_validation(
    model: Any,
    x_validation: np.ndarray,
    y_validation_scaled: np.ndarray,
    response_scale: float,
) -> tuple[Selection, int, int]:
    candidates: list[dict[str, Any]] = []
    validation_evaluation_count = 0
    equations = model.equations_
    for index in range(len(equations)):
        row = equations.iloc[index]
        validation_evaluation_count += 1
        try:
            prediction = np.asarray(model.predict(x_validation, index=index), dtype=np.float64).reshape(-1)
        except Exception:
            continue
        if prediction.shape != y_validation_scaled.shape or not np.all(np.isfinite(prediction)):
            continue
        model_scale_rmse = float(np.sqrt(np.mean((y_validation_scaled - prediction) ** 2)))
        complexity = float(row["complexity"])
        training_loss = float(row["loss"])
        equation = str(row["equation"])
        candidates.append(
            {
                "index": index,
                "equation": equation,
                "complexity": complexity,
                "training_loss": training_loss,
                "validation_model_scale_rmse": model_scale_rmse,
                "validation_rmse": model_scale_rmse * response_scale,
            }
        )
    if not candidates:
        raise RuntimeError("PySR produced no finite validation candidate")
    candidates.sort(
        key=lambda candidate: (
            candidate["validation_rmse"],
            candidate["complexity"] if math.isfinite(candidate["complexity"]) else float("inf"),
            candidate["training_loss"] if math.isfinite(candidate["training_loss"]) else float("inf"),
            candidate["equation"],
            candidate["index"],
        )
    )
    selected = candidates[0]
    equation_sha256 = text_sha256(selected["equation"])
    fingerprint_payload = {
        "complexity": selected["complexity"],
        "equation": selected["equation"],
        "equation_sha256": equation_sha256,
        "index": selected["index"],
        "training_loss": selected["training_loss"],
        "validation_rmse": selected["validation_rmse"],
    }
    fingerprint_sha256 = text_sha256(
        json.dumps(fingerprint_payload, sort_keys=True, separators=(",", ":"), allow_nan=False)
    )
    selection = Selection(
        index=selected["index"],
        equation=selected["equation"],
        equation_sha256=equation_sha256,
        fingerprint_sha256=fingerprint_sha256,
        complexity=selected["complexity"],
        training_loss=selected["training_loss"],
        validation_rmse=selected["validation_rmse"],
        validation_model_scale_rmse=selected["validation_model_scale_rmse"],
    )
    return selection, len(equations), validation_evaluation_count


def package_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "unavailable"


def json_compatible(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(key): json_compatible(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_compatible(item) for item in value]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, np.generic):
        return json_compatible(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_artifacts(output: Path, row: dict[str, Any], manifest: dict[str, Any]) -> None:
    output.mkdir(parents=True, exist_ok=True)
    csv_path = output / "pysr_project_sample_results.csv"
    manifest_path = output / "pysr_project_sample_manifest.json"
    pd.DataFrame([row]).to_csv(csv_path, index=False, lineterminator="\n")
    manifest_path.write_text(
        json.dumps(json_compatible(manifest), indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    arguments = parse_arguments()
    validate_arguments(arguments)
    sample_path = arguments.sample.expanduser().resolve()
    output_path = arguments.output.expanduser().resolve()
    if not sample_path.is_file():
        raise FileNotFoundError(f"Canonical MAT sample not found: {sample_path}")
    sample_sha256 = file_sha256(sample_path)
    development = load_development_data(sample_path, arguments.response)
    response_name = development["response_name"]
    deviations = noncanonical_settings(arguments, response_name, development["sample_seed"])
    if deviations and not arguments.diagnostic_noncanonical:
        raise ValueError(
            "Non-canonical settings are not labelled as the fair baseline. "
            "Use the default settings, or add --diagnostic-noncanonical for a diagnostic run: "
            + "; ".join(deviations)
        )
    protocol_id = PROTOCOL_ID if not deviations else f"{PROTOCOL_ID}-diagnostic"
    run_status = "Measured" if not deviations else "Diagnostic"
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
        raise SystemExit(
            "PySR is not installed in this Python environment. Install sample/requirements-pysr.txt first."
        ) from exception

    jl.seval("using SymbolicRegression")
    warmup_seconds = run_warmup(
        PySRRegressor,
        AbstractLoggerSpec,
        jl,
        arguments,
        x_train,
        y_train,
        feature_names,
    )
    search_logger = define_evaluation_logger(AbstractLoggerSpec, jl)
    model = make_model(
        PySRRegressor,
        search_logger,
        arguments,
        max_evals=arguments.max_evals,
        population_size=arguments.population_size,
        populations=arguments.populations,
        seed=arguments.seed,
    )
    search_started = time.perf_counter()
    model.fit(x_train, y_train, variable_names=feature_names)
    search_seconds = time.perf_counter() - search_started
    actual_search_evaluations = float(search_logger.evaluation_count())
    logger_callback_count = int(search_logger.callback_count())
    if not math.isfinite(actual_search_evaluations) or logger_callback_count < 1:
        raise RuntimeError("The PySR evaluation logger did not capture the final search count")

    selection_started = time.perf_counter()
    selection, candidate_count, validation_evaluation_count = select_on_validation(
        model,
        x_validation,
        y_validation,
        response_scale,
    )
    validation_selection_seconds = time.perf_counter() - selection_started
    frozen_selection = Selection(**asdict(selection))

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
    test_started = time.perf_counter()
    test_prediction_scaled = np.asarray(
        model.predict(x_test, index=frozen_selection.index), dtype=np.float64
    ).reshape(-1)
    test_evaluation_count = 1
    test_seconds = time.perf_counter() - test_started
    test_prediction = test_prediction_scaled * response_scale
    metrics = regression_metrics(y_test_raw, test_prediction)
    model_scale_metrics = regression_metrics(y_test_raw / response_scale, test_prediction_scaled)
    runtime_seconds = search_seconds + validation_selection_seconds + test_seconds

    pysr_version = package_version("pysr")
    symbolic_regression_version = str(jl.seval("string(Base.pkgversion(SymbolicRegression))"))
    julia_version = str(jl.seval("string(VERSION)"))
    versions = {
        "pysr": pysr_version,
        "symbolic_regression_jl": symbolic_regression_version,
        "julia": julia_version,
        "juliacall": package_version("juliacall"),
        "python": platform.python_version(),
        "numpy": package_version("numpy"),
        "pandas": package_version("pandas"),
        "scipy": package_version("scipy"),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python_executable": sys.executable,
        "python_base_executable": str(Path(sys.executable).resolve()),
    }
    normalised_rmse = metrics["rmse"] / response_range if response_range > 0.0 else float("nan")
    row = {
        "protocol_id": protocol_id,
        "schema_version": SCHEMA_VERSION,
        "name": f"PySR validation-selected {response_name}",
        "engine": "PySR",
        "status": run_status,
        "dataset": DATASET_ID,
        "response": response_name,
        "partition": "Untouched test",
        "sample_count": int(y_test_raw.size),
        "sample_sha256": sample_sha256,
        "seed": arguments.seed,
        "configured_max_evals": arguments.max_evals,
        "actual_search_evaluations": actual_search_evaluations,
        "population_size": arguments.population_size,
        "populations": arguments.populations,
        "ncycles_per_iteration": arguments.ncycles_per_iteration,
        "max_depth": arguments.maxdepth,
        "maxsize": arguments.maxsize,
        "precision": 64,
        "constant_optimization": False,
        "parallel_mode": "serial",
        "deterministic": True,
        "scaler": SCALER_NAME,
        "train_count": int(x_train.shape[0]),
        "validation_count": len(development["validation_indices_matlab"]),
        "test_count": int(y_test_raw.size),
        "candidate_count": candidate_count,
        "validation_evaluation_count": validation_evaluation_count,
        "test_evaluation_count": test_evaluation_count,
        "warmup_seconds": warmup_seconds,
        "search_seconds": search_seconds,
        "validation_selection_seconds": validation_selection_seconds,
        "test_seconds": test_seconds,
        "runtime_seconds": runtime_seconds,
        "selected_equation_index": frozen_selection.index,
        "selected_equation_index_base": 0,
        "selected_equation_sha256": frozen_selection.equation_sha256,
        "selection_fingerprint_sha256": frozen_selection.fingerprint_sha256,
        "selected_equation": frozen_selection.equation,
        "complexity": frozen_selection.complexity,
        "training_loss": frozen_selection.training_loss,
        "validation_rmse": frozen_selection.validation_rmse,
        "validation_model_scale_rmse": frozen_selection.validation_model_scale_rmse,
        "r2": metrics["r2"],
        "original_rmse": metrics["rmse"],
        "normalised_rmse": normalised_rmse,
        "model_scale_rmse": model_scale_metrics["rmse"],
        "response_range": response_range,
        "original_mae": metrics["mae"],
        "genes": 1,
        "nodes": float("nan"),
        "operator_set": OPERATOR_SET,
        "pysr_version": pysr_version,
        "symbolic_regression_version": symbolic_regression_version,
        "julia_version": julia_version,
        "python_version": versions["python"],
        "platform": versions["platform"],
        "feature_count": len(feature_names),
    }
    manifest = {
        "protocol_id": protocol_id,
        "schema_version": SCHEMA_VERSION,
        "status": run_status,
        "protocol_note": (
            "Comparison against ISYMREG stability intervention v2; "
            "the PySR search configuration is unchanged from fair v1."
        ),
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "engine": "PySR",
        "response": response_name,
        "seed": arguments.seed,
        "sample_sha256": sample_sha256,
        "configured_max_evals": arguments.max_evals,
        "actual_search_evaluations": actual_search_evaluations,
        "test_evaluation_count": test_evaluation_count,
        "selected_equation_sha256": frozen_selection.equation_sha256,
        "dataset": {
            "id": DATASET_ID,
            "name": development["sample_name"],
            "mat_path": str(sample_path),
            "sha256": sample_sha256,
            "schema_version": development["sample_schema_version"],
            "generation_seed": development["sample_seed"],
            "feature_count": len(feature_names),
            "feature_names": feature_names,
            "response_names": response_names,
        },
        "split": {
            "source": "sample.indices in the canonical MAT file",
            "index_base_in_source": 1,
            "train_count": int(x_train.shape[0]),
            "validation_count": len(development["validation_indices_matlab"]),
            "test_count": int(y_test_raw.size),
            "train_first_last": [1, 1920],
            "validation_first_last": [1921, 2400],
            "test_first_last": [2401, 3000],
            "test_isolation": "Reloaded only after validation selection and SHA-256 freeze",
        },
        "scaling": {
            "method": SCALER_NAME,
            "fit_partition": "train only",
            "feature_scale": feature_scale.tolist(),
            "response_scale": response_scale,
        },
        "budget": {
            "unit": "candidate fitness evaluations",
            "configured_max_evals": arguments.max_evals,
            "actual_search_evaluations": actual_search_evaluations,
            "logger_callback_count": logger_callback_count,
            "iteration_ceiling": arguments.iteration_ceiling,
            "warmup_excluded": True,
            "validation_evaluations_excluded": validation_evaluation_count,
            "test_evaluations_excluded": test_evaluation_count,
        },
        "configuration": {
            "population_size": arguments.population_size,
            "populations": arguments.populations,
            "ncycles_per_iteration": arguments.ncycles_per_iteration,
            "maxsize": arguments.maxsize,
            "maxdepth": arguments.maxdepth,
            "precision": 64,
            "parallelism": "serial",
            "deterministic": True,
            "operators": ["+", "-", "*", "square"],
            "constant_optimization": False,
            "annealing": False,
        },
        "timing_seconds": {
            "warmup_excluded": warmup_seconds,
            "search": search_seconds,
            "validation_selection": validation_selection_seconds,
            "test_once": test_seconds,
            "measured_total_excluding_warmup": runtime_seconds,
        },
        "selection": {
            **asdict(frozen_selection),
            "candidate_count": candidate_count,
            "validation_evaluation_count": validation_evaluation_count,
            "tie_break_order": [
                "validation_rmse",
                "complexity",
                "training_loss",
                "equation_text",
                "zero_based_equation_index",
            ],
            "frozen_before_test": True,
        },
        "test_audit": {
            "partition": "Untouched test",
            "evaluation_count": test_evaluation_count,
            "single_prediction_vector_reused_for_all_metrics": True,
        },
        "metrics": {
            "test_original_units": metrics,
            "test_model_scale": model_scale_metrics,
            "normalised_rmse_by_training_response_range": normalised_rmse,
            "training_response_range": response_range,
            "validation_rmse_original_units": frozen_selection.validation_rmse,
        },
        "versions": versions,
        "artifacts": {
            "results_csv": str(output_path / "pysr_project_sample_results.csv"),
            "manifest_json": str(output_path / "pysr_project_sample_manifest.json"),
        },
        "csv_row": row,
    }
    write_artifacts(output_path, row, manifest)
    print(json.dumps(json_compatible({
        "protocol_id": protocol_id,
        "response": response_name,
        "configured_max_evals": arguments.max_evals,
        "actual_search_evaluations": actual_search_evaluations,
        "selected_equation": frozen_selection.equation,
        "selected_equation_sha256": frozen_selection.equation_sha256,
        "test_evaluation_count": test_evaluation_count,
        "test_metrics": metrics,
        "output": str(output_path),
    }), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
