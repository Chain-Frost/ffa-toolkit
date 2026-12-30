"""Matched independent checks of actual exposure and shared-rating CLI reports."""

import json
import os
import platform
from collections.abc import Callable
from dataclasses import asdict, dataclass
from hashlib import sha1, sha256
from math import erfc, exp, fsum, isfinite, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist
from typing import cast

import numpy as np
import pytest
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq

from ffa_methods import __version__
from ffa_methods.cli import main

EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
NORMAL = NormalDist()
P = 0.9
MASS = 0.8
LOG10 = log(10)
Scalar = Callable[[float], float]
Json = dict[str, object]
RATING_SCENARIOS = ((0.35, (-0.35, -0.35, 0.1)), (0.65, (0.45, 0.45, -0.3)))


def _sf(x: float) -> float:
    return erfc(x / sqrt(2)) / 2


@dataclass(frozen=True)
class Case:
    name: str
    source_file: str
    settings_file: str
    source_blob: str
    settings_blob: str
    snapshot: str
    reference: float
    sigma: float
    prior_mean: float
    prior_sd: float
    query: float
    draws: int
    minimum_ess: int
    maximum_weight: float

    @property
    def log_flows(self) -> tuple[float, ...]:
        values = (
            (13, 8, 6, 3, 15)
            if self.name == "exposure"
            else (1.2214027581601699, 2.225540928492468, 0.9048374180359595)
        )
        return tuple(log(q / self.reference) for q in values)

    def likelihood(self, mu: float) -> float:
        # Omit only common normalization and observed-discharge Jacobians.
        ys = self.log_flows
        if self.name == "exposure":
            return exp(-0.5 * fsum((y - mu) ** 2 for y in ys)) * _sf(mu) ** 5
        return fsum(
            weight * exp(-0.5 * fsum(((y - e - mu) / self.sigma) ** 2 for y, e in zip(ys, errors, strict=True)))
            for weight, errors in RATING_SCENARIOS
        )

    def q(self, mu: float) -> float:
        return self.reference * exp(mu + self.sigma * NORMAL.inv_cdf(P))

    def aep(self, mu: float, q: float) -> float:
        return _sf((log(q / self.reference) - mu) / self.sigma)

    def period(self, mu: float) -> float:
        return 1 / self.aep(mu, self.query)


CASES = (
    Case(
        "exposure",
        "classified-exposure.json",
        "classified-exposure-settings.json",
        "955d0266db8324198210153da2a4dd09e3fdf0f1",
        "6544636c178f49acc55525f3030b3bc58dc61e20",
        "source-exposure.json",
        10.0,
        1.0,
        0.0,
        1.0,
        10.0,
        1600,
        100,
        0.01,
    ),
    Case(
        "rating",
        "bayesian-shared-rating-ams.csv",
        "bayesian-shared-rating-settings.json",
        "a3cea6983544866c8e48172a503ffbe72192217d",
        "8f1de8b331c3724a5b474b808b490747f7c1ee17",
        "source-ams.csv",
        1.0,
        exp(-0.5108256237659907),
        0.1,
        0.8,
        2.0,
        4000,
        1000,
        0.002,
    ),
)


@dataclass(frozen=True)
class Metric:
    value: float
    influence: float | None
    probability: float | None = None

    def tolerance(self, draws: int) -> float:
        assert self.influence is not None
        center = self.value if self.probability is None else self.probability
        return 6 * sqrt(self.influence / draws) + 5e-8 * (1 + abs(center))


class Reference:
    def __init__(self, case: Case, radius: int, accuracy: float) -> None:
        self.case = case
        self.radius = radius
        self.accuracy = accuracy
        self.max_error = 0.0
        self.z, self.z_error = self.integral(lambda _: 1.0)
        assert 0 < self.z <= 1
        self.tail = 2e6 * exp(8) * _sf(radius - 4) / self.z**2
        assert self.tail < 5e-8

    def integral(self, h: Scalar, *, squared: bool = False, threshold: float | None = None) -> tuple[float, float]:
        c = self.case

        def fn(z: float) -> float:
            mu = c.prior_mean + c.prior_sd * z
            weight = c.likelihood(mu)
            assert 0 <= weight <= 1
            return exp(-z * z / 2) / sqrt(2 * pi) * (weight**2 if squared else weight) * h(mu)

        points = [float(i) for i in range(-self.radius + 2, self.radius, 2)]
        if threshold is not None:
            z = (threshold - c.prior_mean) / c.prior_sd
            if -self.radius < z < self.radius:
                points.append(z)
        value, error = quad(
            fn,
            -self.radius,
            self.radius,
            points=sorted(set(points)),
            epsabs=self.accuracy,
            epsrel=self.accuracy,
            limit=200,
        )
        return float(value), float(error)

    def normalized(self, h: Scalar, *, squared: bool = False, threshold: float | None = None) -> float:
        value, error = self.integral(h, squared=squared, threshold=threshold)
        power = 2 if squared else 1
        result = value / self.z**power
        bound = error / self.z**power + power * abs(result) * self.z_error / self.z
        self.max_error = max(self.max_error, bound)
        assert bound <= (1e-6 if squared else 5e-8) * (1 + abs(result))
        return result

    def scalar(self, h: Scalar) -> Metric:
        center = self.normalized(h)
        assert isfinite(center)
        assert abs(center) < 1000
        return Metric(center, self.normalized(lambda mu: (h(mu) - center) ** 2, squared=True))

    def cdf(self, threshold: float, *, survival: bool = False) -> float:
        return self.normalized(lambda mu: float(mu > threshold if survival else mu <= threshold), threshold=threshold)

    def coordinate_inverse(self, b: float) -> float:
        c = self.case
        return float(
            brentq(
                lambda t: self.cdf(t) - b,
                c.prior_mean - c.prior_sd * self.radius,
                c.prior_mean + c.prior_sd * self.radius,
                xtol=1e-12,
            )
        )

    def inverse(self, b: float, *, period: bool = False) -> Metric:
        c = self.case
        t = self.coordinate_inverse(1 - b if period else b)
        coeff = self.normalized(lambda mu: (float(mu > t if period else mu <= t) - b) ** 2, squared=True, threshold=t)
        return Metric(c.period(t) if period else c.q(t), coeff, b)

    def predictive_probability(self, q: float) -> float:
        return self.normalized(lambda mu: self.case.aep(mu, q))

    def predictive(self) -> Metric:
        c = self.case
        target = 1 - P
        root = float(brentq(lambda t: self.predictive_probability(c.reference * exp(t)) - target, -16, 16, xtol=1e-12))
        q = c.reference * exp(root)
        coefficient = self.normalized(lambda mu: (c.aep(mu, q) - target) ** 2, squared=True)
        return Metric(q, coefficient, target)

    def metrics(self) -> dict[str, Metric]:
        c = self.case
        mean = self.scalar(lambda mu: mu)
        log_mean = self.scalar(lambda mu: log(c.q(mu)) / LOG10)
        aep = self.scalar(lambda mu: c.aep(mu, c.query))
        return {
            "mean": mean,
            "variance": self.scalar(lambda mu: (mu - mean.value) ** 2),
            "at_mean": Metric(c.q(mean.value), None),
            "design_mean": self.scalar(c.q),
            "log_mean": log_mean,
            "log_variance": self.scalar(lambda mu: (log(c.q(mu)) / LOG10 - log_mean.value) ** 2),
            "expected_f": self.scalar(lambda mu: _sf((mu - log(c.query / c.reference)) / c.sigma)),
            "expected_aep": aep,
            "return_period": Metric(1 / aep.value, None),
            "design_lower": self.inverse(0.1),
            "design_median": self.inverse(0.5),
            "design_upper": self.inverse(0.9),
            "predictive": self.predictive(),
            "period_lower": self.inverse(0.1, period=True),
            "period_upper": self.inverse(0.9, period=True),
        }


def _rating_mixture(case: Case, metrics: dict[str, Metric]) -> None:
    """Analytic conjugate mixture, using integrated scenario weights."""
    ys = case.log_flows
    v = 1 / (1 / case.prior_sd**2 + len(ys) / case.sigma**2)
    means: list[float] = []
    masses: list[float] = []
    for weight, errors in RATING_SCENARIOS:
        shifted = tuple(y - e for y, e in zip(ys, errors, strict=True))
        m = v * (case.prior_mean / case.prior_sd**2 + fsum(shifted) / case.sigma**2)
        constant = case.prior_mean**2 / case.prior_sd**2 + fsum(y**2 for y in shifted) / case.sigma**2 - m**2 / v
        means.append(m)
        masses.append(weight * exp(-constant / 2))
    weights = tuple(w / fsum(masses) for w in masses)
    mean = fsum(w * m for w, m in zip(weights, means, strict=True))
    variance = v + fsum(w * (m - mean) ** 2 for w, m in zip(weights, means, strict=True))
    q = case.reference * exp(case.sigma * NORMAL.inv_cdf(P))
    raw_mean = q * fsum(w * exp(m + v / 2) for w, m in zip(weights, means, strict=True))
    aep = fsum(
        w * _sf((log(case.query / case.reference) - m) / sqrt(v + case.sigma**2))
        for w, m in zip(weights, means, strict=True)
    )
    for key, value in (("mean", mean), ("variance", variance), ("design_mean", raw_mean), ("expected_aep", aep)):
        assert abs(metrics[key].value - value) <= 5e-8 * (1 + abs(value))
    for b, key in ((0.1, "design_lower"), (0.5, "design_median"), (0.9, "design_upper")):
        t = log(metrics[key].value / q)
        cdf = fsum(w * _sf((m - t) / sqrt(v)) for w, m in zip(weights, means, strict=True))
        assert abs(cdf - b) <= 5e-8
    pred = log(metrics["predictive"].value / case.reference)
    tail = fsum(w * _sf((pred - m) / sqrt(v + case.sigma**2)) for w, m in zip(weights, means, strict=True))
    assert abs(tail - (1 - P)) <= 5e-8


def _verify_reference(
    case: Case, first: Reference, second: Reference, coarse: dict[str, Metric], fine: dict[str, Metric]
) -> None:
    frozen = cast(Json, json.loads(Path(__file__).with_name("issue13_installed_reference_v1.json").read_text("utf-8")))
    assert frozen["schema"] == "issue13-installed-reference/1"
    row = cast(dict[str, Json], frozen["cases"])[case.name]
    expected = cast(dict[str, list[float | None]], row["metrics"])
    assert abs(second.z - cast(float, row["normalizer"])) <= 5e-8
    assert abs(first.z - second.z) <= 5e-8
    assert set(coarse) == set(fine) == set(expected)
    for key, metric in fine.items():
        value, coefficient = expected[key]
        assert value is not None
        assert abs(metric.value - value) <= 5e-8 * (1 + abs(value)), key
        assert abs(metric.value - coarse[key].value) <= 5e-8 * (1 + abs(value)), key
        if coefficient is not None:
            assert metric.influence is not None
            initial = coarse[key].influence
            assert initial is not None
            assert abs(metric.influence - coefficient) <= 1e-6 * (1 + abs(coefficient)), key
            assert abs(metric.influence - initial) <= 1e-6 * (1 + abs(coefficient)), key
    if case.name == "rating":
        _rating_mixture(case, fine)


def _blob(data: bytes) -> str:
    return sha1(f"blob {len(data)}\0".encode() + data, usedforsecurity=False).hexdigest()


def _settings(case: Case, seed: int) -> tuple[bytes, bytes]:
    raw = (EXAMPLES / case.source_file).read_bytes()
    original = (EXAMPLES / case.settings_file).read_bytes()
    assert _blob(raw) == case.source_blob
    assert _blob(original) == case.settings_blob
    settings = cast(Json, json.loads(original))
    assert settings["source_sha256"] == sha256(raw).hexdigest()
    sampling = cast(Json, settings["sampling"])
    assert sampling["draw_count"] == case.draws
    sampling["random_seed"] = seed
    settings["outputs"] = {
        "non_exceedance_probabilities": [P],
        "interval_mass": MASS,
        "discharges": [case.query],
    }
    return raw, json.dumps(settings, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


ROW_KEYS: dict[tuple[str, str | None, str | None], str] = {
    ("quantile_at_expected_parameters", None, None): "at_mean",
    ("posterior_mean_quantile", None, None): "design_mean",
    ("posterior_median_quantile", None, None): "design_median",
    ("posterior_predictive_quantile", None, None): "predictive",
    ("quantile_monte_carlo_probability_limit", "lower", None): "design_lower",
    ("quantile_monte_carlo_probability_limit", "upper", None): "design_upper",
    ("log10_quantile_posterior_moment", None, "mean"): "log_mean",
    ("log10_quantile_posterior_moment", None, "standard_deviation"): "log_variance",
    ("expected_non_exceedance_probability", None, None): "expected_f",
    ("expected_annual_exceedance_probability", None, None): "expected_aep",
    ("return_period_from_expected_aep", None, None): "return_period",
    ("return_period_monte_carlo_probability_limit", "lower", None): "period_lower",
    ("return_period_monte_carlo_probability_limit", "upper", None): "period_upper",
}
PROBABILITY_KEYS = {"expected_f", "expected_aep"}
PERIOD_KEYS = {"return_period", "period_lower", "period_upper"}


def _row_identity(row: Json) -> tuple[str, str | None, str | None]:
    return cast(
        tuple[str, str | None, str | None],
        (row["meaning"], row["probability_limit_side"], row["log10_moment_kind"]),
    )


def _row_value(row: Json) -> tuple[str, float]:
    key = ROW_KEYS[_row_identity(row)]
    value = cast(float, row["value"])
    assert isfinite(value), key
    return key, value**2 if key == "log_variance" else value


def _validate_row_context(row: Json, case: Case) -> None:
    identity = _row_identity(row)
    key = ROW_KEYS[identity]
    assert row["precision_state"] == "not_assessed", key
    if key in PROBABILITY_KEYS | PERIOD_KEYS:
        assert row["input_probability"] is None
        assert row["input_discharge"] == case.query
        assert row["input_discharge_unit"] == "m3/s"
        assert row["unit"] == ("years" if key in PERIOD_KEYS else "probability")
    else:
        assert row["input_discharge"] is None
        assert row["input_probability_kind"] == "non_exceedance"
        assert row["input_probability"] == row["input_non_exceedance_probability"] == P
        assert row["input_annual_exceedance_probability"] == 1 - P
        assert row["unit"] == ("log10(m3/s)" if key.startswith("log_") else "m3/s")
    if identity[1] is not None:
        assert row["reported_probability_level"] == MASS
        assert row["probability_limit_construction"] is not None


def _validate_report_context(doc: Json, case: Case, raw: bytes, settings: bytes) -> None:
    provenance = cast(Json, doc["provenance"])
    assert provenance["input_sha256"] == sha256(raw).hexdigest()
    assert provenance["settings_sha256"] == sha256(settings).hexdigest()
    assert doc["legacy_comparison_status"] == "not_established_by_formatter"
    reported = cast(Json, doc["settings"])
    assert reported["precision_status"] == "not_assessed", "unexpected precision_status"
    if case.name == "rating":
        assert reported["prediction_quantity"] == "true_discharge"
    else:
        assert reported["declared_year_count"] == reported["informative_year_count"] == 10
    params = cast(list[Json], doc["parameters"])
    assert len(params) == 1
    param = params[0]
    assert param["coordinate"] == "lognormal.mean_loge_flow"
    assert param["summary_kind"] == "posterior_mean"
    assert param["mean_precision_state"] == "not_assessed"
    rows = cast(list[Json], doc["results"])
    assert len(rows) == len(ROW_KEYS)
    assert {ROW_KEYS[_row_identity(row)] for row in rows} == set(ROW_KEYS.values())
    for row in rows:
        _validate_row_context(row, case)


def _extract_values(doc: Json) -> dict[str, float]:
    """Read numerical rows independently of their context validation."""
    values = dict(_row_value(row) for row in cast(list[Json], doc["results"]))
    param = cast(list[Json], doc["parameters"])[0]
    values["mean"] = cast(float, param["mean"])
    values["variance"] = cast(float, param["standard_deviation"]) ** 2
    assert all(isfinite(value) for value in values.values()), "nonfinite parameter or result"
    return values


def _plugin_bounds(
    case: Case, key: str, metrics: dict[str, Metric], values: dict[str, float]
) -> tuple[float, float, float]:
    if key == "at_mean":
        m = metrics["mean"]
        d = m.tolerance(case.draws)
        return case.q(values["mean"]), case.q(m.value - d), case.q(m.value + d)
    a = metrics["expected_aep"]
    d = a.tolerance(case.draws)
    assert a.value - d > 0
    return 1 / values["expected_aep"], 1 / (a.value + d), 1 / (a.value - d)


def _comparison_value(
    key: str, value: float, ref: Reference, values: dict[str, float], metrics: dict[str, Metric]
) -> float:
    c = ref.case
    if key in ("variance", "log_variance"):
        center = "mean" if key == "variance" else "log_mean"
        return value + (values[center] - metrics[center].value) ** 2
    if key == "predictive":
        return ref.predictive_probability(value)
    if key in ("design_lower", "design_median", "design_upper"):
        return ref.cdf(log(value / c.reference) - c.sigma * NORMAL.inv_cdf(P))
    if key in ("period_lower", "period_upper"):
        assert value > 1
        return ref.cdf(log(c.query / c.reference) + c.sigma * NORMAL.inv_cdf(1 / value), survival=True)
    return value


def _compare_one(key: str, ref: Reference, values: dict[str, float], metrics: dict[str, Metric]) -> Json:
    value, metric = values[key], metrics[key]
    if metric.influence is None:
        plug, low, high = _plugin_bounds(ref.case, key, metrics, values)
        tol = 5e-8 * (1 + abs(plug))
        status = "pass" if low <= value <= high and abs(value - plug) <= tol else "mismatch"
        return {
            "sample": value,
            "reference": metric.value,
            "plugin": plug,
            "window": (low, high),
            "tolerance": tol,
            "error": abs(value - plug),
            "status": status,
        }
    actual = _comparison_value(key, value, ref, values, metrics)
    target = metric.value if metric.probability is None else metric.probability
    tol = metric.tolerance(ref.case.draws)
    if metric.probability is not None and tol >= min(target, 1 - target):
        status = "indeterminate"
    else:
        status = "pass" if abs(actual - target) <= tol else "mismatch"
    return {
        "sample": value,
        "reference": metric.value,
        "comparison_target": target,
        "comparison_value": actual,
        "error": abs(actual - target),
        "tolerance": tol,
        "status": status,
    }


def _attempt(failures: list[str], stage: str, action: Callable[[], object]) -> None:
    try:
        action()
    except (ArithmeticError, AssertionError, KeyError, OSError, TypeError, ValueError, SystemExit) as exc:
        failures.append(f"{stage}: {exc!r}")


def _check_snapshot(path: Path, expected: bytes, stream: Json, key: str) -> None:
    observed = path.read_bytes()
    stream[key] = sha256(observed).hexdigest()
    assert observed == expected, f"{path.name} differs from supplied bytes"


def _record_diagnostics(doc: Json, case: Case, stream: Json, failures: list[str]) -> None:
    diagnostics = {cast(str, d["name"]): cast(float, d["value"]) for d in cast(list[Json], doc["diagnostics"])}
    assert all(isfinite(value) for value in diagnostics.values()), "nonfinite diagnostic"
    stream["diagnostics"] = diagnostics
    for name, passed in (
        ("importance_draw_count", diagnostics["importance_draw_count"] == case.draws),
        ("importance_effective_sample_size", diagnostics["importance_effective_sample_size"] >= case.minimum_ess),
        ("importance_largest_weight", diagnostics["importance_largest_weight"] <= case.maximum_weight),
        ("importance_zero_weight_count", diagnostics["importance_zero_weight_count"] == 0),
    ):
        if not passed:
            failures.append(f"diagnostic {name}: {diagnostics[name]!r} violates the frozen criterion")


def _record_comparisons(
    doc: Json, reference: Reference, metrics: dict[str, Metric], stream: Json, failures: list[str]
) -> None:
    values = _extract_values(doc)
    stream["sample_values"] = values
    comparisons: dict[str, Json] = {}
    stream["comparisons"] = comparisons
    if set(values) != set(metrics):
        failures.append("numerical comparison coverage differs from the frozen metric set")
    for key, metric in metrics.items():
        try:
            comparisons[key] = _compare_one(key, reference, values, metrics)
        except (ArithmeticError, AssertionError, KeyError, ValueError) as exc:
            comparisons[key] = {
                "sample": values.get(key),
                "reference": metric.value,
                "status": "execution_error",
                "reason": repr(exc),
            }
            failures.append(f"comparison {key}: {exc!r}")


def _record_report(
    output: Path,
    case: Case,
    raw: bytes,
    settings: bytes,
    reference: Reference,
    metrics: dict[str, Metric],
    stream: Json,
    failures: list[str],
) -> None:
    report = (output / "results.json").read_bytes()
    stream["report_sha256"] = sha256(report).hexdigest()
    # Retain the original report on nonpasses, even if decoding its JSON or
    # validating a field fails. Text also preserves invalid numeric literals.
    stream["report_text"] = report.decode("utf-8")
    doc = cast(Json, json.loads(report))
    _attempt(failures, "report context", lambda: _validate_report_context(doc, case, raw, settings))
    _attempt(failures, "numerical comparisons", lambda: _record_comparisons(doc, reference, metrics, stream, failures))
    _attempt(failures, "diagnostics", lambda: _record_diagnostics(doc, case, stream, failures))


def _stream(
    case: Case,
    seed: int,
    path: Path,
    reference: Reference,
    metrics: dict[str, Metric],
    *,
    cli: Callable[[list[str]], int] = main,
) -> Json:
    failures: list[str] = []
    stream: Json = {"seed": seed, "status": "execution_error", "failures": failures}
    try:
        path.mkdir()
        raw, settings = _settings(case, seed)
        stream["input_sha256"] = sha256(raw).hexdigest()
        stream["settings_sha256"] = sha256(settings).hexdigest()
        source, config, output = path / case.source_file, path / "settings.json", path / "report"
        source.write_bytes(raw)
        config.write_bytes(settings)
    except (ArithmeticError, AssertionError, KeyError, OSError, TypeError, ValueError) as exc:
        failures.append(f"input preparation: {exc!r}")
        return stream

    def invoke() -> None:
        code = cli(["fit", "--ams", str(source), "--settings", str(config), "--output", str(output)])
        stream["cli_exit_code"] = code
        assert code == 0, f"CLI returned {code}"

    _attempt(failures, "CLI", invoke)
    _attempt(
        failures,
        "input snapshot",
        lambda: _check_snapshot(output / case.snapshot, raw, stream, "input_snapshot_sha256"),
    )
    _attempt(
        failures,
        "settings snapshot",
        lambda: _check_snapshot(output / "source-settings.json", settings, stream, "settings_snapshot_sha256"),
    )
    _attempt(
        failures,
        "report collection",
        lambda: _record_report(output, case, raw, settings, reference, metrics, stream, failures),
    )
    checks = cast(dict[str, Json], stream.get("comparisons", {}))
    if checks:
        stream["status"] = "nonpass"
    if not failures and set(checks) == set(metrics) and all(c["status"] == "pass" for c in checks.values()):
        stream["status"] = "pass"
        stream.pop("report_text")
    return stream


def test_nonpass_stream_preserves_report_evidence(tmp_path: Path) -> None:
    """Inject custody and ESS failures after a genuine report is produced."""
    case = CASES[0]
    ref = Reference(case, 16, 2e-12)
    metrics = ref.metrics()

    def corrupt_report(args: list[str]) -> int:
        code = main(args)
        assert code == 0
        output = Path(args[args.index("--output") + 1])
        snapshot = output / case.snapshot
        snapshot.write_bytes(snapshot.read_bytes() + b" ")
        report = output / "results.json"
        doc = cast(Json, json.loads(report.read_text("utf-8")))
        for diagnostic in cast(list[Json], doc["diagnostics"]):
            if diagnostic["name"] == "importance_effective_sample_size":
                diagnostic["value"] = 0
        cast(Json, doc["settings"])["precision_status"] = "unexpected"
        report.write_text(json.dumps(doc, allow_nan=False), encoding="utf-8")
        return code

    receipt = _stream(case, 51, tmp_path / "nonpass", ref, metrics, cli=corrupt_report)
    assert receipt["status"] == "nonpass"
    assert receipt["input_sha256"] != receipt["input_snapshot_sha256"]
    assert receipt["settings_sha256"] == receipt["settings_snapshot_sha256"]
    assert receipt["report_sha256"] == sha256(cast(str, receipt["report_text"]).encode()).hexdigest()
    assert cast(Json, receipt["diagnostics"])["importance_effective_sample_size"] == 0
    assert set(cast(Json, receipt["sample_values"])) == set(metrics)
    checks = cast(dict[str, Json], receipt["comparisons"])
    assert set(checks) == set(metrics)
    assert all(check["status"] == "pass" for check in checks.values())
    failures = cast(list[str], receipt["failures"])
    assert len(failures) == 3
    assert any(reason.startswith("input snapshot:") for reason in failures)
    assert any(reason.startswith("report context:") for reason in failures)
    assert any(reason.startswith("diagnostic importance_effective_sample_size:") for reason in failures)


@pytest.mark.parametrize("case", CASES, ids=[case.name for case in CASES])
def test_issue13_installed_exposure_rating(
    case: Case, tmp_path: Path, record_property: Callable[[str, object], None], issue13_seeds: tuple[int, ...]
) -> None:
    receipt: Json = {
        "schema": "issue13-installed-comparator/1",
        "case": asdict(case),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "toolkit": __version__,
        "checkout": os.environ.get("GITHUB_SHA", "local: record git rev-parse HEAD"),
        "seeds": issue13_seeds,
        "qualification_mode": "routine_regression" if len(issue13_seeds) == 1 else "full_comparator",
        "design_f": P,
        "credible_mass": MASS,
    }
    try:
        first, second = Reference(case, 14, 2e-11), Reference(case, 16, 2e-12)
        coarse, fine = first.metrics(), second.metrics()
        receipt["reference"] = {
            "normalizers": (first.z, second.z),
            "tail_bounds_over_z_squared": (first.tail, second.tail),
            "max_error_indicators": (first.max_error, second.max_error),
            "coarse": {k: asdict(v) for k, v in coarse.items()},
            "refined": {k: asdict(v) for k, v in fine.items()},
        }
        _verify_reference(case, first, second, coarse, fine)
        streams: list[Json] = []
        receipt["streams"] = streams
        streams.extend(_stream(case, seed, tmp_path / str(seed), second, fine) for seed in issue13_seeds)
        assert all(stream["status"] == "pass" for stream in streams), streams
    except (ArithmeticError, AssertionError, ValueError) as exc:
        receipt["nonpass"] = repr(exc)
        raise
    finally:
        record_property(
            "comparator_receipt", "ISSUE13_INSTALLED_RECEIPT " + json.dumps(receipt, allow_nan=False, sort_keys=True)
        )
