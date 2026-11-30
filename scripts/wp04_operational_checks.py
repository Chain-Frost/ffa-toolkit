"""Explicit production calls and independent scoring for the WP04 audit."""

from dataclasses import asdict, dataclass
from math import isclose, isfinite, sqrt
from random import Random
from time import perf_counter

from ffa_methods.estimators.gev_lh import GEVLHFit, fit_gev_lh
from ffa_methods.estimators.gev_lh_calibration import (
    LHPrecisionError,
    calibrate_fitted_lh,
    evaluate_candidate_h,
)
from ffa_methods.estimators.parametric_bootstrap import (
    BootstrapRefit,
    BootstrapRefusalError,
    BootstrapResult,
    BootstrapSettings,
    parametric_bootstrap,
)
from scripts.wp04_operational_reference import candidate_reference, endpoint_reference, regular_record


def refusal_category(message: str) -> str:
    if "domain refusal" in message:
        return "domain"
    if "straddles" in message:
        return "cutoff"
    if "precision refusal" in message or "variance precision target" in message:
        return "variance"
    if "numerical failure" in message:
        return "numerical"
    return "other"


@dataclass(frozen=True, slots=True)
class Score:
    category: str
    selected: int | None
    rejected: tuple[bool, ...] = ()


@dataclass(frozen=True, slots=True)
class CandidateAudit:
    h: int
    shape: float
    z: float
    abs_z_lower: float
    abs_z_upper: float
    point: float
    maximum_ratio_error: float
    point_error: float
    relative_variance_error: float


def candidate_audit(
    record: tuple[float, ...], fit: GEVLHFit, variance: float, lower: float, upper: float, schur: float
) -> CandidateAudit:
    ref = candidate_reference(record, fit.shift, fit.shape)
    sample, fitted = fit.sample_moments, fit.fitted_moments
    ratio_error = max(
        abs(ref.sample_skew - sample[2] / sample[1]),
        abs(ref.sample_kurtosis - sample[3] / sample[1]),
        abs(ref.fitted_skew - fitted[2] / fitted[1]),
        abs(ref.fitted_kurtosis - fitted[3] / fitted[1]),
        abs(ref.fitted_skew - ref.sample_skew),
    )
    residual = ref.sample_kurtosis - ref.fitted_kurtosis
    return CandidateAudit(
        fit.shift,
        fit.shape,
        residual / sqrt(variance),
        abs(residual) / sqrt(upper),
        abs(residual) / sqrt(lower),
        ref.point,
        ratio_error,
        abs(ref.point - fit.quantile(0.9)),
        abs(schur - variance) / variance,
    )


def independent_score(record: tuple[float, ...], seed: int, cutoff: float) -> tuple[Score, list[dict[str, object]]]:
    """Reproduce the decision from independently evaluated ratios and actual calibration bounds."""
    rows: list[dict[str, object]] = []
    fits: list[GEVLHFit] = []
    for h in range(5):
        try:
            fit = fit_gev_lh(record, shift=h)
        except (ValueError, ArithmeticError) as exc:
            rows.append({"h": h, "failure": str(exc)})
            return Score("numerical", None), rows
        fits.append(fit)
        rows.append({"h": h, "shape": fit.shape})
    if any(not -0.8 <= fit.shape <= 0.6 for fit in fits):
        return Score("domain", None), rows
    rejected: list[bool] = []
    for fit, row in zip(fits, rows, strict=True):
        try:
            cal = calibrate_fitted_lh(len(record), fit.shape, fit.shift, seed=seed + fit.shift)
        except LHPrecisionError as exc:
            row["failure"] = str(exc)
            return Score("variance", None), rows
        except (ValueError, ArithmeticError) as exc:
            row["failure"] = str(exc)
            return Score("numerical", None), rows
        cov = cal.covariance
        schur = cov.kurtosis_variance - cov.covariance**2 / cov.skew_variance
        audit = candidate_audit(record, fit, cov.conditional_variance, cal.variance_lower, cal.variance_upper, schur)
        row.update(asdict(audit))
        if audit.abs_z_lower <= cutoff < audit.abs_z_upper:
            return Score("cutoff", None), rows
        rejected.append(abs(audit.z) > cutoff)
    return Score("admitted", next((h for h, reject in enumerate(rejected) if not reject), None), tuple(rejected)), rows


def candidate_errors(rows: list[dict[str, object]]) -> list[str]:
    errors: list[str] = []
    for row in rows:
        for key, tolerance in (("maximum_ratio_error", 1e-9), ("point_error", 1e-8), ("relative_variance_error", 1e-9)):
            value = row.get(key)
            if isinstance(value, float) and (not isfinite(value) or value > tolerance):
                errors.append(f"H={row['h']} {key}: {value}")
    return errors


def prefix_endpoints(draws: list[float], settings: BootstrapSettings) -> dict[str, object]:
    """Independent priority of publication gates for the single-F study."""
    failed = settings.replications - len(draws)
    if not draws or failed / settings.replications > settings.maximum_failure_fraction:
        return {"status": "failure_fraction", "failed": failed}
    tail = (1 - settings.confidence) / 2
    lo, hi = endpoint_reference(draws, tail), endpoint_reference(draws, 1 - tail)
    if lo is None or hi is None:
        return {"status": "endpoint_count", "failed": failed}
    if (
        max(abs(point - bound) for point, lower, upper in (lo, hi) for bound in (lower, upper))
        > settings.endpoint_tolerance
    ):
        return {"status": "endpoint_precision", "failed": failed}
    return {"status": "completed", "failed": failed, "endpoints": (lo, hi)}


def _replay_prefixes(rows: list[dict[str, object]], attempts: list[dict[str, object]]) -> dict[str, dict[str, object]]:
    prefixes: dict[str, dict[str, object]] = {}
    for settings in (
        BootstrapSettings(4, 42, 0.8, 0.0, 1.0),
        BootstrapSettings(24, 42, 0.5, 0.25, 2.0),
        BootstrapSettings(48, 42, 0.8, 0.0, 1.0),
    ):
        draws: list[float] = []
        for row, attempt in zip(rows[: settings.replications], attempts[: settings.replications], strict=True):
            if attempt["failure_stage"] is None:
                value = row.get("reference_quantile")
                if not isinstance(value, float):
                    msg = "successful refit has no independent quantile"
                    raise RuntimeError(msg)
                draws.append(value)
        prefixes[str(settings.replications)] = prefix_endpoints(draws, settings)
    return prefixes


def selected_bootstrap_replay() -> dict[str, object]:
    """Capture actual 48-attempt refits and independently score successful quantiles and prefixes."""
    original = regular_record(50)
    candidates, selected = evaluate_candidate_h(original, critical_z=1.96, seed=7)
    if selected is None:
        msg = "regular record unexpectedly has no selected fit"
        raise RuntimeError(msg)
    generate = candidates[selected].fit.quantile
    rng = Random(42)  # noqa: S311  # Independently replay the declared stream.
    rows: list[dict[str, object]] = []
    errors: list[str] = []

    def refit(record: tuple[float, ...]) -> BootstrapRefit:
        expected = tuple(generate(max(rng.random(), 2**-53)) for _ in original)
        row: dict[str, object] = {"record": record, "index": len(rows)}
        rows.append(row)
        if record != expected:
            errors.append(f"attempt {len(rows)}: generated record mismatch")
        replicate, h = evaluate_candidate_h(record, critical_z=1.96, seed=7)
        if h is None:
            msg = "no bootstrap candidate passed the declared cutoff"
            raise ValueError(msg)
        fit = replicate[h].fit
        ref = candidate_reference(record, h, fit.shape)
        row["reference_quantile"] = ref.point
        row["actual_quantile"] = fit.quantile(0.9)
        if not isclose(ref.point, fit.quantile(0.9), abs_tol=1e-8, rel_tol=0):
            errors.append(f"attempt {len(rows)}: independently evaluated quantile mismatch")
        return BootstrapRefit(fit.quantile, h)

    started = perf_counter()
    result: BootstrapResult | BootstrapRefusalError
    try:
        result = parametric_bootstrap(
            generate, refit, count=50, probabilities=(0.9,), settings=BootstrapSettings(48, 42, 0.8, 0.0, 1.0)
        )
        status = "completed"
    except BootstrapRefusalError as exc:
        result = exc
        status = exc.code
    elapsed = perf_counter() - started
    attempts: list[dict[str, object]] = [asdict(attempt) for attempt in result.attempts]
    prefixes: dict[str, dict[str, object]] = {}
    if len(rows) != 48 or any(attempt["failure_stage"] == "generation" for attempt in attempts):
        errors.append("cannot align refit records and attempts; inspect the generation failure ledger")
    else:
        prefixes = _replay_prefixes(rows, attempts)
        if prefixes["48"]["status"] != status:
            errors.append("48-attempt publication gate mismatch")
    return {
        "selected": selected,
        "point": generate(0.9),
        "status": status,
        "attempts": attempts,
        "records": rows,
        "prefixes": prefixes,
        "errors": errors,
        "seconds": elapsed,
    }
