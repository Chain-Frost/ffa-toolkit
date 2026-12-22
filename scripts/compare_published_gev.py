"""Check published GEV examples against the installed CLI and independent rank algebra.

See docs/external-evidence.md for the pinned external transcription and limitations.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import cast

from scipy.optimize import bisect

from ffa_methods.distributions import GEV
from scripts.wp04_operational_audit import Json, Run, diagnostics, fixed_settings, points, report_settings, run_case
from scripts.wp04_operational_reference import arr_quantile, population_moments, rank_moments

TABLE_SHA256 = "d0124fbed468f79330c5098a954914e488cc6d8ba8a0828bdeb7bf88b647b7b6"
UKFE_SHA256 = "719682be0bb4dd84a0caf5e3a2b5e862bd93a22741aa5b973f52b5e0c9e51a27"
LEVELS = (0.9, 0.98, 1 - 1 / 75, 0.99, 0.998)
MOMENTS = ("L1", "L2", "L3")
PARAMETERS = ("location", "scale", "shape_k")
ARR_FLOWS = ("q10pct", "q2pct", "q1pct", "q0.2pct")
FLOWS = ("q10pct", "q2pct", "q75yr", "q1pct", "q0.2pct")
UKFE = (*PARAMETERS, "q75yr", "q1pct", "maximum_period")
Row = tuple[float, ...]


def read_table(path: Path, digest: str) -> tuple[Row, ...]:
    """Keep complete records, all published comparison cells and their order pinned."""
    with path.open("rb") as stream:
        payload = stream.read(1025)
    canonical = payload.replace(b"\r\n", b"\n")
    if len(payload) > 1024 or hashlib.sha256(canonical).hexdigest() != digest:
        msg = "unverified transcription"
        raise ValueError(msg)
    return tuple(tuple(map(float, line.split(","))) for line in canonical.decode("ascii").splitlines())


def independent(record: Row, shift: int) -> dict[str, float]:
    """Solve the expected-maxima equations independently of the production estimator."""
    first, second, third, _ = rank_moments(record, shift)

    def residual(k: float) -> float:
        _, u2, u3, _ = population_moments(k, shift)
        return u3 / u2 - third / second

    # Bracket for the published series only, not a proposed domain for general fits.
    shape = float(bisect(residual, -0.8, 0.8))
    return _at_shape(first, second, third, shift, shape)


def wang_diagnostic(record: Row, shift: int) -> dict[str, float]:
    """Test ARR Book 3 equation 3.2.73 and Table 3.2.5 only at the two published shifts."""
    a, b, c, d = {
        0: (0.2849, -1.8213, 0.8140, -0.2835),
        4: (0.7113, -2.5383, 0.5142, -0.1027),
    }[shift]
    first, second, third, _ = rank_moments(record, shift)
    ratio = third / second
    shape = a + ratio * (b + ratio * (c + ratio * d))
    return _at_shape(first, second, third, shift, shape)


def _at_shape(first: float, second: float, third: float, shift: int, shape: float) -> dict[str, float]:
    u1, u2, _, _ = population_moments(shape, shift)
    scale = second / u2
    location = first - scale * u1
    flows = tuple(arr_quantile(f, shape, location, scale) for f in LEVELS)
    return dict(zip(MOMENTS + PARAMETERS + FLOWS, (first, second, third, location, scale, shape, *flows), strict=True))


def extract(report: Json, n: int, shift: int) -> dict[str, float]:
    """Require the fitted point estimand at each declared non-exceedance level."""
    settings, diag = report_settings(report), diagnostics(report)
    if (
        settings["estimator"] != "gev_lh_fixed_h"
        or settings["lh_shift"] != shift
        or settings["discharge_unit"] != "m3/s"
        or diag["exact_annual_maxima_count"] != n
    ):
        msg = "incorrect fit identity"
        raise ValueError(msg)
    values = {name: diag[f"sample_lh_moment_{i}"] for i, name in enumerate(MOMENTS, 1)}
    parameters = {
        row["coordinate"]: cast(float, row["point_estimate"]) for row in cast(list[Json], report["parameters"])
    }
    values.update({name: parameters[f"arr.gev.{name}"] for name in PARAMETERS})
    for row, level, key in zip(points(report), LEVELS, FLOWS, strict=True):
        if (
            row["meaning"] != "deterministic_fitted_quantile"
            or row["unit"] != "m3/s"
            or row["input_non_exceedance_probability"] != level
        ):
            msg = "incorrect quantile identity"
            raise ValueError(msg)
        values[key] = cast(float, row["value"])
    if not all(map(math.isfinite, values.values())):
        msg = "nonfinite fit"
        raise ValueError(msg)
    return values


def hosking_diagnostic(record: Row) -> dict[str, float]:
    """Check a quadratic shape approximation separately, retaining the CLI results."""
    first, second, third, _ = rank_moments(record, 0)
    z = 2 / (3 + third / second) - math.log(2) / math.log(3)
    k = 7.8590 * z + 2.9554 * z**2
    u1, u2, _, _ = population_moments(k, 0)
    scale = second / u2
    location = first - scale * u1
    model = GEV(location, math.log(scale), -k)
    return dict(
        zip(UKFE, (location, scale, k, model.isf(1 / 75), model.isf(0.01), 1 / model.sf(max(record))), strict=True)
    )


def score(run: Run, record: Row, shift: int, printed: dict[str, float], decimals: tuple[int, ...]) -> Json:
    if run.status != 0 or run.report is None:
        return {"status": "refusal" if run.status == 2 else "execution_error"}
    actual = extract(run.report, len(record), shift)
    expected = independent(record, shift)
    support = cast(Json, run.report["gev_fitted_support"])
    failures = [key for key, ref in expected.items() if not math.isclose(actual[key], ref, rel_tol=0, abs_tol=1e-5)]
    result: Json = {
        "status": "completed",
        "outside_support": support["outside_count"],
        "at_endpoint": support["at_endpoint_count"],
        "independent_tests": len(expected),
        "independent_mismatches": failures,
        "printed_tests": len(printed),
    }
    radii = {key: 0.5 * 10 ** (-digits) for key, digits in zip(printed, decimals, strict=True)}
    if "maximum_period" in printed:
        model = GEV(actual["location"], math.log(actual["scale"]), -actual["shape_k"])
        actual["maximum_period"] = 1 / model.sf(max(record))
        alternative = hosking_diagnostic(record)
        diagnostic = "quadratic_diagnostic_mismatches"
    else:
        alternative = wang_diagnostic(record, shift)
        diagnostic = "cubic_diagnostic_mismatches"
    result[diagnostic] = [
        key for key, ref in printed.items() if not math.isclose(alternative[key], ref, rel_tol=0, abs_tol=radii[key])
    ]
    result["printed_mismatches"] = [
        key for key, ref in printed.items() if not math.isclose(actual[key], ref, rel_tol=0, abs_tol=radii[key])
    ]
    return result


def compare(rows: tuple[Row, ...], root: Path, *, ukfe: bool) -> dict[str, Json]:
    cases: tuple[tuple[str, Row, int, dict[str, float], tuple[int, ...]], ...]
    if ukfe:
        series, displayed = rows
        cases = (("nrfa55002_h0", series, 0, dict(zip(UKFE, displayed, strict=True)), (3, 4, 7, 4, 4, 5)),)
    else:
        styx, styx_targets, albert, shapes, flows = rows
        cases = (
            ("styx_h0", styx, 0, dict(zip(MOMENTS + PARAMETERS, styx_targets, strict=True)), (3,) * 6),
            ("albert_h0", albert, 0, {"shape_k": shapes[0]}, (2,)),
            (
                "albert_h4",
                albert,
                4,
                {"shape_k": shapes[1], **dict(zip(ARR_FLOWS, flows, strict=True))},
                (2, 0, 0, 0, 0),
            ),
        )
    receipt: dict[str, Json] = {}
    for label, record, h, targets, decimals in cases:
        settings = fixed_settings(False)
        settings.update(
            lh_shift=h,
            year_definition="synthetic sequence labels, year order unused for estimation",
            non_exceedance_probabilities=list(LEVELS),
        )
        try:
            run = run_case(root / label, record, settings)
            receipt[label] = score(run, record, h, targets, decimals)
        except (ArithmeticError, OSError, KeyError, ValueError, TypeError) as exc:
            receipt[label] = {"status": "execution_error", "error_type": type(exc).__name__}
    return receipt


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ukfe", action="store_true", help="Use the UKFE comparison instead of ARR")
    parser.add_argument("external_csv", type=Path)
    args = parser.parse_args()
    try:
        rows = read_table(args.external_csv, UKFE_SHA256 if args.ukfe else TABLE_SHA256)
    except (OSError, ValueError):
        parser.error("could not verify external input")
    with TemporaryDirectory() as directory:
        receipt = compare(rows, Path(directory), ukfe=args.ukfe)
    print(json.dumps(receipt, indent=2))
    return int(
        any(
            item["status"] != "completed"
            or item["independent_mismatches"]
            or item["printed_mismatches"]
            or item.get("quadratic_diagnostic_mismatches")
            or item["outside_support"]
            or item["at_endpoint"]
            for item in receipt.values()
        )
    )


if __name__ == "__main__":
    raise SystemExit(main())
