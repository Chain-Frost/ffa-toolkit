"""Check Bromfleet record identity and independently integrate an explicit LN posterior."""

import argparse
import json
from collections import Counter
from decimal import Decimal
from hashlib import sha256
from math import exp, isfinite, lgamma, log, sqrt
from pathlib import Path
from statistics import NormalDist, mean, stdev

from scipy.integrate import quad

from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from scripts.audit_pyflood2022 import ASSETS, archive_csv, flood_table, group_series, parse_table, verify_asset

PRINTED_SHA256 = "a75835de892019fd48f0942eb152705bddf36eba60985f7b6789cb8af5ed7cbc"
SITE = "145102"
LEVELS = (0.9, 0.98, 0.99, 0.998)
TOLERANCE = 1e-8
NORMAL = NormalDist()


def records(directory: Path) -> tuple[list[Decimal], list[Decimal]]:
    """Read only the two pinned public sources, preserving exact decimals and ties."""
    raw = (directory / "albert.csv").read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != PRINTED_SHA256:
        msg = "unverified ARR page 88 transcription"
        raise ValueError(msg)
    printed = list(map(Decimal, raw.decode("ascii").strip().split(",")))

    def asset(name: str) -> bytes:
        size, blob = ASSETS[name]
        return verify_asset(directory / name, size=size, blob=blob)

    header, rows, _ = parse_table(asset("sites_info.csv"))
    if [row[header.index("NAME")] for row in rows if row[header.index("STATIONID")] == SITE] != [
        "Albert River At Bromfleet"
    ]:
        msg = "unverified station identity"
        raise ValueError(msg)
    table = flood_table(archive_csv(asset("flood_data_v5.zip"))[1])
    series = group_series(table)[SITE]
    if SITE in table.duplicate_sites or any(q is None or q <= 0 for _, q in series):
        msg = "unresolved station record"
        raise ValueError(msg)
    return printed, [q for _, q in sorted(series) if q is not None]


def conditional_probability(logs: list[float], q: float, f: float, *, predictive: bool) -> tuple[float, float]:
    """Average conditional Normal CDFs over the chi law of sample SD / population SD."""
    n = len(logs)
    nu = n - 1
    gap = (log(q) - mean(logs)) / stdev(logs)
    z = NORMAL.inv_cdf(f)
    constant = log(2) + nu / 2 * log(nu / 2) - lgamma(nu / 2)

    def integrand(u: float) -> float:
        density = exp(constant + (nu - 1) * log(u) - nu * u * u / 2)
        score = gap * u / sqrt(1 + 1 / n) if predictive else sqrt(n) * (gap * u - z)
        return density * NORMAL.cdf(score)

    value, error = quad(integrand, 0.0, float("inf"), epsabs=1e-11, epsrel=1e-11)[:2]
    return float(value), float(error)


def check(values: list[Decimal]) -> dict[str, float | int]:
    """Use sequence labels only. No reconstruction of water years or historical run settings."""
    source = ("Year,AMS\n" + "".join(f"{i},{q}\n" for i, q in enumerate(values, 1900))).encode()
    template = Path(__file__).resolve().parents[1] / "docs/examples/bayesian-flat-estimated.json"
    settings = template.read_bytes().replace(b"\r\n", b"\n")
    if sha256(settings).hexdigest() != "c47131b4bfd117b905d5da93e16731ffb81cce25ab60034000e6a6411d555561":
        msg = "unverified flat lognormal prior template"
        raise ValueError(msg)
    cfg = json.loads(settings)
    cfg.update(
        source="Bromfleet numerical benchmark only",
        year_definition="synthetic sequence index",
        source_sha256=sha256(source).hexdigest(),
    )
    cfg["outputs"].update(non_exceedance_probabilities=list(LEVELS), discharges=[], interval_mass=0.9)
    result, _ = calculate_from_bytes(source, json.dumps(cfg).encode())
    logs = [log(float(q)) for q in values]
    targets: dict[tuple[ResultMeaning, str | None], float | None] = {
        (ResultMeaning.POSTERIOR_MEDIAN_QUANTILE, None): 0.5,
        (ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT, "lower"): 0.05,
        (ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT, "upper"): 0.95,
        (ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, None): None,
    }
    pending = {(f, key) for f in LEVELS for key in targets}
    residuals: list[float] = []
    errors: list[float] = []
    for point in result.values:
        key = (point.meaning, point.probability_limit_side)
        if key not in targets:
            continue
        f = point.input_probability
        if f is None or (f, key) not in pending or point.unit != "m3/s":
            msg = "missing or duplicate probability identity"
            raise ValueError(msg)
        pending.remove((f, key))
        target = targets[key]
        value, error = conditional_probability(logs, point.value, f, predictive=target is None)
        residuals.append(abs(value - (f if target is None else target)))
        errors.append(error)
    if pending or result.undefined_quantile_means_at != LEVELS or not all(map(isfinite, residuals + errors)):
        msg = "incomplete posterior comparison"
        raise ValueError(msg)
    return {
        "checks": len(residuals),
        "max_cdf_residual": max(residuals),
        "max_quadrature_error_estimate": max(errors),
        "outside_budget": sum(d + e > TOLERANCE for d, e in zip(residuals, errors, strict=True)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    printed, archive = records(parser.parse_args().directory)
    matches = (Counter(printed) & Counter(archive)).total()
    checks = [check(values) for values in (printed, archive)]
    print(
        json.dumps(
            {
                "printed_count": len(printed),
                "archive_count": len(archive),
                "exact_overlap": matches,
                "printed_subset": matches == len(printed),
                "printed_ln": checks[0],
                "archive_ln": checks[1],
            },
            indent=2,
        )
    )
    return int(any(row["outside_budget"] for row in checks))


if __name__ == "__main__":
    raise SystemExit(main())
