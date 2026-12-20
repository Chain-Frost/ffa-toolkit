"""Opt-in fixed-scale GEV/LP3 precision experiment. See docs/work/issue5-tail-replay.md."""

import json
import platform
from dataclasses import asdict, dataclass
from hashlib import sha256
from math import isclose, log, pi, sqrt
from pathlib import Path
from random import Random
from typing import Literal

import numpy as np
import scipy
from numpy.typing import NDArray
from scipy.optimize import brentq
from scipy.special import gammainc, roots_legendre

from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes

Family = Literal["gev", "lp3"]
Array = NDArray[np.float64]
AEPS = (0.5, 0.1, 0.01, 0.001)
SEEDS = range(128)
BUDGETS = (256, 1024)
EXAMPLES = Path(__file__).resolve().parents[1] / "docs/examples"
DIGESTS = {
    "ams.csv": "d68ba599ae24bfb94d8cc10aab32d5e4513dc3a51bc9b29e9e72abc4246d5ba6",
    "gev-fixed.json": "29623116acea50bb9e887047706ca8a63b7b1aadcef2175fda130036e4e716fc",
    "lp3-fixed.json": "96050239ee582ac6ed53a1e8f25d27a316a96f81a24be3e552840222444db127",
}


def example(suffix: str) -> bytes:
    """Keep the independent reference tied to the actual settings and annual maxima."""
    data = (EXAMPLES / f"bayesian-fixed-shape-{suffix}").read_bytes().replace(b"\r\n", b"\n")
    if sha256(data).hexdigest() != DIGESTS[suffix]:
        msg = f"recheck the analytical model before changing {suffix}"
        raise ValueError(msg)
    return data


def law(family: Family, mu: Array, q: float) -> tuple[Array, Array]:
    """Direct conditional survival and density per m3/s for the two admitted examples."""
    if family == "gev":
        t = 1 + (q - mu) / 5
        valid = t > 0
        power = np.where(valid, t, 1.0) ** -5
        return np.where(valid, -np.expm1(-power), 1.0), np.where(valid, np.exp(-power) * power**1.2, 0.0)
    # ln(Q/2) = mu + 2 - Gamma(4, 1)/2. The conditional upper endpoint
    # depends on mu, so a structural zero is possible for individual draws.
    x = np.maximum(0.0, 2 * (mu + 2 - log(q / 2)))
    return np.asarray(gammainc(4.0, x), dtype=np.float64), x**3 * np.exp(-x) / (3 * q)


@dataclass(frozen=True)
class Normal:
    mean: float
    sd: float

    def density(self, mu: Array) -> Array:
        return np.exp(-0.5 * ((mu - self.mean) / self.sd) ** 2) / (sqrt(2 * pi) * self.sd)


def target(family: Family, mu: Array) -> Array:
    prior = Normal(3.0 if family == "gev" else 0.5, 0.25)
    return prior.density(mu) * law(family, mu, 3.2)[1] ** 2 * law(family, mu, 3.5)[1]


def grid(family: Family, order: int, radius: float, q: float) -> tuple[Array, Array]:
    """Split the integration interval at both LP3 location support boundaries."""
    center = 3.0 if family == "gev" else 0.5
    lo, hi = center - radius / 4, center + radius / 4
    if family == "lp3":
        lo = max(lo, log(3.5 / 2) - 2)
        split = log(q / 2) - 2
    else:
        split = hi
    nodes, weights = roots_legendre(order)
    edges = [lo, split, hi] if lo < split < hi else [lo, hi]
    midpoints = (np.array(edges[1:]) + edges[:-1]) / 2
    widths = np.diff(edges) / 2
    return (midpoints[:, None] + np.outer(widths, nodes)).ravel(), np.outer(widths, weights).ravel()


def reference(family: Family, aep: float, *, order: int = 80, radius: float = 12) -> float:
    def score(q: float) -> float:
        mu, dx = grid(family, order, radius, q)
        mass = dx * target(family, mu)
        return float(np.average(law(family, mu, q)[0], weights=mass)) - aep

    return float(brentq(score, 2, 35, xtol=1e-12))


def asymptotic(
    family: Family, proposal: Normal, aep: float, q: float, *, order: int = 80, radius: float = 12
) -> tuple[float, float]:
    """Population ratio standard errors times sqrt(n), for AEP and predictive Q."""
    if proposal.sd**2 <= 0.25**2 / 2:
        msg = "importance-ratio second moment requires a broader proposal for this assessment"
        raise ValueError(msg)
    mu, dx = grid(family, order, radius, q)
    unscaled = target(family, mu)
    posterior = unscaled / np.dot(dx, unscaled)
    survival, pdf = law(family, mu, q)
    error = sqrt(float(np.dot(dx, (posterior * (survival - aep)) ** 2 / proposal.density(mu))))
    return error, error / float(np.dot(dx, posterior * pdf))


def production(family: Family, flows: list[float]) -> tuple[Normal, Array]:
    """One actual file-to-result fit at the packaged seed and draw count."""
    config = json.loads(example(f"{family}-fixed.json"))
    config["outputs"].update(non_exceedance_probabilities=[1 - p for p in AEPS], discharges=flows)
    result, s = calculate_from_bytes(example("ams.csv"), json.dumps(config).encode())
    proposal = Normal(json.loads(str(s["proposal_means"]))[0], sqrt(json.loads(str(s["proposal_covariance"]))[0][0]))
    if s["precision_status"] != "not_assessed" or any(point.approximate_mcse is not None for point in result.values):
        msg = "review the assessment against changed production precision behaviour"
        raise ValueError(msg)
    meanings = (ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE)
    return proposal, np.array([[r.value for r in result.values if r.meaning == m] for m in meanings]).T


def replay(family: Family, proposal: Normal, flows: list[float], seed: int, draws: int) -> Array:
    """Independent replay of proposal, ratios, predictions and plug-in numerical errors."""
    rng = Random(seed)  # noqa: S311 - reproducible statistical comparison
    mu = np.array([proposal.mean + proposal.sd * rng.gauss(0, 1) for _ in range(draws)])
    raw = target(family, mu) / proposal.density(mu)
    w = raw / raw.sum()
    if not np.isfinite(w).all() or 1 / (w @ w) < 40 or w.max() > 0.08:
        msg = f"replay weight failure for {family}, seed {seed}, n={draws}"
        raise ValueError(msg)

    def score(q: float, aep: float) -> float:
        return float(w @ law(family, mu, q)[0]) - aep

    rows: list[tuple[float, ...]] = []
    for p, q in zip(AEPS, flows, strict=True):
        h = law(family, mu, q)[0]
        aep = float(w @ h)
        inverse = float(brentq(score, 2, 35, args=(p,), xtol=1e-12))
        tail, pdf = law(family, mu, inverse)
        se = float(np.linalg.norm(w * (h - aep)))
        q_se = float(np.linalg.norm(w * (tail - w @ tail)) / (w @ pdf))
        rows.append((aep, inverse, se, q_se))
    return np.array(rows)


def summarize(values: Array, errors: Array, reference_value: float, asymptotic_se: float) -> dict[str, float | int]:
    if not np.isfinite(values).all() or not np.isfinite(errors).all() or np.any(errors <= 0):
        msg = "all streams must have finite estimates and positive numerical errors"
        raise ValueError(msg)
    residual = values - reference_value
    return {
        "reference": reference_value,
        "asymptotic_se": asymptotic_se,
        "mean_mcse": float(errors.mean()),
        "sample_sd": float(values.std(ddof=1)),
        "bias": float(residual.mean()),
        "rmse": sqrt(float(np.mean(residual**2))),
        "within_1.96": int(np.count_nonzero(abs(residual) <= 1.96 * errors)),
    }


def assess(family: Family) -> dict[str, object]:
    flows = [reference(family, p) for p in AEPS]
    proposal, actual = production(family, flows)
    coeff = np.array([asymptotic(family, proposal, p, q) for p, q in zip(AEPS, flows, strict=True)])
    for i, p in enumerate(AEPS):
        coarse = reference(family, p, order=56, radius=10)
        check = asymptotic(family, proposal, p, coarse, order=56, radius=10)
        if not isclose(flows[i], coarse, rel_tol=1e-9) or not np.allclose(check, coeff[i], rtol=1e-8, atol=0):
            msg = f"unresolved reference for {family} at {p}"
            raise ArithmeticError(msg)
    results: list[dict[str, object]] = []
    for draws in BUDGETS:
        samples = np.stack([replay(family, proposal, flows, seed, draws) for seed in SEEDS])
        if draws == 256:
            np.testing.assert_allclose(samples[87, :, :2], actual, rtol=2e-10, atol=0)
        for i, p in enumerate(AEPS):
            row = samples[:, i, :]
            results.append(
                {
                    "draws": draws,
                    "aep": p,
                    "expected_aep": summarize(row[:, 0], row[:, 2], p, float(coeff[i, 0]) / sqrt(draws)),
                    "predictive_q": summarize(row[:, 1], row[:, 3], flows[i], float(coeff[i, 1]) / sqrt(draws)),
                }
            )
    return {"proposal": asdict(proposal), "production_87_256": actual.tolist(), "replay": results}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "seeds": list(SEEDS),
                "gev": assess("gev"),
                "lp3": assess("lp3"),
            },
            indent=2,
            allow_nan=False,
        )
    )
