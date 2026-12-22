"""Opt-in calibration of mixed-exposure MCSE against two-dimensional Gaussian quadrature."""

import json
import platform
from dataclasses import dataclass
from hashlib import sha256
from math import log, pi, sqrt
from random import Random

import numpy as np
import scipy
from scipy.optimize import brentq
from scipy.special import gammainc, gammaincc, roots_hermitenorm

from ffa_methods.contracts import ResultMeaning
from ffa_methods.deterministic_workflow import calculate_from_bytes
from scripts.assess_tail_precision import EXAMPLES, SEEDS, Array, Family, summarize

DIGESTS = {
    "gev": "6972e887c971cb280b11c6375ab69d344756baaea810e8028f80d8d4c0df5c92",
    "gev-settings": "c7f0ffccabfc45e650a311a0625b3704ff9f38dbba3a215754f8cc5328e01188",
    "lp3": "009684c636affe6726581c06c0164f287ab5c5ed8a8221d9e3e0558fe3e2b5c7",
    "lp3-settings": "3a2a63d8f4dc299e8d9bbca1631d53fe9a6dbaf37d4015dcbdd931ac6526d9b7",
}
CASES: tuple[tuple[Family, float], ...] = (("gev", -0.2), ("gev", 0.2), ("lp3", -1.0), ("lp3", 1.0))
QUANTITIES = ("expected_aep_at_18", "predictive_q_1pct", "predictive_q_0.1pct")


def example(key: str) -> bytes:
    raw = (EXAMPLES / f"classified-exposure-{key}.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != DIGESTS[key]:
        msg = f"recheck the mixed-exposure calculation for {key}"
        raise ValueError(msg)
    return raw


@dataclass(frozen=True)
class Components:
    family: Family
    shape: float
    location: Array
    scale: Array

    def law(self, q: float) -> tuple[Array, Array, Array]:
        """Return CDF, direct survival and density per m³/s on and outside support."""
        if self.family == "gev":
            t = 1 + self.shape * (q - self.location) / self.scale
            safe = np.where(t > 0, t, 1.0)
            intensity = safe ** (-1 / self.shape)
            cdf = np.exp(-intensity)
            sf = -np.expm1(-intensity)
            density = cdf * intensity / (self.scale * safe)
        else:
            x = np.maximum(0, 4 + 2 * self.shape * (log(q / 10) - self.location) / self.scale)
            lower = np.asarray(gammainc(4.0, x), dtype=np.float64)
            upper = np.asarray(gammaincc(4.0, x), dtype=np.float64)
            density = np.exp(-x) * x**3 / (3 * self.scale * q)
            return (lower, upper, density) if self.shape > 0 else (upper, lower, density)
        return (
            np.where(t > 0, cdf, float(self.shape < 0)),
            np.where(t > 0, sf, float(self.shape > 0)),
            np.where(t > 0, density, 0.0),
        )

    def likelihood(self) -> Array:
        low, left, exact, threshold, right, high, dated = (self.law(q) for q in (7, 8, 9, 10, 11, 12, 14))
        annual = exact[2] * left[0] * right[1] * (high[0] - low[0])
        grouped = 3 * exact[0] ** 2 * exact[1]
        historical = dated[2] * 3 * threshold[0] ** 2 * threshold[1]
        return annual * grouped * historical

    def estimate(self, mass: Array, *, sampled: bool) -> Array:
        """Each pair holds a point and either its plug-in MCSE or population coefficient."""
        ratio = self.likelihood()
        normalizer = float(mass @ ratio)
        if not np.isfinite(normalizer) or normalizer <= 0 or np.any(ratio < 0):
            msg = "unresolved mixed-exposure likelihood"
            raise ValueError(msg)
        ratio /= normalizer
        weights = mass * ratio
        if sampled and (weights @ weights > 1 / 40 or weights.max() > 0.08):
            msg = "mixed-exposure replay failed the weight gate"
            raise ValueError(msg)
        multiplier = weights if sampled else ratio * np.sqrt(mass)

        def point(q: float, *, predictive: bool) -> tuple[float, float]:
            _, tail, density = self.law(q)
            mean = float(weights @ tail)
            se = float(np.linalg.norm(multiplier * (tail - mean)))
            return (q, se / float(weights @ density)) if predictive else (mean, se)

        def residual(q: float, aep: float) -> float:
            return float(weights @ self.law(q)[1]) - aep

        rows = [point(18, predictive=False)]
        for aep in (0.01, 0.001):
            q = float(brentq(residual, 1, 300, args=(aep,), xtol=1e-12))
            rows.append(point(q, predictive=True))
        return np.array(rows)


def components(family: Family, shape: float, u: Array, v: Array) -> Components:
    """Transform independent standard normals into the supplied correlated prior/proposal."""
    if (family, shape) not in CASES:
        msg = "unsupported mixed-exposure benchmark"
        raise ValueError(msg)
    location, base = (10 + 0.8 * u, 3.0) if family == "gev" else (0.1 * u, 0.4)
    return Components(family, shape, location, base * np.exp(0.15 * (0.3 * u + sqrt(0.91) * v)))


def reference(family: Family, shape: float, order: int) -> Array:
    nodes, weights = roots_hermitenorm(order)
    model = components(family, shape, np.repeat(nodes, order), np.tile(nodes, order))
    return model.estimate(np.outer(weights, weights).ravel() / (2 * pi), sampled=False)


def replay(family: Family, shape: float, seed: int, draws: int) -> Array:
    rng = Random(seed)  # noqa: S311 - seeded scientific replay
    u, v = np.array([(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(draws)]).T
    return components(family, shape, u, v).estimate(np.full(draws, 1 / draws), sampled=True)


def production(family: Family, shape: float) -> Array:
    config = json.loads(example(f"{family}-settings"))
    config["fixed_shape"] = shape
    config["precision"] = {"mode": "approximate_mcse"}
    config["sampling"].update(draw_count=512, minimum_effective_size=40, maximum_single_weight=0.08)
    config["outputs"].update(non_exceedance_probabilities=[0.99, 0.999], discharges=[18])
    result, settings = calculate_from_bytes(example(family), json.dumps(config).encode())
    rows: list[tuple[float, float]] = []
    for meaning in (ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE):
        for point in result.values:
            if point.meaning == meaning:
                if settings["precision_status"] != "approximate_mcse" or point.approximate_mcse is None:
                    msg = "missing production MCSE"
                    raise ValueError(msg)
                rows.append((point.value, point.approximate_mcse))
    return np.array(rows)


def assess(family: Family, shape: float) -> dict[str, object]:
    target = reference(family, shape, 320)
    np.testing.assert_allclose(reference(family, shape, 192), target, rtol=1e-5, atol=0)
    actual = production(family, shape)
    results: list[dict[str, object]] = []
    for draws in (512, 2048):
        samples = np.stack([replay(family, shape, seed, draws) for seed in SEEDS])
        if draws == 512:
            np.testing.assert_allclose(samples[SEEDS.index(87)], actual, rtol=2e-10, atol=0)
        for i, name in enumerate(QUANTITIES):
            stats = summarize(
                samples[:, i, 0], samples[:, i, 1], float(target[i, 0]), float(target[i, 1]) / sqrt(draws)
            )
            results.append({"draws": draws, "quantity": name, **stats})
    return {"family": family, "shape": shape, "production_87_512": actual.tolist(), "replay": results}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "seeds": list(SEEDS),
                "cases": [assess(*case) for case in CASES],
            },
            indent=2,
            allow_nan=False,
        )
    )
