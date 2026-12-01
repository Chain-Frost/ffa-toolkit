"""Independent defining-law reference cross-check for #107 and #112.

Validation only. No imports from ffa_methods. Frozen before execution.
Run with Windows CPython 3.11 and mpmath 1.3.0.
"""
import json
import platform
import sys
from functools import lru_cache

import mpmath as mp

SOURCE_107 = "ae070e7f6941151b0054f8f295aa9b74262c9055"
SOURCE_112 = "364696299b281db67ba60985e315642018357282"
CASES = (
    {
        "shape": 0.2,
        "variance": 0.0256,
        "normalizer": "0.00652467958021758728378143762192497103144599917795",
        "predictive": (
            (0.2, "1.459183637826883468070552062197637310163527534103115338"),
            (0.99, "16.8155870674174940325936002008820197733622325696303603"),
        ),
        "design": (
            "12.93176470291739733416164383385047",
            "16.339886116397155577899069593911213",
            "20.742307936355314310870269249662719",
        ),
        "q": 4.0,
        "period": ("2.812367018537559060022886285623442", "5.0073152737840176898286156473190484"),
        "atom": "0",
    },
    {
        "shape": -0.5,
        "variance": 0.8**2,
        "normalizer": "0.00931633313519623888905937900659680235812981652402",
        "predictive": ((0.8, "4.02903362704387158043164153505969548810228898246999988"),),
        "design": (
            "3.9632578120333258201913024511492567",
            "5.6738520396016259243270427702037613",
            "9.9808549945877036532347643206749978",
        ),
        "q": 8.0,
        "period": ("11.222476914174122787937302022272866", None),
        "atom": "0.79158149490675496300507271947737199",
    },
)

# Cross-check precision is not a change to any production precision criterion.
# Check the reference level at the supplied decimal target and strict probability
# orientation at +/- 1e-10 max(1, |value|). Compare two independent refinements.
LEVEL_ERROR = "1e-22"
REFINEMENT_ERROR = "1e-22"
RELATIVE_BRACKET = "1e-10"


def solve_case(case, digits, extent):
    with mp.workdps(digits):
        xi = mp.mpf(case["shape"])
        mu = mp.mpf(0.6931471805599453)
        sigma = mp.sqrt(mp.mpf(case["variance"]))
        a = mp.mpf(1.0)
        exact = mp.mpf(3.2)
        left = mp.mpf(3.8)
        right = mp.mpf(2.8)
        lo = mp.mpf(2.7)
        hi = mp.mpf(4.1)
        radius = mp.mpf(extent)
        normal_constant = 1 / mp.sqrt(2 * mp.pi)

        def survival(q, s):
            if q <= a:
                return mp.mpf(1)
            z = (q - a) / s
            if xi < 0 and 1 + xi * z <= 0:
                return mp.mpf(0)
            return mp.exp(-mp.log1p(xi * z) / xi)

        @lru_cache(maxsize=40000)
        def weighted(u):
            s = mp.exp(mu + sigma * u)
            z = (exact - a) / s
            if xi < 0 and 1 + xi * z <= 0:
                return mp.mpf(0)
            # Dimensionless exact-density factor, twice for the labelled tie.
            density = z * mp.exp((-1 / xi - 1) * mp.log1p(xi * z))
            factors = (
                density**2,
                1 - survival(left, s),
                survival(right, s),
                survival(lo, s) - survival(hi, s),
            )
            return normal_constant * mp.exp(-u * u / 2) * mp.fprod(factors)

        def crossing(q):
            return (mp.log(-xi * (q - a)) - mu) / sigma

        fixed_breaks = [mp.mpf(x) for x in (-8, -4, 0, 4, 8)]
        if xi < 0:
            fixed_breaks += [crossing(q) for q in (exact, left, right, lo, hi)]

        def integrate(f, lower, upper, extra=()):
            l = max(-radius, lower)
            h = min(radius, upper)
            if l >= h:
                return mp.mpf(0)
            points = sorted({l, h, *(x for x in (*fixed_breaks, *extra) if l < x < h)})
            return mp.quad(f, points, method="tanh-sinh")

        z = integrate(weighted, -radius, radius)
        tail = mp.erfc(radius / mp.sqrt(2))
        assert z > 0
        assert abs(z - mp.mpf(case["normalizer"])) <= mp.mpf(LEVEL_ERROR)
        values = {"normalizer": z, "omitted_prior_mass": tail}

        def predictive(q):
            cuts = (crossing(q),) if xi < 0 else ()
            def numerator(u):
                return weighted(u) * survival(q, mp.exp(mu + sigma * u))
            return 1 - integrate(numerator, -radius, radius, cuts) / z

        def design(q):
            p = mp.mpf(0.99)
            c = mp.expm1(-xi * mp.log1p(-p)) / xi
            u = (mp.log((q - a) / c) - mu) / sigma
            return integrate(weighted, -radius, u) / z

        query = mp.mpf(case["q"])

        def period(t):
            c = mp.expm1(xi * mp.log(t)) / xi
            u = (mp.log((query - a) / c) - mu) / sigma
            return integrate(weighted, u, radius) / z

        def check(label, target, level, cdf):
            value = mp.mpf(target)
            target_level = mp.mpf(level)
            eps = mp.mpf(RELATIVE_BRACKET) * max(1, abs(value))
            mid = cdf(value)
            lower = cdf(value - eps)
            upper = cdf(value + eps)
            assert abs(mid - target_level) <= mp.mpf(LEVEL_ERROR), (label, mid, target_level)
            assert lower < target_level < upper, (label, lower, target_level, upper)
            # Tail omission is small relative to both strict orientation margins.
            tail_error = 2 * tail / z
            assert min(target_level - lower, upper - target_level) > tail_error
            values[label + ":cdf"] = mid
            values[label + ":lo"] = lower
            values[label + ":hi"] = upper

        for p, target in case["predictive"]:
            check(f"predictive:{p}", target, p, predictive)

        central_mass = 0.9
        lower_level = (1.0 - central_mass) / 2.0
        upper_level = 1.0 - lower_level
        for level, target in zip((lower_level, 0.5, upper_level), case["design"], strict=True):
            check(f"design:{level}", target, level, design)

        atom = integrate(weighted, -radius, crossing(query)) / z if xi < 0 else mp.mpf(0)
        assert abs(atom - mp.mpf(case["atom"])) <= mp.mpf(LEVEL_ERROR)
        values["infinity_mass"] = atom
        for level, target in zip((lower_level, upper_level), case["period"], strict=True):
            # Exact complement of stored level, not a second rounded float subtraction.
            complement = 1 - mp.mpf(level)
            if target is None:
                assert atom - 2 * tail / z > complement
                values[f"period:{level}:infinity_margin"] = atom - complement
            else:
                assert atom + 2 * tail / z < complement
                check(f"period:{level}", target, level, period)

        print(json.dumps({
            "shape": case["shape"],
            "digits": digits,
            "extent": extent,
            "values": {key: mp.nstr(value, 38) for key, value in values.items()},
        }), flush=True)
        weighted.cache_clear()
        return values


def main():
    assert platform.system() == "Windows"
    assert sys.version_info[:2] == (3, 11)
    assert mp.__version__ == "1.3.0"
    print(json.dumps({
        "source_107": SOURCE_107,
        "source_112": SOURCE_112,
        "python": sys.version,
        "platform": platform.platform(),
        "mpmath": mp.__version__,
        "tied_exact": float(3.2).hex(),
        "left": float(3.8).hex(),
        "right": float(2.8).hex(),
        "interval": [float(2.7).hex(), float(4.1).hex()],
        "prior_mean": float(0.6931471805599453).hex(),
        "variance": [float(case["variance"]).hex() for case in CASES],
    }), flush=True)
    for case in CASES:
        first = solve_case(case, 45, 12)
        second = solve_case(case, 60, 16)
        with mp.workdps(65):
            assert first.keys() == second.keys()
            keys = [key for key in first if key != "omitted_prior_mass"]
            max_difference = max(abs(first[key] - second[key]) for key in keys)
            assert max_difference <= mp.mpf(REFINEMENT_ERROR)
            print("REFINEMENT", case["shape"], mp.nstr(max_difference, 20), flush=True)
    print("PASS: 3 predictive roots; 6 design limits/medians; 3 finite period limits; "
          "2 infinity masses and 1 structural infinite period limit; both refinements.")


if __name__ == "__main__":
    main()
