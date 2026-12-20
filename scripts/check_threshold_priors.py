"""Independent synthetic calculations for issue 63. No Toolkit imports or file I/O."""

import math
from collections.abc import Callable

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import gamma, nct, norm, t


def integral(function: Callable[[float], float], lower: float, upper: float) -> float:
    return float(quad(function, lower, upper, epsabs=1e-12, epsrel=1e-11)[0])


def check(result: float, target: float) -> None:
    if not math.isclose(result, target, rel_tol=2e-9, abs_tol=2e-10):
        message = f"{result} disagrees with {target}"
        raise ArithmeticError(message)


def flat_location() -> None:
    """Compare the known-scale predictive inverse against likelihood quadrature."""
    observations = (-0.75, -0.75, 0.25, 1.25, 1.25)
    log_sd = 1.2
    log_q = 0.25 + log_sd * math.sqrt(1.2) * float(norm.isf(0.01))

    def likelihood(mu: float) -> float:
        return math.exp(-0.5 * sum(((y - mu) / log_sd) ** 2 for y in observations))

    mass = integral(likelihood, -math.inf, math.inf)
    tail = integral(lambda mu: likelihood(mu) * float(norm.sf((log_q - mu) / log_sd)), -math.inf, math.inf)
    check(tail / mass, 0.01)
    print(f"P1 predictive 1% = {math.exp(log_q):.10g}")


def flat_location_log_scale(n: int) -> None:
    """Integrate over inverse SD after analytically integrating out location."""
    # Log sample mean 0.25, unbiased sample variance 1 for each n.
    nu = n - 1
    z = float(norm.isf(0.01))
    predictive = 0.25 + math.sqrt(1 + 1 / n) * float(t.isf(0.01, nu))
    design = 0.25 + float(nct.ppf(0.95, nu, math.sqrt(n) * z)) / math.sqrt(n)

    def density(u: float) -> float:
        return u ** (nu - 1) * math.exp(-nu * u**2 / 2)

    mass = integral(density, 0, math.inf)

    def mixture_cdf(slope: float, shift: float) -> float:
        return integral(lambda u: density(u) * float(norm.cdf(slope * u - shift)), 0, math.inf) / mass

    check(mixture_cdf((predictive - 0.25) / math.sqrt(1 + 1 / n), 0.0), 0.99)
    check(mixture_cdf((design - 0.25) * math.sqrt(n), math.sqrt(n) * z), 0.95)
    print(f"P2 n={n} predictive 1% log Q = {predictive:.10g}, posterior design 95th percentile log Q = {design:.10g}")


def positive_threshold(skew: int) -> None:
    """Integrate over location for fixed p0=1/4, q0=R=1, s=1, independent N(0,1) location."""
    observations = (0.25, 0.75, 1.25)

    # For skew +/-1, the centred log variate is +/- (Gamma(4, scale=0.5) - 2).
    def pdf(x: float) -> float:
        if skew == 0:
            return float(norm.pdf(x))
        return float(gamma.pdf(2 + skew * x, 4, scale=0.5))

    def survival(x: float) -> float:
        if skew == 0:
            return float(norm.sf(x))
        if skew == 1:
            return float(gamma.sf(2 + x, 4, scale=0.5))
        return float(gamma.cdf(2 - x, 4, scale=0.5))

    for mu in (-0.5, 0.5):
        upper = mu + 2 if skew < 0 else math.inf
        check(0.25 + 0.75 * integral(lambda y, m=mu: pdf(y - m), 0, upper) / survival(-mu), 1.0)

    lower = max(observations) - 2 if skew == -1 else -12.0
    upper = min(observations) + 2 if skew == 1 else 12.0

    def posterior(mu: float) -> float:
        return float(norm.pdf(mu)) * math.prod(pdf(y - mu) / survival(-mu) for y in observations)

    mass = integral(posterior, lower, upper)
    mean = integral(lambda mu: mu * posterior(mu), lower, upper) / mass

    def predictive_tail(y: float) -> float:
        def integrand(mu: float) -> float:
            return posterior(mu) * survival(y - mu) / survival(-mu)

        return 0.75 * integral(integrand, lower, upper) / mass

    check(predictive_tail(0.0), 0.75)
    design = float(brentq(lambda y: predictive_tail(y) - 0.10, 0.0, 4.0))
    check_threshold_result(skew, mean, predictive_tail(1.0), math.exp(design))


def check_threshold_result(skew: int, mean: float, tail_at_e: float, discharge: float) -> None:
    # Separate Pearson III / 1,200-point Gauss-Legendre calculation (see specification).
    expected = {
        0: (-0.14148087372287, 0.23346984417110, 4.6912080305313),
        1: (-0.19486375292385, 0.26791503388771, 6.1125556627829),
        -1: (0.16479411040932, 0.24421575614122, 4.1096802808643),
    }
    for actual, target in zip((mean, tail_at_e, discharge), expected[skew], strict=True):
        check(actual, target)
    print(f"T2 g={skew} mean mu = {mean:.10g}, expected AEP at e = {tail_at_e:.10g}, predictive 10% = {discharge:.10g}")


if __name__ == "__main__":
    flat_location()
    for size in (2, 3, 4, 5, 20):
        flat_location_log_scale(size)
    for shape in (0, 1, -1):
        positive_threshold(shape)
