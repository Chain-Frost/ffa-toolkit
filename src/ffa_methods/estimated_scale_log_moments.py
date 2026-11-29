"""Centered natural-log design moment enclosures for the tilted Gaussian reference."""

from dataclasses import dataclass
from decimal import Decimal, DecimalException

from ffa_methods.censored_reference import (
    CensoredReferenceError,
    ReferenceBounds,
    _Arithmetic,  # pyright: ignore[reportPrivateUsage]
    _point,  # pyright: ignore[reportPrivateUsage]
)


@dataclass(frozen=True, slots=True)
class CenteredLogMoment:
    """H = mu + z exp(eta) - center, or H squared, with certified score z."""

    center: ReferenceBounds
    score: ReferenceBounds
    squared: bool

    def integrand(self, a: _Arithmetic, mu: ReferenceBounds, sigma: ReferenceBounds) -> ReferenceBounds:
        value = a.sub(mu, self.center)
        if self.score.lower != 0 or self.score.upper != 0:
            value = a.add(value, a.mul(self.score, sigma))
        return a.square(value) if self.squared else value

    def omitted_tail(
        self,
        a: _Arithmetic,
        mean: tuple[ReferenceBounds, ReferenceBounds],
        variance: tuple[ReferenceBounds, ReferenceBounds],
        mass: ReferenceBounds,
    ) -> ReferenceBounds:
        """Cauchy-Schwarz bound with full tilted Gaussian marginal moments."""
        # E[(mu-center)^2] or E[(mu-center)^4]. No independence
        # between mu and eta is required for the pointwise power inequality.
        shifted = a.square(a.sub(mean[0], self.center))
        location = a.add(shifted, variance[0])
        power = 2
        score_power = a.square(self.score)
        if self.squared:
            power = 4
            location = a.add(
                a.add(a.square(shifted), a.mul(_point(6), a.mul(shifted, variance[0]))),
                a.mul(_point(3), a.square(variance[0])),
            )
            score_power = a.square(score_power)
        second_moment = location
        if score_power.upper > 0:
            exponent = a.add(a.mul(_point(power), mean[1]), a.mul(_point(power**2 // 2), variance[1]))
            scale = a.mul(score_power, a.exp(exponent))
            second_moment = a.mul(_point(2 ** (power - 1)), a.add(location, scale))
        upper = a.sqrt(a.mul(second_moment, mass)).upper
        return ReferenceBounds(Decimal(0) if self.squared else upper.copy_negate(), upper)


def centered_log10_sd_reference(mean_residual: ReferenceBounds, second_residual: ReferenceBounds) -> ReferenceBounds:
    """Enclose SD(log10 Q) from moments of the same centered natural-log quantity."""
    if second_residual.lower < 0:
        msg = "centered second-moment enclosure must be nonnegative"
        raise CensoredReferenceError(msg)
    a = _Arithmetic()
    try:
        variance = a.sub(second_residual, a.square(mean_residual))
        if variance.upper <= 0:
            msg = "positive centered log variance is not established"
            raise CensoredReferenceError(msg)
        nonnegative = ReferenceBounds(max(Decimal(0), variance.lower), variance.upper)
        return a.div(a.sqrt(nonnegative), a.ln(_point(10)))
    except DecimalException as exc:
        msg = "centered log10 standard-deviation enclosure unresolved"
        raise CensoredReferenceError(msg) from exc
