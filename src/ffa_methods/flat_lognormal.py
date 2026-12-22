"""Analytic exact-record lognormal posteriors with explicitly chosen flat measures."""

from dataclasses import dataclass, replace
from math import exp, fsum, hypot, isfinite, log, sqrt, ulp
from statistics import stdev
from typing import Literal

from scipy.optimize import brentq
from scipy.special import digamma, poch, polygamma
from scipy.stats import chi, nct, norm, t

from ffa_methods.contracts import ParameterSummary, ProbabilityKind, ResultMeaning, ResultPoint
from ffa_methods.lognormal_coordinates import log_ratio, scaled_discharge
from ffa_methods.lognormal_posterior import LOG_SD_COORDINATE, MEAN_COORDINATE

FLAT_LOCATION = "flat_location"
FLAT_LOCATION_LOG_SD = "flat_location_and_log_sd"
_SIDES: tuple[Literal["lower", "upper"], ...] = ("lower", "upper")


def flat_design_construction(*, estimated: bool) -> str:
    """Describe the log design quantile law separately from the predictive law."""
    return "Equal-tail posterior log design flow from " + ("noncentral Student t" if estimated else "Normal")


def _positive(value: float, label: str) -> float:
    if not isfinite(value) or value <= 0:
        msg = f"{label} must be representable as a finite positive value"
        raise ValueError(msg)
    return value


def flat_input_logs(flows: tuple[float, ...], reference: float, fixed_log_sd: float | None) -> tuple[float, ...]:
    """Check flat-prior data and moment requirements before evaluating an analytic posterior."""
    n = len(flows)
    if not n:
        msg = "flat location requires at least one exact observation"
        raise ValueError(msg)
    _positive(reference, "reference discharge")
    anchor = _positive(flows[0], "first peak")
    logs = tuple(log_ratio(_positive(flow, "annual peak"), anchor) for flow in flows)
    if fixed_log_sd is None:
        if n < 2 or min(logs) == max(logs):
            msg = "flat location and log-SD posterior is improper without two or more nonconstant observations"
            raise ValueError(msg)
        if n < 4:
            msg = "posterior is proper but parameter means and covariance require at least four annual peaks"
            raise ValueError(msg)
    else:
        _positive(exp(fixed_log_sd), "known log-flow SD")
    return logs


@dataclass(frozen=True, slots=True, kw_only=True)
class FlatLognormalPosterior:
    """P1 uses known log-flow SD. P2 uses sample SD and the inverse-chi posterior.

    Centre log ratios on an observed flow before estimating dispersion. The
    reference only translates the reported location, leaving predictions unchanged.
    """

    n: int
    anchor: float
    centre: float
    location: float
    scale: float
    estimated: bool
    location_sd: float
    mean_eta: float
    eta_sd: float
    mean_scale: float
    scale_sd: float

    @classmethod
    def fit(cls, flows: tuple[float, ...], reference: float, fixed_log_sd: float | None) -> "FlatLognormalPosterior":
        logs = flat_input_logs(flows, reference, fixed_log_sd)
        n, anchor = len(logs), flows[0]
        centre = fsum(logs) / n
        location = fsum((log_ratio(anchor, reference), centre))
        if fixed_log_sd is not None:
            scale = exp(fixed_log_sd)
            eta, eta_sd = fixed_log_sd, 0.0
            mean_scale, scale_sd = scale, 0.0
            second = scale * scale
        else:
            nu = n - 1
            scale = stdev(logs)
            eta = log(scale) + 0.5 * (log(nu / 2) - float(digamma(nu / 2)))
            eta_sd = 0.5 * sqrt(float(polygamma(1, nu / 2)))
            mean_scale = scale * sqrt(nu / 2) / float(poch((nu - 1) / 2, 0.5))
            second = scale * scale * nu / (nu - 2)
            scale_sd = sqrt(_positive(second - mean_scale**2, "posterior variance of log-flow SD"))
        location_sd = sqrt(_positive(second / n, "posterior location variance"))
        if max(ulp(location), ulp(centre)) > 1e-6 * location_sd:
            msg = "location or scale is unresolved at the declared log-flow coordinates"
            raise ValueError(msg)
        return cls(
            n=n,
            anchor=anchor,
            centre=centre,
            location=location,
            scale=scale,
            estimated=fixed_log_sd is None,
            location_sd=location_sd,
            mean_eta=eta,
            eta_sd=eta_sd,
            mean_scale=mean_scale,
            scale_sd=scale_sd,
        )

    def parameters(self) -> tuple[ParameterSummary, ...]:
        mean = ParameterSummary(
            name=MEAN_COORDINATE, coordinate=MEAN_COORDINATE, mean=self.location, standard_deviation=self.location_sd
        )
        if not self.estimated:
            return (mean,)
        return mean, ParameterSummary(
            name=LOG_SD_COORDINATE, coordinate=LOG_SD_COORDINATE, mean=self.mean_eta, standard_deviation=self.eta_sd
        )

    def _discharge(self, offset: float) -> float:
        return _positive(scaled_discharge(self.anchor, self.centre + offset), "lognormal discharge")

    def _design_offset(self, z: float, p: float) -> float:
        """Posterior p quantile of the log design flow relative to the sample centre."""
        if not self.estimated:
            return self.scale * z + self.location_sd * float(norm.ppf(p))
        nc = sqrt(self.n) * z
        score = float(nct.ppf(p, self.n - 1, nc))
        check = float(nct.cdf(score, self.n - 1, nc) if p <= 0.5 else nct.sf(score, self.n - 1, nc))
        tail = min(p, 1 - p)
        if not isfinite(check) or abs(check - tail) > 1e-7 * tail:
            msg = "noncentral t design limit could not be resolved"
            raise ValueError(msg)
        return self.scale / sqrt(self.n) * score

    def design_points(self, probability: float, mass: float, unit: str) -> list[ResultPoint]:
        z = float(norm.ppf(probability))
        score = float(t.ppf(probability, self.n - 1)) if self.estimated else z
        predictive = self.scale * sqrt(1 + 1 / self.n) * score
        at_mean = ResultPoint(
            meaning=ResultMeaning.QUANTILE_AT_EXPECTED_PARAMETERS,
            value=self._discharge(exp(self.mean_eta) * z),
            unit=unit,
            input_probability=probability,
            input_probability_kind=ProbabilityKind.NON_EXCEEDANCE,
        )
        points = [at_mean]
        if not self.estimated:
            points.append(
                replace(
                    at_mean,
                    meaning=ResultMeaning.POSTERIOR_MEAN_QUANTILE,
                    value=self._discharge(self.scale * z + self.location_sd**2 / 2),
                )
            )
        points.extend(
            (
                replace(
                    at_mean,
                    meaning=ResultMeaning.POSTERIOR_MEDIAN_QUANTILE,
                    value=self._discharge(self._design_offset(z, 0.5)),
                ),
                replace(
                    at_mean, meaning=ResultMeaning.POSTERIOR_PREDICTIVE_QUANTILE, value=self._discharge(predictive)
                ),
            )
        )
        tail = (1 - mass) / 2
        construction = flat_design_construction(estimated=self.estimated)
        limits = tuple(self._discharge(self._design_offset(z, p)) for p in (tail, 1 - tail))
        if not limits[0] < limits[1]:
            msg = "posterior discharge limits are unresolved"
            raise ValueError(msg)
        for side, value in zip(_SIDES, limits, strict=True):
            points.append(
                replace(
                    at_mean,
                    meaning=ResultMeaning.QUANTILE_ANALYTIC_PROBABILITY_LIMIT,
                    value=value,
                    confidence_level=mass,
                    probability_limit_side=side,
                    probability_limit_construction=construction,
                )
            )
        log_mean = fsum((log(self.anchor), self.centre, self.mean_scale * z))
        log_sd = hypot(self.location_sd, z * self.scale_sd)
        moment = replace(
            at_mean,
            meaning=ResultMeaning.LOG10_QUANTILE_POSTERIOR_MOMENT,
            value=log_mean / log(10),
            unit=f"log10({unit})",
            log10_moment_kind="mean",
        )
        points.extend((moment, replace(moment, value=log_sd / log(10), log10_moment_kind="standard_deviation")))
        return points

    def _period_score(self, residual: float, p: float) -> float:
        """Posterior quantile of (ln(q/R) - mu) / s, monotone in the return period."""
        if not self.estimated:
            return residual + float(norm.ppf(p)) / sqrt(self.n)
        # P(score <= x) = P(noncentral t(n-1, sqrt(n)*x) >= sqrt(n)*residual).
        # Bound both independent terms using the smaller tail. Their joint
        # escape probability is below either requested tail by the union bound.
        root_n = sqrt(self.n)
        nu = self.n - 1
        threshold = root_n * residual
        bound = min(p, 1 - p) / 8
        radius = float(norm.isf(bound)) / root_n
        low = residual * float(chi.ppf(bound, nu)) / sqrt(nu)
        high = residual * float(chi.isf(bound, nu)) / sqrt(nu)

        def difference(x: float) -> float:
            if p <= 0.5:
                return float(nct.sf(threshold, nu, root_n * x)) - p
            return (1 - p) - float(nct.cdf(threshold, nu, root_n * x))

        try:
            value = float(brentq(difference, min(low, high) - radius, max(low, high) + radius))
        except (ValueError, RuntimeError) as exc:
            msg = "noncentral t return period inversion failed"
            raise ValueError(msg) from exc
        error = difference(value)
        if not isfinite(error) or abs(error) > 1e-7 * min(p, 1 - p):
            msg = "noncentral t return period limit could not be resolved"
            raise ValueError(msg)
        return value

    def probability_points(self, q: float, mass: float, unit: str) -> list[ResultPoint]:
        residual = (log_ratio(q, self.anchor) - self.centre) / self.scale
        score = residual / sqrt(1 + 1 / self.n)
        if self.estimated:
            cdf, sf = float(t.cdf(score, self.n - 1)), float(t.sf(score, self.n - 1))
        else:
            cdf, sf = float(norm.cdf(score)), float(norm.sf(score))
        _positive(cdf, "expected non-exceedance probability")
        _positive(sf, "expected AEP")
        point = ResultPoint(
            meaning=ResultMeaning.EXPECTED_NON_EXCEEDANCE_PROBABILITY,
            value=cdf,
            unit="probability",
            input_discharge=q,
            input_discharge_unit=unit,
        )
        period = replace(
            point,
            meaning=ResultMeaning.RETURN_PERIOD_FROM_EXPECTED_AEP,
            value=_positive(1 / sf, "return period"),
            unit="years",
        )
        points = [point, replace(point, meaning=ResultMeaning.EXPECTED_ANNUAL_EXCEEDANCE_PROBABILITY, value=sf), period]
        construction = "Equal-tail posterior reciprocal survival from " + (
            "noncentral Student t inversion" if self.estimated else "Normal"
        )
        tail = (1 - mass) / 2
        for side, p in zip(_SIDES, (tail, 1 - tail), strict=True):
            survival = _positive(float(norm.sf(self._period_score(residual, p))), "component survival")
            points.append(
                replace(
                    period,
                    meaning=ResultMeaning.RETURN_PERIOD_ANALYTIC_PROBABILITY_LIMIT,
                    value=_positive(1 / survival, "return period limit"),
                    confidence_level=mass,
                    probability_limit_side=side,
                    probability_limit_construction=construction,
                )
            )
        return points
