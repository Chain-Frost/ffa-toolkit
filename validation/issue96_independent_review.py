"""Validation-only independent review of the frozen #111 numerical payload.

Use exact binary64 inputs and independent mpmath defining laws, not existing
Toolkit regression constants. The source under review is checked out separately.
"""
import json
import math
import platform
import random
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy
import scipy

SOURCE = "d095482ba42721715fd8bc6b7f7b379afac2c8c9"
ROOT = Path(__file__).resolve().parents[1]
CANDIDATE = ROOT / "review-source"
assert platform.system() == "Windows" and sys.version_info[:2] == (3, 11)
assert subprocess.check_output(
    ["git", "-C", str(CANDIDATE), "rev-parse", "HEAD"], text=True
).strip() == SOURCE
sys.path.insert(0, str(CANDIDATE / "src"))

from ffa_methods.distributions import LogCoordinates, Lognormal
from ffa_methods.lognormal_coordinates import centered_log_coordinate, normal_score, scaled_discharge
from ffa_methods.bayesian_outputs import ImportanceParticles, quantile_outputs
from ffa_methods.contracts import EvidenceStatus, RunProvenance
from ffa_methods.importance_precision import _admit, _centered_sd_sample, PrecisionPlan
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.importance_estimated_reference import EstimatedScaleKind, EstimatedScaleRequest
from ffa_methods.lognormal_posterior import (
    MEAN_COORDINATE, LOG_SD_COORDINATE, SOURCE_CLASSIFICATION, bind_exact_lognormal_csv,
)
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode, PriorEvidenceError

assert mp.__version__ == "1.3.0"
print(json.dumps({"source": SOURCE, "python": sys.version, "platform": platform.platform(),
                  "mpmath": mp.__version__, "numpy": numpy.__version__, "scipy": scipy.__version__}), flush=True)
failures = []
counts = {}
findings = {}


def verify(group, ok, label, actual=None, expected=None):
    counts[group] = counts.get(group, 0) + 1
    if not ok:
        failure = {"group": group, "case": label, "actual": str(actual), "expected": str(expected)}
        failures.append(failure)
        print("UNEXPECTED", json.dumps(failure), flush=True)


def rounded(x):
    # Decimal string -> correctly rounded binary64, avoiding direct mpf
    # conversion double-rounding in the subnormal region.
    return float(mp.nstr(x, mp.mp.dps))


def within_ulps(actual, expected, limit):
    if not math.isfinite(actual) or not math.isfinite(expected):
        return actual == expected
    return abs(actual - expected) <= limit * math.ulp(expected)


def exact_z(r, q, mu, eta):
    return (mp.log(mp.mpf(q) / mp.mpf(r)) - mp.mpf(mu)) / mp.exp(mp.mpf(eta))


def score(p):
    small = min(mp.mpf(p), 1 - mp.mpf(p))
    return (-1 if p < 0.5 else 1) * mp.sqrt(2) * mp.erfinv(1 - 2 * small)


def law_values(r, q, mu, eta):
    z = exact_z(r, q, mu, eta)
    f, s = mp.erfc(-z / mp.sqrt(2)) / 2, mp.erfc(z / mp.sqrt(2)) / 2
    return tuple(rounded(v) for v in
                 (f, s, mp.log(f), mp.log(s),
                  -z*z/2 - mp.log(2*mp.pi)/2 - mp.mpf(eta) - mp.log(mp.mpf(q))))


def direct_checks():
    # The six reported vectors: recompute their defining laws, not test constants.
    cases = (
        (100.0, math.nextafter(100.0, math.inf), 0.0, math.log(1e-16)),
        (1e100, math.nextafter(1e100, math.inf), 0.0, math.log(1e-16)),
        (1.0, 2.0, math.log(2.0), math.log(1e-16)),
        (5e-324, 1e308, 1453.0, 0.0),
        (1.0, 1.0, 5e-324, -745.05),
        (1.0, 1.0, 38.0, 0.0),
    )
    for i, (r, q, mu, eta) in enumerate(cases):
        with mp.workdps(480):
            expected = law_values(r, q, mu, eta)
        with mp.workdps(800):
            refined = law_values(r, q, mu, eta)
        verify("direct-reference-refinement", expected == refined, i, expected, refined)
        law = Lognormal(LogCoordinates(mu, eta, reference_discharge=r))
        actual = (law.cdf(q), law.sf(q), law.logcdf(q), law.logsf(q), law.logpdf(q))
        for j, (value, target) in enumerate(zip(actual, refined, strict=True)):
            limit = 2 if j == 4 else 1 if abs(target) < 1e-307 else 8
            verify("direct-law", within_ulps(value, target, limit), (i, j), value.hex(), target.hex())

    # A new independent seeded selection, including adjacent flows and
    # cancellation against a rounded exact log-ratio. Reference refinement
    # is checked separately from the source's rounded coordinate.
    rng = random.Random(960207)
    exponents = (-1022, -997, -330, -1, 0, 1, 333, 997, 1022)
    etas = (-745.05, -690.0, math.log(1e-16), -0.25, 0.0, math.log(1e16), 709.0)
    for i in range(72):
        r = math.ldexp(1 + rng.random(), exponents[i % len(exponents)])
        q = (math.nextafter(r, math.inf) if i % 3 == 0 else
             r if i % 3 == 1 else math.ldexp(1 + rng.random(), exponents[(i * 5 + 2) % len(exponents)]))
        with mp.workdps(440):
            lr = rounded(mp.log(mp.mpf(q) / mp.mpf(r)))
        mu = lr if i % 4 == 0 else math.nextafter(lr, math.inf) if i % 4 == 1 else 0.0 if i % 4 == 2 else -0.5
        eta = etas[i % len(etas)]
        with mp.workdps(160):
            expected = rounded(exact_z(r, q, mu, eta))
        with mp.workdps(440):
            refined = rounded(exact_z(r, q, mu, eta))
        verify("coordinate-reference-refinement", expected == refined, i, expected, refined)
        try:
            actual = centered_log_coordinate(q, r, mu, eta)
            verify("coordinate-key", actual == refined, i, actual.hex(), refined.hex())
        except ArithmeticError as error:
            verify("coordinate-key", False, i, error, refined.hex())


def inverse_checks():
    ps = (math.nextafter(0.0, 1.0), 1e-250, 1e-100, 1e-12, 0.125,
          math.nextafter(0.5, 0.0), 0.5, math.nextafter(0.5, 1.0), 0.75, 0.9,
          0.9999, math.nextafter(1.0, 0.0))
    rs = (1.0, 1e-300, 1e300, 5e-324, 1e308, 100.0)
    etas = (0.0, math.log(1e16), -270.0, -745.05, -0.2, 709.0)
    max_relative = mp.mpf(0)
    for i, p in enumerate(ps):
        with mp.workdps(720):
            first = score(p)
        with mp.workdps(840):
            z = score(p)
            if z:
                verify("score-reference-refinement", abs(first-z) <= abs(z)*mp.mpf("1e-365"), i,
                       mp.nstr(abs(first-z)/abs(z), 12), "1e-365")
            else:
                verify("score-reference-refinement", first == 0, i, first, 0)
            actual_score = normal_score(p)
            relative = abs(mp.mpf(str(actual_score))-z)/abs(z) if z else abs(mp.mpf(str(actual_score)))
            max_relative = max(relative, max_relative)
            verify("normal-score", relative <= mp.mpf("1e-340"), i, mp.nstr(relative, 12), "1e-340")
            r, eta = rs[i % len(rs)], etas[i % len(etas)]
            mu = rounded(-mp.exp(mp.mpf(eta))*z) if i % 2 else (0.0 if i % 4 == 0 else -745.05)
            affine = mp.mpf(mu) + mp.exp(mp.mpf(eta))*z
            if affine > 1500:
                expected = math.inf
            elif affine < -1500:
                expected = 0.0
            else:
                expected = rounded(mp.mpf(r)*mp.exp(affine))
            actual = scaled_discharge(r, mu, eta=eta, score=actual_score)
            verify("scaled-inverse-key", actual == expected, i, actual.hex(), expected.hex())
    print("SCORE_MAX_RELATIVE", mp.nstr(max_relative, 18), flush=True)
    for r, mu in ((1.0, -745.05), (1e100, 0.0), (5e-324, 1450.0), (1e308, -1450.0)):
        with mp.workdps(440):
            expected = rounded(mp.mpf(r)*mp.exp(mp.mpf(mu)))
        law = Lognormal(LogCoordinates(mu, 0.0, reference_discharge=r))
        verify("median-key", law.ppf(0.5) == expected and law.isf(0.5) == expected, (r, mu), law.ppf(0.5), expected)


def provenance():
    return RunProvenance(compatibility_profile="independent review", method_id="synthetic",
                         method_version="review", package_version="review",
                         evidence_status=EvidenceStatus.OBSERVED_ARTIFACT)


def particles(draws):
    return ImportanceParticles(coordinates=(MEAN_COORDINATE, LOG_SD_COORDINATE), draws=draws,
                               log_likelihood=(0.0,)*len(draws), log_prior=(0.0,)*len(draws),
                               log_proposal=(0.0,)*len(draws), provenance=provenance(),
                               proposal_description="independent equal masses",
                               random_stream_description="fixed synthetic coordinates")


def conjugate_checks():
    eta = math.log(1e-16)
    v0 = 1e-32
    for r in (100.0, 1e100):
        q = math.nextafter(r, math.inf)
        raw = f"Year,AMS\n2000,{r:.17g}\n2001,{q:.17g}\n".encode()
        prior = JointGaussianPrior(coordinates=(MEAN_COORDINATE,), means=(0.0,), covariance=((v0,),),
                                   source="synthetic", mode=LegacyPriorMode.SUPPLIED)
        model = bind_exact_lognormal_csv(raw, source="independent reference",
                  discharge_unit="m3/s", year_definition="calendar year",
                  source_classification=SOURCE_CLASSIFICATION, reference_discharge=r,
                  fixed_log_sd=eta, prior=prior)
        prop = ExplicitNormalProposal(coordinates=model.coordinates, means=(0.0,), covariance=((v0,),),
                                      source="independent synthetic prior proposal")
        plan = PrecisionPlan(primary=ExplicitSamplingControls(draw_count=100, random_seed=51,
                                 minimum_effective_size=10, maximum_single_weight=0.2),
                             audit_seeds=(52, 53), maximum_total_draws=300,
                             maximum_scalar_evaluations=120000, alpha=0.05, minimum_side_count=8,
                             minimum_side_ess=8.0, maximum_log_ratio=8.0,
                             criterion_source="independent conjugate reference only")
        admission = _admit(model, prop, plan)
        with mp.workdps(480):
            s = mp.exp(mp.mpf(eta))
            v = 1 / (1/mp.mpf(v0) + 2/(s*s))
            m = v*mp.log(mp.mpf(q)/mp.mpf(r))/(s*s)
            expected = rounded(mp.erfc((mp.log(mp.mpf(q)/mp.mpf(r))-m)/mp.sqrt(2*(v+s*s)))/2)
            expected_mean, expected_var = rounded(m), rounded(v)
        actual = admission.probability(q, survival=True)
        verify("conjugate-mean", admission.mean == expected_mean, r, admission.mean, expected_mean)
        verify("conjugate-variance", admission.variance == expected_var, r, admission.variance, expected_var)
        verify("conjugate-survival", within_ulps(actual, expected, 8), r, actual, expected)
        print("CONJUGATE", json.dumps({"R": r, "expected_aep": expected, "actual": actual}), flush=True)

    for location, first, second, p in ((100.0,-270.0,-271.0,0.75), (1e20,-260.0,-261.0,0.25)):
        ps = particles(((location, first),(location,second)))
        request = EstimatedScaleRequest(kind=EstimatedScaleKind.CENTERED_LOG_MEAN,
                                       argument=location, non_exceedance=p)
        result = _centered_sd_sample(ps, request)
        with mp.workdps(480):
            z = score(p)
            a, b = mp.exp(mp.mpf(first))*z, mp.exp(mp.mpf(second))*z
            expected_residuals = (rounded(a),rounded(b))
            expected_sd = rounded(abs(a-b)/(2*mp.log(10)))
        verify("centered-residual-keys", result.integrands[0] == expected_residuals,
               (location,p), result.integrands[0], expected_residuals)
        verify("centered-sd", within_ulps(result.estimate, expected_sd, 4),
               (location,p), result.estimate, expected_sd)


def separate_findings():
    # Known no-op source-coordinate identity regression. Record, not silently
    # mark the whole candidate as scientifically accepted.
    m = 1.5 + 2 * 2**-52
    coordinates = LogCoordinates(m, 0.0, base=4.0, reference_discharge=7.0)
    result = coordinates.with_reference(7.0)
    findings["unchanged_reference"] = {
        "base_log": math.log(4.0).hex(), "mean": m.hex(), "actual_mean": result.mean.hex(),
        "same_coordinates": result == coordinates,
    }

    # Downstream weighted-product issue reported by Q; actual output with
    # two equal weights and identical least-subnormal design discharges.
    ps = particles(((-745.05, 0.0),(-745.05, 0.0)))
    output = quantile_outputs(ps, 0.5, lambda draw: Lognormal(LogCoordinates(*draw)),
                              interval_mass=0.8)
    exact_expectation = float(sum((Fraction(w)*Fraction(5e-324) for w in ps.weights), Fraction(0)))
    findings["subnormal_weighted_quantile_mean"] = {
        "weights": ps.weights, "actual_mean": output.mean_of_quantiles,
        "expected_mean": exact_expectation, "median": output.median_of_quantiles,
    }

    # The existing separate prior constructor retains the rounded general
    # factorization. Reproduce invalid 3D priors, not #106 proposal acceptance.
    priors = []
    for d in (2.0, math.nextafter(2.0, 0.0)):
        covariance = ((1.0,0.0,0.0),(0.0,2.0,2.0),(0.0,2.0,d))
        determinant = 2*Fraction(d)-4
        try:
            prior = JointGaussianPrior(coordinates=("a","b","c"), means=(0.0,)*3,
                                       covariance=covariance, source="invalid synthetic",
                                       mode=LegacyPriorMode.SUPPLIED)
            priors.append({"d": d.hex(), "determinant": str(determinant),
                           "accepted": True, "logpdf": prior.logpdf((0.0,)*3)})
        except PriorEvidenceError as exc:
            priors.append({"d": d.hex(), "determinant": str(determinant),
                           "accepted": False, "reason": str(exc)})
    findings["invalid_prior_covariance"] = priors
    print("OBSERVED_FINDINGS", json.dumps(findings), flush=True)


direct_checks()
inverse_checks()
conjugate_checks()
separate_findings()
print("REVIEW_CHECKS", json.dumps(counts), flush=True)
print("UNEXPECTED_COUNT", len(failures), flush=True)
if failures:
    raise SystemExit(1)
print("Completed bounded scalar/reference comparison. Separate findings remain explicit.")
