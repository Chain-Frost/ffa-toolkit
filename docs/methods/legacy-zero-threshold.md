# LN/LP3 zero-threshold treatment

**Method ID:** `legacy-zero-threshold`. **Legacy target:** Flike 5.0.306.0,
file 3.10. **Qualification:** not established. The independent ARR binding
below is a bounded implementation, not an identification of the native law.

## Independent ARR model

For the explicitly declared threshold q0 = 0, let p0 be the probability of
the threshold category, and G the continuous positive-flow CDF. The reported
threshold-represented annual maximum has mass p0 at zero and CDF
p0 + (1 - p0) G(q) for q > 0. This is the zero-threshold case of ARR 2019
Book 3 Chapter 2 section 2.4.2.4 equations 3.2.21–22. It does not identify
the physical magnitude of below-threshold observations at positive thresholds.

For n0 labelled threshold years and n1 positive exact years, the likelihood
is proportional to p0^n0 (1-p0)^n1 times the product of the positive
discharge densities. Those densities include the log-flow transformation
Jacobian. Missing or excluded years contribute no likelihood. Do not
replace zeros with small positive flows or automatically treat low measured
flows as zero. Low-flow screening is a separate operation.

The supported positive component is LN with fixed log-SD, or LP3 with
fixed log-SD and fixed skew (absolute skew below 2, excluding the existing
nonzero near-normal unsupported band). The location coordinate is mean of
natural-log flow relative to an explicit positive reference discharge.
The scale setting is natural logarithm of log-flow SD. If p0 is fitted,
the additional coordinate z = log(p0/(1-p0)) has p0 = expit(z).
The proper supplied Gaussian prior is in the exact named free coordinates;
its full covariance is retained. This is not an inferred native prior.
Fixed p0 must be strictly between 0 and 1. Fitting p0 requires both a
threshold and a positive cohort; fixed p0 still requires positive data.

## Explicit settings and source

Export the examples and use the schema `ffa-arr-zero-threshold-bayesian/1`:

```sh
ffa examples --output examples
ffa fit --ams examples/bayesian-zero-threshold-ams.csv --settings examples/bayesian-zero-threshold-ln-settings.json --output threshold-ln
ffa fit --ams examples/bayesian-zero-threshold-ams.csv --settings examples/bayesian-zero-threshold-lp3-settings.json --output threshold-lp3
```

Both examples use synthetic annual maxima, not gauge records. The classified
systematic CSV explicitly distinguishes `at_or_below_zero_threshold` (zero
or blank magnitude), `exact` (strictly positive magnitude), `missing`
(blank magnitude) and `excluded` (retained magnitude if known). Only the
first category supplies a threshold count. Threshold bounds, native flags,
duplicate years, ambiguous classifications, other censor categories and
positive q0 are refused. Use the exact SHA-256 of the source bytes, declared
units and year definition, explicit source classification, fixed log-SD and
skew, and supplied Gaussian prior and proposal. Set `fixed_probability`
to null for fitted logit, or an interior probability for the fixed case.
The example settings give the complete versioned field set. Precision must
be `{"mode": "not_assessed"}`; numerical weight health gates alone cannot
certify the precision of individual reported quantities.

## Outputs and interpretation

Strict AEP at zero is 1-p0; for positive discharge it is
(1-p0) times the positive-component survival probability. A generalized
quantile at non-exceedance u <= p0 is exactly zero; otherwise evaluate
the positive component at (u-p0)/(1-p0). A predictive quantile instead
inverts the posterior-averaged distribution. Quantiles of the individual
conditional design discharges describe parameter uncertainty, not the
predictive distribution. The reported E[p0] is generally not expit(E[z]).
The threshold-probability limits are weighted empirical posterior
quantiles with the explicitly requested interval mass. At fixed p0
these limits coincide. When a design quantile has positive probability
of being zero, its unconditional log-discharge moments are undefined,
even when a finite sample happens to miss that event.

The two examples have two threshold years, three positive years, one
missing year and one excluded year. Independent quadrature reference
values (finite simulation outputs need not exactly equal these):

| Example | Expected AEP at 1 m3/s | Predictive 10% AEP discharge (m3/s) | Expected-parameter 10% AEP discharge (m3/s) |
| --- | ---: | ---: | ---: |
| LN, fitted p0 | 0.276437 | 2.772350 | 2.507170 |
| LP3, fixed p0=0.25 | 0.325804 | 3.153060 | 2.901176 |

The LN example has posterior expected p0 about 0.447126. The LP3 example
has p0 exactly 0.25. Reports preserve settings and input snapshots for
replay. Frequency plots are refused for this schema.

## Scientific and native boundary

ARR 2019 Book 3 Chapter 2 sections 2.4.2.4, 2.6.3.1–2.6.3.5 and
2.6.3.8–2.6.3.9 (ARR3) and Kuczera (1999),
DOI 10.1029/1999WR900012, support the independently specified approach.
See the repository scientific specification
`docs/work/issue-63-threshold-flat-prior-spec.md` and validation record
`docs/work/issue-63-arr-zero-threshold.md`.

The observed native LP3 report supplies a logit coordinate label, not
proof of the native threshold classification, likelihood, prior or
bounds. Native no-prior/default fitting, positive threshold treatment,
estimated scale/shape, general censoring, historical/grouped or
rating-error combinations remain unsupported here. No native execution
or compatibility claim follows from this independent calculation.
