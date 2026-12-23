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

## Explicit positive-threshold fit

Use `ffa-arr-positive-threshold-bayesian/1` with a finite
`threshold_discharge` q0 > 0. The following synthetic examples use
q0 = 1 m3/s, three exact exceedances, two category years, one missing year
and one excluded year.

```sh
ffa examples --output examples
ffa fit --ams examples/bayesian-positive-threshold-ams.csv --settings examples/bayesian-positive-threshold-ln-settings.json --output positive-ln
ffa fit --ams examples/bayesian-positive-threshold-ams.csv --settings examples/bayesian-positive-threshold-lp3-settings.json --output positive-lp3
```

Use this model only after deciding to represent all years with annual
flow at or below the declared threshold by a single category. Assert
`caller_adopted_positive_threshold_systematic_annual_maxima` explicitly.
The shared CSV label `at_or_below_zero_threshold` means **at or below
the chosen q0**, including equality. It does not imply a measured zero.
Keep each original measurement in `Value`, including positive values below
q0. A blank value is allowed for a known category without a measurement.
The example retains 0.5 and 1 m3/s. Both contribute the category
probability. The source CSV and settings are saved byte for byte with the
report. No automatic reclassification occurs. Records labelled `exact`
must be strictly above q0. A missing year or a detection-limit censor
cannot supply a category count.

Let S and f be the base flow survivor and density. The represented flow
has probability p0 at q0 and no smaller values. Each labelled exceedance
contributes (1 - p0) f(q) / S(q0). For q >= q0 the strict AEP is
(1 - p0) S(q) / S(q0). At any smaller flow the strict AEP is exactly 1.
The program returns F = 0 and a one-year return period with both limits at
one year directly from this support rule. Summing floating-point sampling
weights can otherwise move a certain probability outside its valid range.
This model cannot resolve the distribution within the threshold category.

Use the same fixed scale/skew and named Gaussian prior coordinates as for
q0 = 0. For negative LP3 skew g the upper support endpoint requires
mu > ln(q0/R) + 2s/g, where R is the reference discharge and
s = exp(fixed_log_sd). The joint prior is conditioned on this inequality.
The report records the supplied Gaussian parameters before conditioning.
Out-of-support proposals retain zero weight in the sampling diagnostics.
The field `prior_outside_support_draw_count` counts proposals outside that
prior domain. A valid prior draw can still have zero likelihood for an
observed exceedance beyond its upper endpoint.

At AEP a >= 1 - p0 the design flow equals q0, including equality.
Otherwise invert the base survivor at a S(q0) / (1 - p0). The predictive
design flow instead inverts the posterior-averaged survivor and its jump.
The positive threshold permits finite unconditional log design moments,
including when the quantile equals q0. Design moments and moments of
future flows are distinct. For positive LP3 skew the raw predictive
moment of order r diverges when r s g / 2 >= 1. The workflow does not
estimate raw predictive moments.

Independent quadrature targets for the synthetic examples follow.
Simulation results vary with the declared proposal, seed and draw count.
Each fit reports numerical precision as `not_assessed`.

| Example | E[p0] | Expected AEP at 2.718281828459045 m3/s | Predictive 10% AEP discharge (m3/s) |
| --- | ---: | ---: | ---: |
| LN, fitted logit with correlated prior | 0.442467 | 0.158886 | 3.636482 |
| LP3, skew -1 and fixed p0 | 0.250000 | 0.244216 | 4.109680 |

Both schemas refuse frequency plots. The positive-threshold calculation
requires its own explicit settings and retains the source hash, units,
year definition and replay requirements of the zero-threshold calculation.

## Scientific and native boundary

ARR 2019 Book 3 Chapter 2 sections 2.4.2.4, 2.6.3.1–2.6.3.5 and
2.6.3.8–2.6.3.9 (ARR3) and Kuczera (1999),
DOI 10.1029/1999WR900012, support the independently specified approach.
See the repository scientific specification
`docs/work/issue-63-threshold-flat-prior-spec.md` and validation record
`docs/work/issue-63-arr-zero-threshold.md`.

The observed native LP3 report supplies a logit coordinate label, not
proof of the native threshold classification, likelihood, prior or
bounds. Native no-prior/default fitting and native threshold rules,
estimated scale/shape, general censoring, historical/grouped or
rating-error combinations remain unsupported here. No native execution
or compatibility claim follows from this independent calculation.
