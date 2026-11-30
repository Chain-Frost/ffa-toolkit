# Shared log-multiplicative rating epochs

**Method ID:** `correlated-rating-error`. Independent explicitly configured
fixed-log-SD lognormal posterior, version `explicit-shared-rating-lognormal-posterior/1`.
Native Flike compatibility is not established.

## Purpose and mathematical model

Annual measured maxima can share a rating calibration error. Each source-labelled
epoch carries one dimensionless natural-log offset b. The explicit measurement
law is `measured_y = true_q * exp(b)`. Exact measured values therefore contribute
f_Q(y exp(-b)) exp(-b); censor bounds are transformed in the same way, but censor
probabilities have no density Jacobian. Within each complete joint scenario,
multiply conditional probabilities and densities over the entire record. Then
sum these whole-record likelihoods using the explicitly declared positive
scenario probabilities (sum one). Multiplying independently integrated
year or epoch likelihoods instead changes this model.

The fixed SD of ln(Q/reference) is exp(fixed_log_sd). Estimate the mean of
ln(Q/reference), with a supplied Gaussian prior in that free coordinate.
The specified Normal proposal, draw count, seed and weight gates control actual
independent self-normalized importance sampling. The scenario vectors and
weights are externally declared; no rating distribution is estimated or
silently chosen. ESS and largest weight do not establish numerical precision.

## Explicit installed configuration

Use schema `ffa-shared-rating-lognormal-bayesian/1`, estimator
`shared_rating_lognormal_bayesian`. Start from the packaged settings example.
All keys are explicit, including `precision: {"mode":"not_assessed"}`.

- Source: `year_ams_csv` or `classified_systematic_csv` in the existing
  classified systematic lognormal format. Supply the raw AMS file SHA-256,
  source label, physical discharge unit, year convention, classification and
  positive reference discharge. The recorded flows are measured, not corrected.
- Fixed scale: non-null `fixed_log_sd`; supplied prior in the single
  `lognormal.mean_loge_flow` coordinate.
- Rating: literal `shared-log-multiplicative-epoch/1`, source description,
  epoch identifiers, unique source-record labels and an exhaustive partition
  of every CSV year (even missing/excluded); scenario IDs, positive weights and
  lists of epoch/log_error pairs. Every vector names every epoch once.
  No implicit unit conversion. Up to 200 epochs, scenarios or offsets per
  vector and 10,000 years per epoch are accepted by this version.
- Proposal: `law: "normal"`, source, ordered free coordinate, mean and
  covariance. Sampling and output settings follow the ordinary Bayesian
  workflow. Output probabilities and flows refer to **true** discharge.
- The immutable source and settings snapshots retain the exact bytes and
  SHA-256. `rating_settings_sha256` identifies the canonical embedded rating
  object (UTF-8 JSON, sorted keys, ASCII escapes, no whitespace); it is not
  an independently verified external survey file. Source classification,
  epoch membership and scenario provenance remain caller assertions.

The schema refuses unknown or duplicated keys, invalid weights, omitted or
overlapping membership, nonpositive or unrepresentable transformed flows or
censor bounds, historical/grouped or zero-threshold pairings, native flags,
estimated scale and precision-audit requests. Optional frequency plots are
not admitted because observed measured and modelled true discharge require
distinct graphical semantics. The numerical report still gives distinct
expected-parameter, posterior-mean/median, predictive, interval and probability
quantities. Neither intervals nor diagnostic MCSE are an engineering precision
certificate. All output-specific precision states remain not_assessed.

## Reproducible synthetic example

Copy the two bundled resources and run in a new directory:

```python
from importlib.resources import files
from pathlib import Path

root = files("ffa_methods").joinpath("resources", "examples")
for name in ("bayesian-shared-rating-ams.csv", "bayesian-shared-rating-settings.json"):
    Path(name).write_bytes(root.joinpath(name).read_bytes())
```

```text
ffa fit --ams bayesian-shared-rating-ams.csv --settings bayesian-shared-rating-settings.json --output rating-report
```

The source log measurements are 0.2, 0.8 and -0.1 (up to binary64 rounding);
the first two years share epoch A. Two joint vectors (-0.35, 0.1) and
(0.45, -0.3) have weights 0.35 and 0.65. True log-flow SD = 0.6;
prior and proposal are N(0.1, 0.64) in log-mean coordinates (variance 0.64).
Completing the square separately for each vector and updating scenario weights
by integrated likelihood gives a posterior mixture mean 0.1509702135081402 and
variance 0.11562358293767656. Its true-discharge quantile at mean parameters,
mean quantile and predictive quantile at F=0.9 are respectively 2.509042365953277,
2.659923131724986 and 2.81656984223464 m3/s. Expected AEP at 2 m3/s is
0.21565466861111127. These are population references, not exact expected
finite-sample outputs. The fixed 4,000-draw seed-87 example is checked against
independently derived sampling tolerances. Do not use these synthetic
engineering settings as field recommendations.

The independent midpoint reference calculation integrated over [-8,8] with
4,000, 8,000 and 16,000 cells. For the stated prior proposal the reference
SNIS variance coefficients for parameter mean, mean true design quantile,
expected AEP at 2, and predictive CDF at the reference 90% quantile are
0.1105474922280614, 0.7885432176056574, 0.02254063937341085 and
0.008020451840133176. Six reference SEs at 4,000 draws give a regression
criterion, not a formal numerical integration guarantee. Predictive quantile
brackets 2.726356950510948 to 2.915868538192662 are the population inverses
at 0.9 plus/minus six reference CDF SEs. The independent integration and
closed-form posterior concern this one declared settings match only.

## Foundations and outstanding qualification

ARR Book 3 v4.2 sections 2.3.7 and 2.6.3.1–2.6.3.6, and Kuczera (1996),
DOI 10.1029/96WR00804, motivate the treatment of rating uncertainty and
correlation. Kuczera (1999), DOI 10.1029/1999WR900012, covers Bayesian
censored/historical likelihood. See `ffa references ARR3`, `ffa references
KUCZERA1996` and the source repository WP05 specification. The finite
joint epoch log-offset law here is a declared independent mathematical
model, not an identification of the native anchored discharge-zone
multiplier. Native grouping/anchors/defaults, settings-matched validation,
other families, historical/grouped rating and precision acceptance remain
outstanding under #10, #9, #5 and native qualification.
