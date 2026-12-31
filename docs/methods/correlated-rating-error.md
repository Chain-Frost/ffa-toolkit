# Shared log-multiplicative rating epochs

**Method ID:** `correlated-rating-error`. Independent explicitly configured
systematic and whole-period GEV, LP3, Gumbel and GP shared-rating fits.
GEV, LP3 and lognormal fits also admit pooled measured counts.
Systematic lognormal fits with fixed or estimated log-SD use `explicit-shared-rating-lognormal-posterior/1`
and `explicit-shared-rating-lognormal-posterior/2` respectively.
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
  `lognormal.mean_loge_flow` coordinate. Estimated scale: null `fixed_log_sd`,
  supplied joint Gaussian prior and Normal proposal in ordered coordinates
  `lognormal.mean_loge_flow`, `lognormal.loge_sd_loge_flow`, with full covariance.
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
and precision-audit requests. Optional frequency plots are
not admitted because observed measured and modelled true discharge require
distinct graphical semantics. The numerical report still gives distinct
expected-parameter, posterior-mean/median, predictive, interval and probability
quantities. Neither intervals nor diagnostic MCSE are an engineering precision
certificate. All output-specific precision states remain not_assessed.

The fixed epoch evidence and joint scenario weights are prepared once using
the shared classified-likelihood implementation. Every parameter draw evaluates
the same epoch terms and combines them in the original scenario order, without
rebuilding the source validation or reporting ledger. No term or weight is
dropped; scenario integration and the measured-density Jacobian are unchanged.

## Float64 rating transformation resolution

The existing physical-space transformation may round away a nonzero offset.
For example, measured Q = reference R = 100, mu = 0, SD = 1e-16 and
b = 5e-17 give a rounded Q exp(-b) = Q, although b is half a conditional SD.
For nonzero rating offsets, the binding refuses a conditional SD below
2 * ulp(1.0) / 1e-6 (approximately 4.44e-10 in natural-log coordinates).
This conservative admission check relates two ordinary float64 rounding
operations to the existing central-score resolution criterion; it is not a
rigorous error bound or a hydrological SD threshold. Fixed scale is checked
at binding; estimated scale is checked for each actual draw. The no-error
identity is unaffected. Numerical failures abort rather than dropping draws
or changing the model. Existing transform-range and interval checks remain.
No observation, threshold, source setting or discharge is clipped or changed;
ordinary positive small discharges are still evaluated with their given units.
The physical low-discharge advisory is independent of numerical resolution.

## Reproducible synthetic example

Copy the two bundled resources and run in a new directory:

```python
from importlib.resources import files
from pathlib import Path

root = files("ffa_toolkit").joinpath("resources", "examples")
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
additional parameter combinations, broader historical/grouped rating laws and precision acceptance remain
outstanding under #10, #9, #5 and native qualification. The bounded combined fixed- and
estimated-scale cases are described below.


## Estimated-scale mathematical admission

Let mu and eta be the free coordinates, with true log-flow SD exp(eta).
The full Gaussian prior is proper and positive in both coordinates. For a
finite scenario vector, each exact positive measured-flow density is at
most 1/(y sqrt(2 pi) exp(eta)); censor probabilities are bounded by one.
Thus the likelihood is bounded by a finite constant times exp(-k eta)
where k is the exact count. A Gaussian prior integrates this bound and
all polynomial/exponential moments in the source coordinates. The posterior
normalizer is positive: the continuous lognormal admits every positive
exact measurement and nondegenerate positive censor interval.

The true design quantile is R exp(mu + z exp(eta)), z = Phi^-1(F).
For z <= 0 its raw mean is finite by the same Gaussian bound. For z > 0
the posterior raw mean diverges: restrict mu to any bounded nonempty
interval and let eta tend to infinity. Exact terms decay only as exp(-eta);
one-sided censor terms tend to 1/2, finite interval terms decay as exp(-eta).
At least one positive-weight joint scenario provides such a lower bound.
The Gaussian prior on this strip decays as exp(-O(eta^2)); the quantile grows
as exp(z exp(eta)). Log10 quantile moments remain finite. Report the undefined
upper mean explicitly, not a finite sample approximation. True quantiles,
predictive probabilities, intervals and source-coordinate moments retain their
existing distinct meanings. Unrepresentable numerical draws fail closed.

For an independent reference use the existing three exact measurements and
scenario vectors above, mu/eta prior and proposal mean (0.1, log(0.6)),
covariance ((0.64, 0.04), (0.04, 0.1225)). For the mixed case retain the first
measurement, right-censor the second at log(y)=0.7 and interval-censor the third
between -0.2 and 0.5. The independent likelihood uses Normal(mu+b, exp(eta))
densities in log(y) divided by y, and Normal tail/interval probabilities.
Numerical integration uses tensor Gauss-Legendre nodes over mu in [-8,8],
eta in [log(0.6)-4,log(0.6)+4], multiplied by the joint Normal prior.
The 240/480-node-per-axis exact normalizers were 0.027676319956874085 and
0.027676319960121203; the mixed 480/720 values were 0.023873311737214967 and
0.02387331173721428. The domain truncation is a reference calculation, not
a truncation of the actual prior. Posterior mean (mu,eta) is approximately
(0.14076754259213914,-0.6347486447335592) and
(0.3358658441802027,-0.503706007845218), respectively.
For g equal to either coordinate, the reference SNIS variance coefficient
is integral prior*(L/Z)^2*(g-E[g])^2. The test uses six reference SEs
and an independently estimated normalization variance. These are
synthetic regression criteria, not numerical precision admission.
For the exact no-error and single-first-scenario limits, 480-node references
are Z=0.022754733191069396 and 0.009521055126390173; mean coordinates are
(0.27230939104161694,-0.5712878688556523) and
(0.43441701061550064,-0.44248106045005026). The actual sampler tests also
check all distinct covariance entries against independently integrated
centered-moment influence coefficients. For the correlated exact case,
F=0.9 predictive q=2.6033493078205097; inverting the population predictive
CDF at 0.9 plus/minus six reference CDF SEs brackets it at
[2.471304938019021,2.7600209866982035]. Log10 design mean and SD are
0.3713396625712507 and 0.18189177950712973. The clean installed-wheel smoke
derives the estimated settings from the same packaged source and checks the
source/settings byte identities, both coordinates, omitted divergent mean,
and independent predictive/AEP references.


## Systematic GEV and LP3 with shared rating

Use `ffa-shared-rating-fixed-shape-family/1` with the systematic measured-flow
CSV formats, source SHA-256, exhaustive epoch membership and complete scenario
vectors described above. Supply `fixed_log_scale: null`, a proper Gaussian prior
and a Normal proposal with these ordered free coordinates.

| Estimator | Coordinates | Assumptions |
| --- | --- | --- |
| `shared_rating_gev_bayesian` | `gev.location`, `gev.log_scale` | `fixed_shape` is EVT xi > -1. Use a null `reference_discharge`. |
| `shared_rating_lp3_bayesian` | `lp3.mean_loge_flow`, `lp3.loge_sd_loge_flow` | `fixed_shape` is log-flow skew, zero or 0.000016 <= absolute skew < 2. Use a positive `reference_discharge` in the recorded flow unit. |

Run the two synthetic examples in a fresh directory.

```console
ffa examples --output inputs
ffa fit --ams inputs/bayesian-shared-rating-ams.csv --settings inputs/bayesian-shared-rating-gev.json --output gev-report
ffa fit --ams inputs/bayesian-shared-rating-ams.csv --settings inputs/bayesian-shared-rating-lp3.json --output lp3-report
```

In each of two scenarios with probabilities 0.35 and 0.65 the first two measured
annual peaks share one rating offset. For GEV evaluate the untruncated density at
y exp(-b) and multiply by exp(-b). For LP3 evaluate the Pearson III density at
ln(y/reference) - b and divide by y. Transform censor bounds before evaluating
their probabilities. One scenario can lie outside support while another retains
positive likelihood. For nonzero offsets, two spacings at the transformed GEV flow
or two spacings at unity in LP3 log coordinates must fit within one millionth
of the conditional scale. This is a numerical screen.

Both standardized densities are bounded under the fixed shape restrictions.
With n exact rows and log-scale eta the likelihood is bounded by a finite
data-dependent constant times exp(-n eta). Each censor probability is at most
one. Sufficiently broad scales with location in a bounded interval allow all
observations inside support. A proper full Gaussian prior gives finite positive
evidence, and the finite scenario mixture preserves these bounds.

GEV can give nonpositive discharge. Log-design moments are withheld, and
absolute predictive moments of order h diverge when h times xi reaches one.
For LP3, increasing eta with bounded location yields at most exponential
likelihood decay in eta. A positive standardized design quantile c gives a
raw quantile growing like exp(c exp(eta)), which dominates the Gaussian tail.
Its raw posterior mean and all positive raw predictive moments diverge.
Medians and predictive quantiles remain separate true-flow outputs.

The independent reference in `tests/test_shared_rating_family.py` uses SciPy
genextreme with shape -xi or pearson3 on shifted log-flow and tensor Gaussian
quadrature over the supplied prior at 48 and 72 nodes per dimension.

| Family | Mean location | Mean log-scale | Expected AEP at 2 m³/s |
| --- | ---: | ---: | ---: |
| GEV | 1.056540 | -0.498200 | 0.157700 |
| LP3 | 0.260760 | -0.483563 | 0.221155 |

For 4,000 draws the tests allow absolute differences of 0.020, 0.018 and
0.012 respectively from the 72-node targets. Output precision remains
unassessed. Historical/grouped exposure, threshold mass, fitted shape,
mixed measured/true plots and native defaults are outside this binding.

## Systematic Gumbel and GP with shared rating

For measured annual maxima choose `ffa-shared-rating-gumbel-gp/1`.
Use the same explicit sources, year membership and scenario declarations
as the systematic cases above. The two settings files use the same three
measured annual peaks. All flood-frequency results describe true flow.

```console
ffa examples --output inputs
ffa fit --ams inputs/bayesian-shared-rating-ams.csv --settings inputs/bayesian-shared-rating-gumbel.json --output rated-gumbel
ffa fit --ams inputs/bayesian-shared-rating-ams.csv --settings inputs/bayesian-shared-rating-gp.json --output rated-gp
```

| Estimator | Ordered free coordinates | Explicit assumptions |
| --- | --- | --- |
| `shared_rating_gumbel_bayesian` | `gumbel.location`, `gumbel.log_scale` | Null `fixed_location` and `fixed_shape`. The law is untruncated. |
| `shared_rating_gp_annual_maxima_bayesian` | `gp.log_scale` | `fixed_location` is the nonnegative true-flow lower endpoint. `fixed_shape` is a fixed EVT xi > -1, zero or a normal binary64 number. |

Use null `reference_discharge`, the supplied Gaussian prior and an explicit
Normal proposal on the declared coordinates. Since the prior already uses
log-scale eta, no additional scale Jacobian enters. Explicitly choose
`not_assessed` precision. Keep the original annual CSV and settings hashes.
To replay, pass the saved `source-ams.csv` and `source-settings.json` to
`ffa fit` with a new output directory. This binding excludes historical
and grouped data, regional priors, threshold mass, frequency plots, GP
event rates and free GP location or shape.

### Support and moments

Apply the measurement law above to every exact, left-, right- and
interval-censored row. The GP fixed endpoint L is in true-flow units.
For example, a measured value of 0.4 m3/s in an epoch with b = -0.35
corresponds to a true value above L = 0.5 m3/s. Testing the measured
value directly against L would wrongly reject this record.

Require at least one **joint** scenario in which all transformed exact
values and finite upper censor bounds exceed L. All years keep their
assigned epoch, including missing and excluded years. The latter two kinds
supply no density or probability factors. A scenario outside support has
zero likelihood and retains its declared weight. The upper endpoint for
xi < 0 is L - exp(eta)/xi, checked separately at each draw. As in the
annual source model, refuse an exact value at the lower endpoint. With
a nonzero rating offset, refuse transformed exact values and finite upper
bounds within two floating-point spacings of L. The systematic GEV
scale-resolution check also applies to both raw-flow families.

The unit-scale Gumbel density is bounded by 1/e. On its support the
standard GP density decreases from 1 when xi > -1. For n included exact
peaks the whole-record likelihood is therefore bounded by C exp(-n eta)
for a finite constant C depending on the scenario offsets. Censor
probabilities are at most one. Gumbel gives positive likelihood on an
open set. GP feasibility above gives positive likelihood for sufficiently
large scales even when xi < 0. A proper nonsingular Gaussian prior thus
gives positive finite evidence and preserves finite source-coordinate
moments and positive powers of scale.

For each interior F the design flow is location plus exp(eta) times a
fixed standard quantile. The raw design mean and variance exist in both
cases. Gumbel has support on the real line, so log-design moments are
undefined. GP predictive moments of order h > 0 require h xi < 1.
For true-flow q <= L the GP AEP and return period are exactly 1.

### Independent numerical check

The examples use 1,600 supplied-prior proposal draws. In
`tests/test_shared_rating_additional.py` the reference forms the measured
law directly by multiplying both true location and scale by exp(b) for
each epoch. It combines the two complete record densities with weights
0.35 and 0.65 before integration. Independent SciPy Gumbel and GP
evaluations use 48 and 80 Gauss-Hermite nodes per prior dimension.
The table uses 80 nodes and inverts the posterior predictive CDF at F = 0.9.
Discharges are in m3/s.

| Family | Posterior mean location or fixed L | Mean eta | Expected AEP at 2 | Mean design Q(0.9) | Predictive Q(0.9) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gumbel | 1.080281 | -0.489092 | 0.208714 | 2.476939 | 2.521163 |
| GP | 0.5 fixed | -0.038342 | 0.261108 | 3.395669 | 3.411754 |

The regression compares coordinate means, expected AEP, mean design
flow and the predictive CDF at the reported inverse to independent
integrals. With likelihood ratio r = likelihood / prior-average likelihood
and reference expectation M for quantity g, the nominal sampling SE is
the square root of the prior average of (r (g - M))^2 divided by draw count
inside the root. The six-SE criterion tests the synthetic implementation.
It provides no numerical precision guarantee or native qualification.

## Bounded classified exposure and shared rating

The original combined estimator admits fixed or estimated log-SD with systematic rows,
complete grouped counts and historical perception periods. It requires each
whole period to have a single declared rating epoch. All thresholds and
known flood magnitudes are in the measured-discharge frame. A separate explicit installed
binding is provided below; plots and native mapping are not admitted. The existing
classified exposure evidence validates integer counts, disjoint periods,
known years and record identities. Epoch membership assigns annual years
(including skipped rows) and complete period source identities exactly once.
No count is distributed among unknown years or split across epochs.

Conditional on offset b, the probability below a measured threshold T is
F_Q(T exp(-b)); above is its survival complement. In a counted group with n
years and k exceedances, the likelihood is choose(n,k) S^k F^(n-k).
A historical period with r known-year measured peaks y_i > T and k unknown-year
exceedances contributes the product of f_Q(y_i exp(-b)) exp(-b) for those
r labelled years, times choose(n-r,k) S^k F^(n-r-k). Known peaks are not
counted twice, and the remaining years are exchangeable conditional on b.
Multiply all epoch likelihoods before summing across complete joint scenario
vectors. No exact-density Jacobian is applied to a count probability.
A true-discharge detection threshold would instead use F_Q(T), and an exact
measured peak would additionally require scenario-specific true-flow support
above T; that different observation law is not admitted. Unallocated counts
spanning distinct offsets need a Poisson-binomial/convolution law and an
identified detection process. The [pooled estimator](#one-grouped-count-across-two-rating-epochs)
implements this case for complete measured-frame groups at fixed or estimated log-SD.

Independent synthetic reference: use the same fixed scale, prior, proposal,
and scenario vectors as the original example. Annual epoch A has exact
log(y)=0.2, right-censored log(y)>0.7 and a missing year. A also includes
a complete historical period of three years with threshold log(T)=0.25,
one labelled log(y)=0.8 and one unlabelled exceedance; epoch B contains a
two-year counted group with log(T)=0.1 and one exceedance. Direct Normal
density and count probabilities, integrated over [-8,8] using 240/480
Gauss-Legendre nodes, give posterior normalizer 0.0022812559036971556,
mean mu 0.24614045587506636, SNIS mean variance coefficient
0.09191224988889826 and normalizer variance coefficient 5.44697876879614e-6.
The actual sampler is checked at 4,000 draws and six independent reference
SEs; the numerical reference is not a precision qualification.

## Combined exposure and rating: explicit installed workflow

The distinct settings schema `ffa-classified-exposure-shared-rating-lognormal/1`
uses estimator `classified_exposure_shared_rating_lognormal_bayesian`, source format
`classified_exposure_json`, and SHA-256 of the exact source bytes. The existing
[classified exposure source contract](../work/installed-classified-exposure.md) supplies
source identity, discharge units, year definition, original decimal values, complete
historical/grouped periods, classification and counts. All measured magnitudes and
thresholds have the same physical units and are in the measured-discharge frame.

Supply a positive reference discharge and numeric `fixed_log_sd` with a supplied
one-coordinate Gaussian prior, or null `fixed_log_sd` with the ordered two-coordinate
Gaussian prior (`lognormal.mean_loge_flow`, `lognormal.loge_sd_loge_flow`) and full
covariance. In either case supply an explicit Normal proposal in those same free coordinates,
sampling and output settings, and
`precision: {"mode":"not_assessed"}`. In `rating`, supply the existing
`shared-log-multiplicative-epoch/1` law, `threshold_frame: "measured_discharge"`, scenario
source and explicit epoch and joint scenario arrays. An epoch has `identifier`,
`source_record`, `annual_years` (every standalone annual year, including missing and
excluded rows) and `period_source_records` (the exact IDs of the complete historical
or grouped periods). Both membership arrays are required; either may be empty but not
both. A historical known peak stays with its complete period, never as a separate annual
assignment. No splitting of unmeasured counts or inference of missing chronology is allowed.
Each scenario supplies a unique identifier, positive normalized weight and the complete
vector of named epoch/log_error offsets. The existing limits of 200 epochs, scenarios,
and offsets per vector apply; up to 10,000 source years or period IDs per epoch are accepted.

Copy the two packaged original synthetic resources into a new working directory:

```python
from importlib.resources import files
from pathlib import Path

root = files("ffa_toolkit").joinpath("resources", "examples")
for name in ("classified-exposure-shared-rating.json", "classified-exposure-shared-rating-settings.json"):
    Path(name).write_bytes(root.joinpath(name).read_bytes())
```

```console
ffa fit --ams classified-exposure-shared-rating.json --settings classified-exposure-shared-rating-settings.json --output combined-report
```

The example above represents eight declared years, seven informative years, two exact
measured peaks (one historical), one right-censored annual row, one missing annual year,
and four counted years (two at-or-below and two above their measured thresholds).
The 4,000-draw seed-87 sampler uses the unchanged independent mean and normalizer targets
and six-SE tolerances given above. The installed report gives true-discharge estimands,
source/settings snapshots and byte hashes, the canonical embedded rating-object SHA-256,
scenario source/IDs/vectors/weights, exposure counts and the **joint marginal log likelihood
at the posterior mean coordinate** (not a per-source unrated ledger or an expected log
likelihood). Global importance diagnostics and approximate parameter mean MCSE are not
output-specific numerical precision guarantees. The existing physical low-discharge
advisory uses only measured exact annual and known historical peaks; thresholds, unmeasured
counts, missing/excluded rows and retained censor values are not exact observed peaks.
The advisory does not alter source classification or apply a censor decision.

To reproduce the original numerical report and immutable input snapshots, run from the
report directory (use a new output directory):

```console
ffa fit --ams source-exposure.json --settings source-settings.json --output replay-report
```

The source and settings are byte-identical to the original input. The rating-object hash
is a canonical JSON identity for the embedded declarations, not independent survey custody.
The installed binding reuses the accepted internal mathematics from #88. The
[original installed and focused acceptance receipt](https://github.com/Chain-Frost/ffa-toolkit/issues/1#issuecomment-7397013478)
records the 71 scoped tests, including both applicable comparator seeds, clean-wheel numerical fit
and byte-identical replay. See tracker #1 for current composed-tree acceptance.
No new native qualification, precision engine or graphical admission is implied.

## Estimated-scale combined reference and installed example

The estimated route uses method version
`explicit-classified-exposure-shared-rating-lognormal-posterior/2`;
the original fixed-scale `/1` method, settings schema, and scalar likelihood-coordinate
report field remain unchanged. The estimated report stores the ordered two-coordinate
vector and its names as canonical JSON, the posterior covariance, and both approximate
parameter-mean MCSEs. The joint marginal log likelihood is evaluated at the vector of
posterior coordinate means, not at averaged conditional probabilities.

Let mu and eta be the free coordinates and s=exp(eta). For each scenario (a,b),
write N_a for Normal(mu+a,s) in measured-log coordinates, with CDF F_a, survival S_a
and density phi_a. The measured-space conditional likelihood for the synthetic
source is

    [phi_a(0.2)/exp(0.2)] S_a(0.7) [phi_a(0.8)/exp(0.8)]
    * 2 F_a(0.25) S_a(0.25) * 2 F_b(0.1) S_b(0.1).

The marginal is 0.35 times this expression at (-0.35,0.1) plus 0.65 times
the expression at (0.45,-0.3). The joint Gaussian prior is outside this sum.
Both density denominators are measured discharges, equivalent to the original
density transformation and its Jacobian. No count probability has a Jacobian.
The per-draw microscopic-offset resolution refusal is identical to the systematic
estimated-scale binding. The count and membership validations are unchanged.

For this Gaussian prior, exact density factors are bounded by a constant times
exp(-eta) per exact measurement. Count and censor probabilities are bounded by
one, with finite combinatorial multiplicities. Thus the Gaussian prior integrates
the likelihood bound, and the posterior is proper. On a bounded mu strip with
eta tending to infinity, the one-sided censor and count probabilities tend to
positive constants while exact and finite positive-interval terms decay only
exponentially in eta. Consequently the upper raw design quantile mean (F>0.5)
and all positive raw predictive discharge moments diverge under this full
Gaussian prior, as for the unrated estimated-scale exposure model. The report
omits divergent quantities, retains finite lower/median-probability raw design
means, log10 quantile moments, predictive quantiles and pointwise intervals.
This is a population moment statement, not a numerical precision guarantee.

The supplied prior and proposal have means (0.1, log(0.6)) and covariance
((0.64,0.04),(0.04,0.1225)). With independent standard Normal u,v, use
mu=0.1+0.8u and eta=log(0.6)+0.05u+sqrt(0.12)v. Independent SciPy Normal
CDF/survival/density arithmetic and tensor Gauss-Legendre quadrature over
mu in [-8,8], eta in [log(0.6)-4,log(0.6)+4] gave normalizer
0.0020190839590614484 (320 nodes per axis) and 0.0020190839590615356
(640). The integration rectangle is solely a numerical reference, not a
truncation of the actual prior.

| Functional | 640-node reference | SNIS variance coefficient |
| --- | ---: | ---: |
| E[mu] | 0.2615201191458079 | 0.11703784493137864 |
| E[eta] | -0.4434661012795895 | 0.1611788124966457 |
| Var(mu) | 0.10604619554181072 | 0.024192473806496414 |
| Cov(mu,eta) | 0.016919193652589534 | 0.010553904352459953 |
| Var(eta) | 0.09082561445765441 | 0.024097577287199363 |
| E[AEP(2 m3/s)] | 0.2630742651750567 | 0.03696216741801216 |

The coefficients are integrals of prior * (L/Z)^2 * (g-E[g])^2,
using centered coordinate products for covariance. The normalizer variance
coefficient is 4.48392911018823e-6. The predictive F=0.9 inverse is
3.3752191764234154 m3/s; six reference CDF SEs at 4000 draws give inverse
brackets [3.191921183544964, 3.591009636825832]. These are independent
case-specific regression criteria, not certified precision. Quadrature and an
independent direct prior-proposal simulation for seeds 51/87 were executed on
Linux CPython 3.13.5, NumPy 2.3.5, SciPy 1.17.0; production-sampler,
installed and independent review receipts are recorded separately on the
implementation PR and tracker #1.

Use `ffa examples` to export the same source and the additional packaged
`classified-exposure-shared-rating-estimated-settings.json` settings.

```console
ffa fit --ams classified-exposure-shared-rating.json --settings classified-exposure-shared-rating-estimated-settings.json --output estimated-combined-report
```

The source membership, scenario declarations and immutable replay are identical
to the fixed-scale example. The example requests F=0.2, 0.5 and 0.9 to expose
the finite versus divergent raw design mean distinction. No optional frequency
plot or different detection law is admitted. For a regional prior see [independent training](#regional-training-and-multiple-rating-epochs).

## Fixed-shape GEV and LP3 with combined exposure and rating

Use `ffa-classified-exposure-shared-rating-fixed-shape-family/1` and either
`classified_exposure_shared_rating_gev_bayesian` or
`classified_exposure_shared_rating_lp3_bayesian`. The source, hash,
measured-discharge frame, complete period assignments and joint scenario
vectors follow the combined lognormal workflow above. Supply `fixed_shape`
and the same reference, ordered joint Gaussian prior and explicit Normal
proposal as for systematic GEV or LP3 shared rating. Location and log-scale
are always estimated together. Omit both `fixed_log_sd` and `fixed_log_scale`.
Use `{"mode":"not_assessed"}` for precision or request
`{"mode":"approximate_mcse"}` for expected AEP and predictive discharge.
This choice also applies to the pooled GEV and LP3 estimators below.

For either estimator, use the original draws and the normalized weights w
from the full scenario mixture. For true-flow survival h at the requested
flow and its weighted mean p, estimate sampling error as
`sqrt(sum((w * (h - p))²))`. At a predictive quantile divide the
corresponding probability error by the weighted **true-flow** density
at the fitted quantile. Offsets apply to the data likelihood only.
The [mixed exposure derivation](../wp08-bayesian-cli.md#fixed-shape-gev-and-lp3-exposure)
still applies because the likelihood is a finite weighted sum of the same
conditional bounds with fixed measurement factors. The squared sum is
bounded by the weighted sum of squares. Keep the existing Gaussian
proposal second-moment check and refuse unresolved weights or inverses.
These are single-run approximations. They can miss rare contributions
and do not quantify hydrological uncertainty. Tests replay the measured
scenario likelihood independently with SciPy for both whole and pooled records.

Run the synthetic examples from a fresh directory.

```console
ffa examples --output inputs
ffa fit --ams inputs/classified-exposure-shared-rating.json --settings inputs/classified-exposure-shared-rating-gev.json --output gev-history
ffa fit --ams inputs/classified-exposure-shared-rating.json --settings inputs/classified-exposure-shared-rating-lp3.json --output lp3-history
```

The eight declared years comprise three annual records, three years of
historical monitoring and a separate two-year count. Seven years inform
the fit. Epoch A includes the annual records and the entire historical
period. Epoch B contains the count. For each joint scenario use the two
conditional distributions of measured flow, denoted by subscripts A and B.
With the same measured values as the preceding example, the contribution is

```text
f_A(exp(0.2)) S_A(exp(0.7)) f_A(exp(0.8))
  × 2 F_A(exp(0.25)) S_A(exp(0.25))
  × 2 F_B(exp(0.1)) S_B(exp(0.1)).
```

Both measured densities include the change of variable. The two factors of
two each count which one of two exchangeable years exceeded its threshold.
The dated historical peak contributes once. Sum the products with the
declared scenario weights. Changing the flow unit by a factor of 1,000
adds -2 ln(1,000) to this log likelihood at corresponding parameters.

The same bounded-density argument used for systematic fits applies because
each extra conditional count probability is bounded by one. With fixed
location and increasing scale, finite positive thresholds approach interior
standardized probabilities. The LP3 raw-moment divergence and GEV support
rules therefore persist. The resolution check includes the transformed
thresholds and measured historical peaks. Reported flood quantities refer
to true flow. Source and settings snapshots support the same replay command
as the combined lognormal fit.

Independent integration against the supplied prior gives the following
references for the two synthetic examples. The second free coordinate is
the natural log of GEV scale or LP3 log-flow standard deviation.

| Family | Mean location | Mean log-scale | Expected AEP at 2 m³/s |
| --- | ---: | ---: | ---: |
| GEV | 1.081580 | -0.455961 | 0.175022 |
| LP3 | 0.273870 | -0.440587 | 0.230911 |

`tests/test_shared_rating_family_exposure.py` evaluates SciPy genextreme
with shape -xi and pearson3 with the stated skew at 48 and 72 Gaussian
quadrature nodes per dimension. For each target h, the 1,600-draw test
uses six reference standard errors. With a prior-matched proposal this
standard error is the square root of the prior expectation of
`(L/E[L])² (h - E_posterior[h])²` divided inside the root by 1,600.
These tolerances apply to this regression case only.

### Pooled counts for fixed-shape GEV and LP3

Use the same family settings schema with the explicit estimator
`pooled_group_shared_rating_gev_bayesian` or
`pooled_group_shared_rating_lp3_bayesian`. Each epoch must declare
`pooled_group_years` even when the list is empty. Assign every year of a
pooled group once across at least two epochs. Keep every historical
period containing dated peaks in one epoch. The original estimators
continue to reject pooled membership.

The supplied joint Gaussian is on GEV location and ln(scale) or on the
mean of ln(Q/r) and ln(SD of ln(Q/r)) for LP3. The reference r is positive.
These are the sampling coordinates, so the prior needs no further Jacobian.
GEV shape uses EVT xi and LP3 uses natural-log flow skew. The same shape
bounds, measurement Jacobians, scenario weights and finite-moment checks
as for whole periods apply, including the optional numerical error estimate.

For each joint scenario, replace only the contribution of the grouped
count. At measured threshold T and epoch log-offset b_i, compute
F_i = F_Q(T exp(-b_i)) and S_i = 1 - F_i using the supplied family.
The conditional probability of k exceedances is the coefficient of z^k in
the product of (F_i + z S_i) raised to each epoch's year count. Multiply
this probability by all other record terms before summing scenarios.
Impossible allocations contribute zero, including when a threshold
falls outside the family support. A complete count adds a probability
bounded by one. With bounded location and increasing scale, standardized
thresholds approach zero, interior to both standardized distributions.
The positive limiting probability preserves the LP3 divergence result.

After exporting the examples, run these commands in the export directory.

```console
ffa fit --ams classified-exposure-three-epochs.json --settings classified-exposure-three-epochs-gev.json --output pooled-gev
ffa fit --ams classified-exposure-three-epochs.json --settings classified-exposure-three-epochs-lp3.json --output pooled-lp3
```

The 1998–2000 count has one exceedance across epochs A, B and C.
The independent check enumerates S_A F_B F_C + F_A S_B F_C + F_A F_B S_C
in each joint scenario. Prior quadrature at 48 and 72 nodes per axis
gives the following reference means. Each sampled mean meets the same
six-standard-error criterion as the whole-period comparison above.

| Family | Location | Log-scale | Expected true AEP at 2 m³/s | Seed 87 AEP, 1,600 draws |
| --- | ---: | ---: | ---: | ---: |
| GEV | 0.980076 | -0.489797 | 0.135983 | 0.136526 |
| LP3 | 0.182969 | -0.465022 | 0.195251 | 0.195146 |

Undated magnitudes, true-frame detection, estimated shape, regional priors
for these families and mixed-frame frequency plots remain unsupported.

## Gumbel and annual-maximum GP with combined exposure and rating

Use `ffa-classified-exposure-shared-rating-gumbel-gp/1` when both the recorded
peaks and detection thresholds are measured flows. Assign each annual row
and each entire group or dated historical period to exactly one epoch.
Choose `classified_exposure_shared_rating_gumbel_bayesian` or
`classified_exposure_shared_rating_gp_annual_maxima_bayesian`. Use the
same free coordinates, fixed assumptions, supplied Gaussian prior and
explicit Normal proposal as for the corresponding systematic rating fit.
Only `not_assessed` precision is supported.

Run these synthetic examples in a new directory.

```console
ffa examples --output inputs
ffa fit --ams inputs/classified-exposure-shared-rating.json --settings inputs/classified-exposure-shared-rating-gumbel.json --output gumbel-history
ffa fit --ams inputs/classified-exposure-shared-rating.json --settings inputs/classified-exposure-shared-rating-gp.json --output gp-history
```

The eight-year source and two-epoch likelihood product above also apply
here. Transform every exact peak, including dated historical magnitudes,
with its epoch offset and density Jacobian. Transform count thresholds
and censor bounds with the same offset. The count probabilities require
no Jacobian. Sum the whole-record products using the original joint weights.

For GP, a **single joint scenario** must admit all peaks, finite upper
censor bounds and thresholds with any non-exceedances strictly above the
true lower endpoint L after transformation. A threshold at or below L
allows only exceedances. An exact peak at L is refused. For nonzero
offsets the two-spacing resolution check also covers required period
bounds and dated peaks. For negative xi check the moving upper endpoint
at each draw. Unsupported scenarios contribute zero without reallocating
their weights.

The systematic rating propriety argument applies with the number of
exact peaks increased by the number of dated historical magnitudes.
The remaining factors are probabilities bounded by one. The feasible
scenario has positive likelihood for sufficiently broad scales. The
same design and predictive moment conditions therefore apply. All
reported flow estimates describe true discharge. The GP fit uses annual
maxima with fixed location and fixed shape. Pooled groups, undated
magnitudes, true-frame detection and frequency plots remain unsupported
for these two estimators.

### Pooled counts for Gumbel and annual-maximum GP

With the same combined schema choose `pooled_group_shared_rating_gumbel_bayesian`
or `pooled_group_shared_rating_gp_annual_maxima_bayesian`. Keep dated periods
whole. Assign each year of a pooled, complete measured count to exactly one
epoch using `pooled_group_years`. The examples below use three epochs.

```console
ffa fit --ams inputs/classified-exposure-three-epochs.json --settings inputs/classified-exposure-three-epochs-gumbel.json --output gumbel-pool
ffa fit --ams inputs/classified-exposure-three-epochs.json --settings inputs/classified-exposure-three-epochs-gp.json --output gp-pool
```

At measured threshold T in scenario s, epoch e has non-exceedance
probability F(T exp(-b_se)). Use the complete-count convolution below and
multiply it by the remaining likelihood **inside** the scenario sum.
Each additional factor is a probability bounded by one. The whole-period
propriety and moment arguments therefore still apply subject to positive
joint support. Predictions use the unshifted distribution.

For GP, if T exp(-b_se) is at or below the fixed lower endpoint, all years
in that epoch must exceed T. Sum the sizes of the other strata in each
group. This capacity must cover the recorded non-exceedances in at least
one common scenario that also supports all other observations. Near-endpoint
transforms within two floating-point spacings at nonzero offset are refused.
Zero-likelihood scenarios retain their original weights in the mixture.
For negative shape the upper endpoint is checked at each draw.

The independent test enumerates which epoch contains the single exceedance,
uses SciPy distributions in the measured frame, checks the unshifted limit
and compares posterior quantities against 48- and 72-node prior quadrature.
It also checks that multiplying separately mixed likelihoods gives a different
answer. These examples do not admit unknown detection mechanisms, true-frame
thresholds, free GP endpoints or peaks-over-threshold data.

### Independent synthetic references

The table uses the 72-node prior quadrature above and the corresponding
SciPy measured distributions. For offset b, multiply both the true location
and scale by exp(b), retaining GP shape. Use the unshifted distributions
for the flow outputs. For the predictive quantile solve the posterior
mixture CDF at 0.9. The regression test evaluates that CDF at the sampled
predictive quantile, with the same 48-node cross-check and ratio standard
error as above.

| Family | Mean location | Mean log-scale | Expected AEP at 2 m³/s | Posterior mean of Q(0.9), m³/s | Predictive Q(0.9), m³/s |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gumbel | 1.078926 | -0.455471 | 0.215709 | 2.522899 | 2.561688 |
| GP | 0.5 fixed | -0.001947 | 0.271871 | 3.498655 | 3.514403 |

## One grouped count across two rating epochs

A gauge may have changed its rating during a period for which only the total
number of exceedances survives. Use this option when the measured threshold
was constant, detection was complete in every year and the rating epoch for
each monitored year is known. The allocation of exceedances to years remains
unknown. The original whole-period estimator continues to require one epoch
per period.

### Configuration and example

Use `ffa-classified-exposure-shared-rating-lognormal/1` with the explicit
estimator `pooled_group_shared_rating_lognormal_bayesian` and the existing
joint scenario vectors. Supply a Gaussian prior and Normal proposal in the
same ordered free coordinates. The value of `fixed_log_sd` selects one of
two fits. The versions below describe the supplied-prior two-epoch case.

| `fixed_log_sd` | Coordinates | Reported method version |
| --- | --- | --- |
| Numeric | `lognormal.mean_loge_flow` | `explicit-classified-exposure-shared-rating-lognormal-posterior/3` |
| Null | `lognormal.mean_loge_flow`, `lognormal.loge_sd_loge_flow` | `explicit-classified-exposure-shared-rating-lognormal-posterior/4` |

For the estimated case use a full positive-definite covariance for each
distribution. Both coordinates are sampled jointly. Use `not_assessed`
precision for either fit.

Each epoch must supply three disjoint membership lists.

- `annual_years` contains all its standalone annual rows, including any
  missing or excluded observations.
- `period_source_records` contains all its unsplit groups and historical
  periods. Historical periods with known peaks must stay whole.
- `pooled_group_years` lists the individual years of the remaining complete
  count-only groups. Each year appears exactly once. A group assigned this
  way must span at least two epochs, with at least one year in each. Leave
  its ID out of `period_source_records`. The disjoint source spans identify
  the group for every listed year.

At least one pooled group is required. An epoch may have only pooled years.
Report settings preserve each list, the joint scenario weights and the source
digest. `pooled_group_year_count` counts exposure years, including those
below threshold. Total counted years still include the other complete periods.

From a directory exported with `ffa examples --output examples`, run

```console
ffa fit --ams classified-exposure-shared-rating.json --settings classified-exposure-shared-rating-pooled.json --output pooled
ffa fit --ams classified-exposure-shared-rating.json --settings classified-exposure-shared-rating-pooled-estimated.json --output pooled-estimated
```

In both examples 1998 belongs to A, 1999 to B and one of those years exceeded
the measured threshold. The 1995-1997 history remains entirely in A. The
reported AEP and design flows refer to true discharge. Replay uses the same
`source-exposure.json` and `source-settings.json` command as the whole-period fit.

### Conditional likelihood

This is an independent extension of the [joint measurement model](#foundations-and-outstanding-qualification).
Fix the true-flow parameters and one complete scenario vector. For epoch i
with n_i group years and offset b_i, the exceedance probability is
`p_i = S_Q(T exp(-b_i))` and the complementary probability is
`f_i = F_Q(T exp(-b_i))`. Conditional independence of the annual maxima
makes the two epoch counts independent binomials. Observing only their total
k requires summing over the mutually exclusive possible counts j in epoch 1.

```text
L(k) = sum_j choose(n1,j) p1^j f1^(n1-j)
           * choose(n2,k-j) p2^(k-j) f2^(n2-k+j)
max(0,k-n2) <= j <= min(k,n1)
```

The two binomial coefficients already count all labelled patterns. There is
no extra multiplicity or density Jacobian for the total. With common offsets
this reduces to the usual binomial count by the binomial theorem. Multiply
each pooled term by the other terms in the same scenario before mixing across
joint scenarios. Averaging offsets or marginalizing each year separately
changes the model.

The implementation prepares at most `1 + min(n1,n2,k,n1+n2-k)` feasible
allocations per group, then combines their log probabilities with SciPy
`logsumexp`. A zero exponent contributes zero on the log scale. No yearly
exceedance pattern is sampled or selected. Each count term lies in [0,1].
The existing fixed-scale lognormal density bound and proper Gaussian prior
therefore still give a proper posterior and finite design-flow moments.

[Independent tests](../../tests/test_two_epoch_counts.py) enumerate all 32
labelled patterns in a five-year group split 3+2. For the fixed-scale example,
direct enumeration and Gauss-Hermite integration against the Gaussian prior
at 320 and 640 nodes give normalizer 0.00322550383627, posterior mean
0.202867252733 and expected AEP at 2 m3/s of 0.236220481814. At 4,000
draws with seed 87 the fit gives 0.203990 and 0.237738 respectively. Both
are within six independent reference standard errors. Output precision
remains `not_assessed`. Neither native defaults nor native equivalence
follow from this explicit model.

### Estimating log-SD with pooled counts

At each draw set the true log-flow SD to `exp(eta)` and evaluate both
epoch probabilities at that scale. The measured threshold must transform
to a finite positive flow in each epoch under every scenario. The existing
rating resolution check runs at each draw. An unresolved transform stops
the fit. No rejected draw is dropped or assigned zero weight.

For every finite (mu, eta) the two exceedance probabilities lie strictly
between zero and one. Every feasible total therefore has positive probability.
Multiplying by these bounded factors preserves the positive finite normalizer
proved [above](#estimated-scale-mathematical-admission). On any bounded mu
interval as eta tends to infinity, both probabilities tend to 1/2. The pooled
factor tends to `choose(n1+n2,k) / 2^(n1+n2)`, a positive constant even
for zero or all exceedances. Thus the same divergence argument holds for the
upper raw quantile mean (F > 0.5) and for every positive raw predictive
moment of order r, whose conditional value is
`R^r exp(r mu + r^2 exp(2 eta) / 2)`. The reported true-discharge
quantiles and pointwise limits remain defined.

The estimated example uses the same correlated prior and prior-matched
proposal as the estimated whole-period example. Independent Gauss-Legendre
integration over standard Normal u,v in [-10,10] uses
`mu=0.1+0.8u` and `eta=log(0.6)+0.05u+sqrt(0.12)v`. The integration
range applies only to the reference. Enumerating the two possible labelled
outcomes for the 1998-1999 group gives a normalizer of 0.002931603255 at
240 nodes per axis. The six summaries below change by less than 0.000001
between 160 and 240 nodes per axis.

| Quantity | Reference | 4,000 draws, seed 87 |
| --- | ---: | ---: |
| Mean mu | 0.206356 | 0.210188 |
| Mean eta | -0.508997 | -0.504246 |
| Variance of mu | 0.121844 | 0.124302 |
| Covariance of mu and eta | 0.019824 | 0.021403 |
| Variance of eta | 0.097989 | 0.102935 |
| Expected true-flow AEP at 2 m3/s | 0.232381 | 0.235254 |

Each fit value is within six case-specific reference standard errors.
For each quantity g, integrate `(L/E[L])^2 (g-E_posterior[g])^2` under
the prior, divide by 4,000 and take the square root. Use products centered
at the reference means for covariance and variance. These checks assess
sampler regression only. They do not measure hydrological uncertainty.

## Regional training and multiple rating epochs

For either lognormal exposure estimator, use the full [regional prior
object](../work/issue-63-regional-prior.md) and set the top-level field
`independent_regional_training` to `true` only if training is independent of
the local record and rating calibration. This is an explicit caller assertion.
The regional reference shift and covariance are applied once to the true-flow
parameters, outside the joint scenario mixture. Omit this field for the
original supplied prior. An overlapping or unidentified training set is refused.

For more than two epochs, the measured count likelihood is the coefficient
of z^k in the product of (f_i + p_i z)^n_i over all participating epochs.
Compute the coefficient in log space using the smaller of the two counts as
the polynomial index, interchanging f and p when counting non-exceedances.
At large estimated log-SD every p_i tends to one half, so the same moment
restrictions apply with n1+n2 replaced by the total exposure. Membership
and scenario requirements are unchanged. A bundled three-epoch example
combines both extensions.

```console
ffa fit --ams classified-exposure-three-epochs.json --settings classified-exposure-three-epochs-regional.json --output regional-rated
```

The reported method for these extensions identifies the prior, whole or pooled
membership and fixed or estimated scale. Check the original regional prior,
translated means, covariance, year counts and joint rating inputs in the
report before interpreting the true-discharge outputs.

## Remaining measurement-law and graphical admissions

- LN systematic exact and positive censor rows: fixed/estimated scale with
  supplied Gaussian prior, explicit finite joint epoch scenarios. No automatic
  regional-prior, zero-mass or native anchored-law admission.
- LN combined exposure: fixed or estimated scale in the explicit measured-frame
  whole-period case and the pooled estimator for complete count-only
  groups spanning two or more known epochs. Undated magnitudes,
  true-frame detection and zero-threshold
  laws remain unsupported for this rating model.
- Fixed-shape GEV and LP3 admit whole measured periods and pooled count-only
  groups spanning two or more explicitly assigned epochs.
- Gumbel and fixed-location, fixed-shape GP admit systematic rated records and
  whole measured periods and explicitly pooled complete measured counts.
- For GEV, LP3, Gumbel or GP beyond the cases above, the conditional density/Jacobian
  and CDF transform can be composed when the true-discharge support is
  established, but family-specific priors, moving endpoints, nonpositive
  support, exact-density singularities, moment existence and actual posterior
  references require separate admission with #63/#62. No POT substitution.
- A true-flow model curve and its posterior limits may be reported as true
  discharge. Observed measured plotting positions belong to a measured-flow
  display; they cannot be relabelled as observed true discharge. Unknown-year
  counts have no measured magnitudes or invented empirical markers. A
  corrected-flow marker/interval would need an explicit conditional posterior
  estimand incorporating scenario responsibilities, censoring and membership.
  Keep optional mixed measured/true frequency plots refused until #7/#9
  coordinate these semantics. Do not attach native equivalence to any pairing.
