# Installed classified exposure, version 1

The installed workflows use caller-declared exposure and independently specified likelihoods.
See the [delivery matrix](../initial-delivery-matrix.md) for fit, rating and threshold admissions
and [tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) for acceptance receipts.
Native project interpretation and qualification are separate. For lengths, see the
[depth and elevation declarations](depth.md) and their narrower workflow limits.

For discharge, the separate UTF-8 source JSON schema `ffa-classified-exposure/1` declares the physical discharge
unit, year definition, source name and exact classification
`caller_asserted_disjoint_classified_annual_maximum_exposure`. The settings schema
`ffa-classified-exposure-lognormal/1` pins SHA-256 of the **actual source bytes**, including their
line endings. Every source value, bound and threshold is a decimal string; JSON binary numeric
tokens are not accepted for source discharges. Raw bytes preserve even the original spelling.
Conversions to binary64 for likelihood evaluation and graph coordinates are distinct from exact
decimal comparison and rank ordering. Unknown fields and duplicate JSON keys are refused.

## Discharge units

For a series recorded in litres per second and a model in cubic metres per second, set
`"source_discharge_unit": "L/s"` and `"discharge_unit": "m3/s"` in the source JSON.
Update `source_sha256` in the fit settings after editing. A source threshold of `"10000"`
then means 10 m³/s. Use the **effective** unit for all dimensional fit settings, including
reference discharges, priors, locations, advisory thresholds and requested discharges.

| Canonical unit | Accepted declarations for conversion | Equivalent flow |
| --- | --- | --- |
| m3/s | `m3/s`, `m³/s`, `m^3/s`, `cumec`, `cumecs` | 1 |
| L/s | `L/s`, `l/s` | 1000 |

Both directions are supported. The parser trims surrounding whitespace for matching and
preserves the declared spellings. It shifts all annual values (including retained exclusions),
censor bounds, measured historical peaks, group and period thresholds and plotting thresholds
before checking ranks and fitting. It preserves decimal precision and rejects overflow or
nonzero values that would become zero in binary64. Inspection and fit settings record both
labels. Positions and historical rank CSVs use `effective_decimal_discharge` and `unit`
when the source unit is explicit. The source snapshot retains the original values and units.

Without `source_discharge_unit`, all discharges share the required `discharge_unit`.
Existing custom labels remain caller assertions and trigger no conversion. For marked history,
declare both units in the source JSON and keep the reporting law in the effective unit.
[Low-flow approval](installed-low-flow.md#explicit-conversion-between-ls-and-m³s) requires
the analyst to declare the effective threshold unit for converted records.

### CSV settings

Keep the CSV header and measured values unchanged. Put the following two fields in the
fit settings (inside `model` for `ffa-fit/2`) for exact or classified CSV recorded in L/s.

```json
{
  "source_discharge_unit": "L/s",
  "discharge_unit": "m3/s"
}
```

In this example an AMS of 1500 becomes 1.5 m³/s. The same rule applies to the classified
Value, Lower and Upper columns. Keep settings such as an ARR threshold or GP location in
m³/s. If a source hash is required, hash the original CSV bytes. Inspection of the CSV
alone cannot see the settings. Use `ffa validate` with both files before fitting.
Report comparisons reject different interpretations of the same CSV scale. See
[frequency conventions](../frequency-conventions.md) for F, AEP, EY and ARI.

### Quantity and reference level

Declare water depth or water elevation explicitly for the admitted [depth workflows](depth.md).
Discharge is the default. A depth is measured above a fixed reference surface; for example,
a level of 102.4 m AHD above a fixed bed at 100.0 m AHD gives 2.4 m of depth. The depth adapter
converts any declared elevation bounds and historical thresholds using the same reference before
the fit or rank calculation.

## Records and thresholds

All source observations, counted groups, historical periods and known historical peaks have
globally unique nonempty record IDs. Annual rows are explicitly systematic and retain kind,
value, lower/upper bounds and reason (null where not applicable; reason required for exclusion).
Missing and excluded rows reserve their year but add no likelihood and cannot be reallocated.
A group declares classification, inclusive start/end years, a positive threshold and integer
counts at-or-below and above, which must exhaust the interval. A historical period declares its
inclusive span, threshold, year-labelled measured exceedances, the exact remaining-year membership
and both remaining counts. These counts must exhaust that membership; unmeasured exceedances
remain exchangeable and are never assigned to particular years. No period can overlap another
period or a separately listed annual row. Unlisted years are not inferred.

The single-threshold form of the optional plotting object declares monitored kind, common positive threshold, exact
monitored and gauged year memberships. Set it to null if no supported plot is requested.
It must describe the entire admitted source: fully gauged additional years have exact positive
measurements; monitored years have measured exceedances and fully accounted below-threshold
observations/groups. Group and historical thresholds must equal the declared decimal threshold;
the standard declaration requires every exceedance to have a measured peak. Gaps, omitted
rows and right/interval censoring fall outside this single-threshold contract. The separate
[historical count rank declaration](../methods/frequency-plots.md#historical-counts-with-unknown-magnitudes)
allows count-only exceedances at one threshold and retains rank ranges for measured peaks.
This uses #46's existing Stedinger et al. (1993) single-threshold implementation; the
likelihood may admit cases for which that plotting law is not available. The alternative
`historical_multiple_thresholds` declaration names existing historical IDs and gauged years.
The [multiple-threshold example and risk-set equations](../methods/frequency-plots.md#historical-surveillance-at-several-thresholds)
describe its narrower measurement and completeness requirements.

The independent `systematic_censor_rank_bounds` declaration has no threshold or
period membership fields. Declare every systematic year consecutively with at least
one positive exact peak and at least one left, right or interval censor. To include
missing or excluded years, also set `"rank_population": "informative_years"` in
`plotting`. This ranks only informative rows, which may all be exact when omissions
are declared. Grouped and historical exposure require a separate plotting law. The source adapter uses
original decimal endpoint ordering. It neither changes the likelihood's censor
terms nor invents a source discharge or rank. See the
[rank-envelope convention and worked example](../methods/frequency-plots.md#systematic-censor-rank-bounds)
for the bounds, explicit unsupported cases and companion coordinate CSV.

The accepted fixed-scale settings supply fixed **log SD** (natural logarithm of the SD of
ln(Q/reference)), explicit positive reference discharge, supplied Gaussian prior and an
explicit Gaussian proposal in `lognormal.mean_loge_flow`, plus sampler RNG, seed, draw and
weight controls and requested outputs. The estimated-scale fit extends the same
schema with an explicit null fixed_log_sd and two-coordinate prior/proposal.
Use null precision for ordinary fits or select [approximate Monte Carlo standard errors](../wp08-bayesian-cli.md#systematic-fixed-shape-gev-and-lp3-and-classified-lognormal-exposure)
for expected AEP and predictive discharge.
The posterior uses the existing likelihood, sampler and output bridge without inventing defaults.

## Synthetic reference and replay

`classified-exposure.json` combines four fully gauged years (13, 8, 6, 3) and six historical
years at threshold 10: one measured peak (15), five known non-exceedances, split between a
historical period and a count-only interval. The independent likelihood in log-location mu is
Phi(-mu)^5 times the product of five unit-SD Normal densities at ln(Q/10)-mu divided by Q.
A standard Normal prior and proposal are used. Independent midpoint integration with 4,001 and
8,001 cells on [-8, 8] gives E[mu] = -0.6057014075048656 and E[AEP(10)] = 0.2835482191623322.
The direct SNIS variance coefficients are 0.16587273200710628 and 0.017342495239835436.
The exact AEP positions for Q=15,13,8,6,3 are 3/55, 8/55, 7/20, 3/5, 17/20.
These independent reference calculations are not production test execution or general precision guarantees.

Run the fixed-scale example from the exported examples directory.

```console
ffa fit --ams classified-exposure.json --settings classified-exposure-settings.json --output exposure-report --frequency-report
```

The normalized report records the declared and informative year counts and the original source IDs
of every likelihood term. The ledger is evaluated at the posterior mean log-location, not an
expected log likelihood. Source observations and exchangeable memberships remain in the
byte-identical `source-exposure.json` snapshot. The settings bytes are independently hashed and
retained in `source-settings.json`. The plots add `exposure-positions.csv`, containing exact-rational
AEP and decimal discharge with source ID and stratum rank, plus the ordinary SVG, coordinate CSV
and HTML. Both numeric and graphical reports retain distinct output estimands and unassessed
numerical precision. The fixed-scale contribution was integrated through #70 and the
estimated-scale contribution through #89 and #152.


## Estimated log-SD continuation (Assignment K; Refs #9/#7)

The same source schema, source bytes, source identity and settings version apply.
An explicitly null `fixed_log_sd` selects two free coordinates, in the exact order
`lognormal.mean_loge_flow`, `lognormal.loge_sd_loge_flow`. Supply both means and the
full positive-definite covariance for the prior and independent proposal. No coordinate
Jacobian is added to the prior, which is already a density in (mu, eta), where
eta = ln(sigma). In discharge space the exact annual density retains 1/Q.
The likelihood, multiplicities and classification remain unchanged. Precision remains
null; no rating, regional-prior provenance, zero-threshold or unknown-year admission.

The fixed-scale method identity and scalar ledger coordinate are unchanged. The
estimated method identity is `explicit-classified-exposure-estimated-scale-lognormal-posterior/1`.
The joint ledger is evaluated at the two posterior coordinate means (not the mean
likelihood or the mean log likelihood); its ordered coordinate names and estimated
covariance are recorded. Original decimal source tokens and period membership
remain in the byte-pinned source snapshot. The single-threshold positions do not
depend on the fitted scale; unsupported plots still fail closed.

### Posterior support and moments

For finite positive source discharges/bounds and finite exposure, write
Y = ln(Q/reference), with Normal(mu, exp(eta)) law. The joint supplied prior is a
proper nondegenerate Gaussian in (mu, eta); its proposal is independently specified.
The likelihood is positive on finite real coordinates in exact arithmetic. Every
probability factor is at most one; each exact density is bounded by
exp(-eta)/(Q sqrt(2 pi)). Multiplicities are finite constants. With r exact
measurements the resulting bound is C exp(-r eta), integrable against the
Gaussian. Consequently the posterior is proper, has finite polynomial coordinate
moments and finite exponential moments of every linear coordinate functional
(even tied exact observations cannot defeat this bound).

The conditional design quantile is reference * exp(mu + exp(eta) z_F).
For F <= 0.5 its positive powers are bounded by reference^h exp(h mu),
h > 0, and hence have finite posterior expectations. For F > 0.5,
restrict mu to a fixed compact interval and take eta to positive infinity:
exact density and finite interval censor probabilities are asymptotically positive
constants times exp(-eta), while one-sided censor/count factors tend to positive
constants. The Gaussian prior contributes at worst an exponential quadratic decay.
The factor exp(h z_F exp(eta)) dominates both; every positive power of the
upper design quantile has divergent posterior mean. The same argument with
exp(h mu + h^2 exp(2 eta)/2) gives divergence of positive raw predictive
moments. Log-quantile polynomial moments are finite by the exponential-linear
Gaussian bound. Posterior quantile limits and predictive quantiles at probabilities
strictly inside (0,1) are finite population quantities. Binary64 numerical
representability and sampled precision are separate; no truncation or finite
sentinel replaces a divergent mean.

### Independent mixed reference

Use the same mixed systematic/count/historical synthetic data as
[the internal fixed-scale reference](historical-exposure-posterior.md).
The covariance is ((0.64, 0.096), (0.096, 0.16)), means (0, 0);
reference discharge 2. The proposal equals the prior for this regression only.
For independent standard Normal coordinates u,v, evaluate
mu = 0.8 u, eta = 0.12 u + sqrt(0.16 - 0.12^2) v.
The likelihood is the direct product of two lognormal densities, three censor
probabilities and two binomial count terms (both multiplicities 3).
Integrate against the product standard Normal density, using midpoint cells on
[-9,9]^2. Locally executed independent NumPy/SciPy special-function arithmetic
at 201, 401 and 801 cells per axis agrees to the displayed precision. At 401:
normalizer 3.7024646506764644e-5; relative prior-proposal normalizer variance
coefficient 1.3096249546258896.

| Functional | Posterior reference | SNIS variance coefficient |
| --- | ---: | ---: |
| E[mu] | 0.04500190789633006 | 0.10854485799483884 |
| E[eta] | -0.07122114917487074 | 0.20455485314330457 |
| E[mu²] | 0.10453829137566424 | 0.021472773414086745 |
| E[eta²] | 0.1065423040084098 | 0.04387691981991664 |
| E[mu eta] | -0.007737368368444098 | 0.010477108450015708 |
| E[AEP(2 exp(0.5))] | 0.3162600861855383 | 0.018581515924789318 |

For each functional g, the variance coefficient is E_prior[(L/Z)^2 (g-E[g])^2].
The normalizer coefficient is E_prior[(L/Z-1)^2]. Independent Python Random
simulation (seed 87, 3200 draws) gave Zhat = 3.58989413039501e-5,
ESS 1365.1053, max weight 0.001562551. Regression compares actual sampler
densities and outputs against six independent reference standard errors; this
is a case-specific comparison, not a general numerical precision guarantee.

### Installed single-threshold example

Copy the existing source and the new `classified-exposure-estimated-settings.json`
from the installed examples; run:

```console
ffa fit --ams classified-exposure.json --settings classified-exposure-estimated-settings.json --output estimated-exposure --frequency-report
```

For the ten-year single-threshold source, use the same correlated Gaussian prior
and proposal as above, but reference 10. A separate direct density/CDF integral
gives Z = 1.0033154027816497e-8, E[mu] = -0.5048360632167747,
E[eta] = -0.29919208549717746 and E[AEP(10)] = 0.2587808893583806.
SNIS variance coefficients are 0.15241915901800762, 0.2605825550267011 and
0.03143004602824103. At F=0.2 and 0.5 the raw mean design quantile is finite;
at F=0.9 it is undefined by divergence. All three predictive quantiles and
pointwise parameter uncertainty intervals remain separate. The numerical-only and
plotted output bytes must match; observed positions remain the same exact fractions.

This example uses dated measured peaks. Separate [marked-history examples](#fixed-scale-lognormal-fit-for-measured-peaks-without-dates)
cover numerical fitting of undated peaks under a declared reporting law.


The mixed-source installed regression constructs the complete source bytes from
the synthetic case, uses explicit null plotting, retains missing/excluded rows,
and verifies refusal of a requested unsupported frequency plot. The direct
standard-library midpoint reconstruction in the posterior regression provides
a rerunnable independent numerical check in addition to the frozen reference.

### Unknown-year historical magnitudes and reporting assumptions

The original `ffa-classified-exposure/1` source format requires a year for each measured historical
peak. An undated magnitude alone cannot establish its exposure, its probability
of discovery or whether it duplicates another flood. No native flags or
unmatched historical data are converted to observations.

The `MarkedHistoricalPeriod` model in `likelihood.py` supplies a likelihood
for distinguishing absent dates from absent measurements. Stedinger and Cohn
(1986, [Water Resources Research 22, 785–793](https://doi.org/10.1029/WR022i005p00785))
distinguish known historical flood magnitudes from threshold counts. See also
ARR Book 3 §§2.6.3.1–2.6.3.3 for the likelihood basis. The mixed reporting
experiment below is an independent derivation. These references do not establish
its reporting probabilities for any actual record.

Assume n independent annual maxima with the same continuous distribution and
complete detection above one constant positive threshold T. For each detected
exceedance the record independently retains its year and exact magnitude with
probability a, only its exact magnitude with probability d, or only its existence
with probability c. These three fixed probabilities sum to one and must be
supplied explicitly. They do not depend on the flow, year or model parameters.
Detection must be complete even when the measurement is missing.

There are r dated measurements, m further magnitudes reported in strictly
increasing order without years, k count-only exceedances and b=n-r-m-k
non-exceedances. All counts except the dated events are unlabelled by year.
Every remaining year is eligible for every undated measurement. With S=1-F,
the joint density for that particular record is

    (n-r)!/(k! b!) * a^r d^m c^k * product_{all r+m measured} f(q|theta)
        * S(T|theta)^k * F(T|theta)^b.

The r dated peaks occupy fixed years. There are (n-r)!/(n-r-m)! injections
of the m sorted values into distinct remaining years. Choosing k of the
remaining n-r-m years for count-only events gives the displayed coefficient.
The density already accounts for exceeding T. Dividing measured densities
by S without including the exceedance-count law would change the posterior.
Reporting factors cancel from the conditional parameter posterior but matter
to the evidence. A randomly permuted list, selective discovery of the largest
events or a fixed measurement quota would require a separate sampling law.

For example, five years with one dated peak, two undated peaks, one count-only
exceedance and one non-exceedance have 24 assignments. At (a,d,c)=(1/4,1/2,1/4)
the combined coefficient is 24/64. The synthetic checks in
`tests/test_marked_history.py` sum every assignment, compare quadrature of
the evidence and posterior rate mean with analytic gamma integrals, and
integrate two sorted peaks to recover the binomial probability of exactly
two exceedances when d=1.

The typed internal preparation uses the original period identity, reserves its
entire interval against other periods, groups and all annual rows (even missing
and excluded), and retains one ledger term per period. No years are assigned.
This law requires distinct exact flows above T in consistent units. Ties from
rounding, uncertain membership, incomplete detection, changing thresholds,
rating epochs, uncertain duplication, subannual peaks or restricted date windows
need different evidence and a new observation model. An interval without a
record cannot be counted as a non-exceedance outside a declared complete period.

### Fixed-scale lognormal fit for measured peaks without dates

Export the synthetic inputs and run the independent marked-history example.

```console
ffa examples --output examples
ffa fit --ams examples/marked-history.json --settings examples/marked-history-settings.json --output marked-fit
ffa fit --ams marked-fit/source-exposure.json --settings marked-fit/source-settings.json --output marked-replay
```

Use `ffa-marked-history/1` only if the historical record covers **every**
exceedance of one constant positive measured-discharge threshold. Each
`periods` entry supplies an inclusive span, exact `dated` peaks and sorted
`undated` peaks with distinct identifiers. A peak without a year has only
`id` and `value`. It belongs to one period. List every year except the dated
peak years in `eligible_years`. The number of eligible years equals the
number of undated peaks plus `count_only` (exceedances without a measured
value) plus `count_at_or_below`. Do not include a measured peak in either
count. All exact peaks in each period must be distinct and above threshold.
Use decimal strings for flows. The optional systematic evidence belongs in
the required `annual` array, which may be empty. Use unique IDs throughout.
No year can belong to two periods or to a period and an annual observation.

The optional `source_discharge_unit` applies to the annual observations and
bounds, constant detection threshold, dated peaks and undated peaks. For
example, with `source_discharge_unit` set to `L/s` and `discharge_unit` set
to `m3/s`, a threshold of `"10000"` and an undated peak of `"15000"` appear
as 10 and 15 m³/s in `historical_threshold` and `marked_periods`. The original
values remain in `source-exposure.json`. Counts, eligible years and reporting
probabilities stay unchanged.

Select `ffa-marked-history-lognormal/1` with estimator
`marked_history_lognormal_bayesian`, source format `marked_history_json`
and the SHA-256 of the exact source bytes. Supply a positive reference
discharge and the fixed natural logarithm of the standard deviation of
ln(Q/reference). Thus `fixed_log_sd: 0` fixes this standard deviation at 1.
Use the existing single-coordinate supplied Gaussian prior, Normal proposal,
sampling and output controls, with null precision. In `reporting`, identify
the independent evidence for the retention law in `source`, repeat the
effective `discharge_unit` and year definition, and supply the three probabilities
as decimal strings. They must sum to one, and each observed category requires
positive probability. One reporting law and threshold apply across all
periods. Supplying the declaration is an analyst assertion. The toolkit
cannot verify coverage, independence, or whether two differently named
records describe the same flood. Do not estimate reporting probabilities
from this fit or assume the synthetic example applies at a real site.

The result includes the original source and settings bytes, both hashes,
the reporting law, period memberships, counts and exact measured values.
The likelihood ledger reports one contribution per annual row and monitored
period at the posterior mean coordinate. The ledger includes the reporting
and assignment factors. It is not a marginal likelihood. Frequency plots,
rating error, mixed observation frames, other families and native source
interpretation remain outside this schema.

The example's five monitored years and two gauged years supply seven annual
opportunities. In `tests/test_marked_history_workflow.py`, independent quadrature
of the two gauged densities, the period term above and the supplied standard
Normal prior gives posterior mean log-location 0.29722709, expected AEP
0.60972824 at 10 m³/s and posterior mean 1% AEP quantile 147.6973 m³/s.
The fixed-seed regression allows absolute differences of 0.02 and 0.01 for
the first two outputs and 2.5% relative difference for the last. These are
synthetic regression checks. Per-output Monte Carlo precision remains
`not_assessed`.

### Estimated-scale lognormal fit for measured peaks without dates

The reporting probabilities and the threshold remain fixed when estimating
the log-flow standard deviation. For each period, the number of possible
assignments and the product of the reporting probabilities are finite,
positive constants independent of the two fitted coordinates. In the
[posterior support argument](#posterior-support-and-moments), count every
dated and undated measurement as one density. For r exact peaks across the
record the likelihood is bounded by C exp(-r eta) with a finite constant C.
Multiplication by the proper bivariate Gaussian prior gives finite evidence
and finite exponential moments of every linear function of the coordinates.
All admitted likelihood terms are positive at finite coordinates.

For bounded location and eta tending to positive infinity each measured
peak density is asymptotic to exp(-eta)/(Q sqrt(2 pi)). Both threshold
tails approach one half. The period therefore contributes only exponential
decay in eta, so the same divergence argument applies. Raw posterior
design-flow means exist at F <= 0.5 and diverge above 0.5. Positive raw
predictive moments diverge. The fit reports finite predictive quantiles
and posterior design-flow limits, and omits divergent means. Precision
remains `not_assessed`.

Set `fixed_log_sd` explicitly to `null` in the same settings schema.
Supply a proper joint Gaussian prior and explicit Normal proposal, both
in the order `lognormal.mean_loge_flow`, `lognormal.loge_sd_loge_flow`.
These are the mean of ln(Q/reference) and the natural log of its standard
deviation. A one-coordinate prior or proposal is invalid for this fit.
The method version is `explicit-marked-history-estimated-scale-lognormal-posterior/1`.
The ledger is evaluated at both posterior coordinate means. The reporting
probabilities affect the ledger even though their constant factor cancels
when the posterior is normalised.

```console
ffa fit --ams examples/marked-history.json --settings examples/marked-history-estimated-settings.json --output marked-estimated
ffa fit --ams marked-estimated/source-exposure.json --settings marked-estimated/source-settings.json --output marked-estimated-replay
```

The supplied prior and proposal both use the correlated Gaussian in the
[earlier mixed reference](#independent-mixed-reference). For the five exact
measurements and two count observations, independent integration over
standard Normal coordinates gave the following results. The midpoint grids
on [-9, 9] squared at 141 and 201 cells per axis agreed to the precision
shown. The evidence density was 2.75965851e-10 in the supplied units.

| Quantity | Independent integral | Example with seed 87 and 3,200 draws |
| --- | ---: | ---: |
| Mean log-location | 0.280456 | 0.284540 |
| Mean log-SD coordinate | -0.231362 | -0.225531 |
| Expected AEP at 10 m³/s | 0.634983 | 0.635419 |
| Posterior mean design flow at F = 0.5 (m³/s) | 13.8844 | 13.9487 |

For the estimated 90th predictive percentile of 40.7861 m³/s, direct
integration of the mixture CDF gives 0.902335. The regression checks
this probability, the reported first and second coordinate moments,
the expected AEP and the median-probability design mean within six
asymptotic sampling standard errors calculated by independent integration.
These tolerances apply to this synthetic example alone.

### GEV, LP3 and Gumbel fits for measured peaks without dates

Use the same `ffa-marked-history/1` source and reporting law as in the
[lognormal examples](#fixed-scale-lognormal-fit-for-measured-peaks-without-dates).
From the directory where the examples were exported, fit and replay using the
saved inputs.

```console
ffa fit --ams marked-history.json --settings marked-history-gev-settings.json --output marked-gev
ffa fit --ams marked-history.json --settings marked-history-lp3-settings.json --output marked-lp3
ffa fit --ams marked-history.json --settings marked-history-gumbel-settings.json --output marked-gumbel
ffa fit --ams marked-gev/source-exposure.json --settings marked-gev/source-settings.json --output marked-gev-replay
```

| Workflow and estimator | Free coordinates in order | Other family settings |
| --- | --- | --- |
| `ffa-marked-history-fixed-shape-family/1`, `marked_history_gev_bayesian` | `gev.location`, `gev.log_scale` | `fixed_shape` is EVT xi greater than −1. Use a null reference discharge. |
| `ffa-marked-history-fixed-shape-family/1`, `marked_history_lp3_bayesian` | `lp3.mean_loge_flow`, `lp3.loge_sd_loge_flow` | `fixed_shape` is the skew of ln(Q/reference). Use a positive reference discharge. The shape may be zero or have magnitude at least 1.6e-5 and below 2. |
| `ffa-marked-history-gumbel/1`, `marked_history_gumbel_bayesian` | `gumbel.location`, `gumbel.log_scale` | Use null reference discharge, fixed location and fixed shape. |

All three use a supplied, proper joint Gaussian prior in the free coordinates.
GEV and LP3 require an explicit Normal proposal and `precision: null`. Gumbel
uses the supplied prior as its proposal (`{"law": "supplied_prior", "gamma": 1}`)
with `precision: {"mode": "not_assessed"}`. The reporting law weights the
likelihood ledger but its fixed probabilities cancel when normalising the
posterior. Quantiles at the posterior mean coordinates, posterior uncertainty
limits and predictive quantiles describe different quantities.

GEV and Gumbel use raw discharge coordinates and can assign probability to
nonpositive flows. Their population log10 design-flow moments are withheld.
LP3 uses the discharge density `f_Y(ln(q/reference))/q` for both dated and
undated measured peaks, where `Y = ln(Q/reference)`. With estimated log-scale,
LP3 raw design means diverge when the fixed-skew standardised design quantile
is positive. The example reports a predictive 90th percentile and design-flow
limits at that probability. GEV with positive shape has divergent predictive
absolute moments of order `h` when `h × xi ≥ 1`.

The [independent checks](../../tests/test_marked_history_families.py) enumerate
the 24 eligible-year assignments, evaluate the reported period likelihood
with SciPy distribution functions, and integrate the prior using 48- and 80-node
Gauss–Hermite rules per dimension. They compare both coordinate means, expected
AEP at 10 m³/s, the design mean at F = 0.2 and the mixture CDF at the reported
90th predictive percentile. A separate check confirms equality of the Gumbel
and zero-shape GEV likelihoods at matching coordinates. The source snapshots
retain each undated mark and its eligible years. The workflows admit complete
detection and fixed independent reporting, with no rating, graphics, GP or
native qualification.

## Fixed-shape GEV and LP3, estimated log-scale (Refs #8/#9/#63)

The additive settings schema `ffa-classified-exposure-fixed-shape-family/1` consumes the same
byte-pinned source schema and complete membership validation. Choose estimator
`classified_exposure_gev_bayesian` or `classified_exposure_lp3_bayesian`. Explicitly supply
`fixed_shape` (EVT xi for GEV, log-flow skew for LP3), null GEV reference or a positive LP3
reference, supplied Gaussian prior and explicit Gaussian proposal in the existing ordered
family location/log-scale coordinates. Estimated location and log-scale are intrinsic to this
schema; a fixed scale/location, estimated shape, rating or regional prior field is not admitted.
Set precision to null for unassessed precision or select [approximate Monte Carlo standard errors](../wp08-bayesian-cli.md#fixed-shape-gev-and-lp3-exposure)
for expected AEP and predictive discharge. Numerical reports and exact source/settings replay are supported.
The [known-year historical plots](../methods/frequency-plots.md#historical-gev-and-lp3-frequency-reports)
require a single or multiple historical threshold declaration and measured exceedances.
Independent [systematic GEV and LP3 rank envelopes](../methods/frequency-plots.md#systematic-gev-and-lp3-examples)
require an explicit systematic declaration. For left-censored GEV records the lower
coordinate stays blank. LP3 uses zero as the display limit of its positive support.
The two mixed-source examples below contain count-only exceedances and still refuse frequency
reports. No zero-threshold law or unknown-year magnitude is admitted.

The [estimated-scale family mathematics](../wp06-estimated-scale.md) uses the same kernels,
shape restrictions, support checks and moment classification. At threshold T let F=F(T) and
S=1-F. A complete count of b at/below and a above contributes binom(a+b,a) F^b S^a.
For a historical span, apply this factor only to the remaining exchangeable years after removing
all known-year peaks, and multiply by each measured peak's unconditional density once.
LP3 densities in discharge have the 1/Q Jacobian; probability and count terms do not.
This is the existing prepared likelihood and ARR Book 3 Chapter 2 sections 2.6.3.1–2.6.3.3,
not a vendor-default law. The report retains original membership and a term ledger evaluated
at the posterior mean coordinates (not the mean log likelihood).

The systematic estimated-scale propriety/moment proof extends directly: each finite count
factor is bounded by its binomial coefficient. At large scale on a compact location strip,
threshold CDF and survival tend to interior constants, and known peaks add one exp(-eta)
factor each, just as systematic exact measurements. Thus finite Gaussian moments and the
existing GEV/LP3 divergent moment conditions are unchanged by these complete count factors.
GEV predictive absolute moments of order h diverge for h*xi >= 1; positive raw LP3 predictive
moments diverge for every admitted skew, while raw design-quantile means depend on the sign
of the standardized quantile. No finite sample is used to label a divergent population mean.

### Original synthetic examples and independent references

Both examples declare 13 years, 11 informative: one exact gauged peak (9), left censor at 8,
right censor at 11, interval [7,12], one missing and one excluded year; a group of 3 at threshold
9 (2 below, 1 above); a historical span of 4 with one known peak 14 and 3 remaining years at
threshold 10 (2 below, 1 above). Physical flows are in m3/s. The direct likelihood is
`f(9) F(8) S(11) [F(12)-F(7)] 3 F(9)^2 S(9) f(14) 3 F(10)^2 S(10)`.
For LP3 the density uses scipy.stats.pearson3 on ln(Q/10) divided by Q; for GEV it uses
scipy.stats.genextreme with c=-xi. Independent Linux CPython 3.13.5/SciPy 1.17.0 quadrature
used tensor Gauss-Hermite orders 40, 80 and 120 for smooth expectations, and midpoint grids
401 and 801 on [-8,8]^2 whitened coordinates for weighted design limits. These are reference
calculations, not a completed Toolkit run or independent reviewer disposition.

| Family shape | Normalizer | Mean location | Mean log-scale | Expected AEP at 10 | 90% design median | 90% predictive quantile |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GEV -0.2 | 1.5470234385e-5 | 9.3968268210 | 1.0724317808 | 0.5510901969 | 14.6793 | 14.8457385158 |
| GEV +0.2 | 1.2171890434e-5 | 9.3183620977 | 1.0607380899 | 0.5468972453 | 17.5189 | 17.6932834521 |
| LP3 +1 | 3.0665689881e-5 | -0.0126313764 | -0.9317499338 | 0.4218450001 | 16.7381 | 16.9641780621 |
| LP3 -1 | 2.4491140e-5 | -0.0468464442 | -0.9397928937 | 0.5130955710 | 14.7624 | 15.0524398263 |

The displayed design median uses p=0.9 and is not a predictive quantile or a confidence limit.
The 3200-draw original examples use correlated prior/proposal with SDs (0.8,0.15) for GEV,
(0.1,0.15) for LP3 and correlation 0.3, centered at (10,ln(3)) or (0,ln(0.4)).
These settings are synthetic, not engineering or native defaults.

```console
ffa fit --ams classified-exposure-gev.json --settings classified-exposure-gev-settings.json --output gev-exposure-report
ffa fit --ams classified-exposure-lp3.json --settings classified-exposure-lp3-settings.json --output lp3-exposure-report
ffa fit --ams gev-exposure-report/source-exposure.json --settings gev-exposure-report/source-settings.json --output gev-exposure-replay
```

The [#163 integration PR](https://github.com/Chain-Frost/ffa-toolkit/pull/163) records
the routine and full scientific checks and independent coordinator review. The integration
receipt and current acceptance status are tracked in [#1](https://github.com/Chain-Frost/ffa-toolkit/issues/1).
