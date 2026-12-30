# Bayesian CLI workflows

## Practical low-discharge advisories (issue #150)

For discharge fits, `ffa fit` accepts the optional numeric key
`low_discharge_warning_threshold`, in the declared discharge units.
[Depth and elevation fits](work/depth.md) do not support discharge advisories.
The default physical threshold is **0.001 m3/s (1 L/s)**. Recognized
units are m3/s (including m³/s and m^3/s), cumec(s), L/s, ft3/s
(including ft³/s and ft^3/s), cfs, and ML/d or ML/day. Unrecognized
units are not assumed to be SI; supply a positive finite threshold
explicitly in the declared unit to enable the advisory.

After a fit, one advisory summarizes positive exact observed peaks
below the threshold (including known historical peaks where admitted),
and another summarizes positive calculated discharge result rows below
it. Each gives a count, minimum and affected years or result-row
identities (first eight, with remaining count). Values equal to the
threshold do not trigger it. The warnings appear on standard error and
in the analysis report; the effective threshold and its origin are
recorded in report settings. The original settings bytes and hashes
remain the source of replay.

This is a practical measurement-resolution review flag, not a gauge
accuracy certificate, statistical PILF screen, exclusion, adopted
censor threshold or new zero-flow model. Observations, censor
classifications, likelihood, fitted parameters and result values are
not changed. Censor bounds/counts, missing and excluded records,
probabilities, log-flow moments and internal Monte Carlo particles
are not treated as small observed or calculated discharges.
Existing zero/negative-flow admission and warning rules remain in force.

An unresolved interior numerical likelihood still fails explicitly.
The checked GEV log-density operation handles SciPy intermediate
exponential overflow locally and validates the final log result.
No general warning suppression or arbitrary-precision recovery is used.

## Explicit lognormal Bayesian file-to-report workflow

**Library-first repair (2 December 2026, merged [#104](https://github.com/Chain-Frost/ffa-toolkit/pull/104)):** `fixed_budget_reference/1` and its eight routes are withdrawn from the CLI. The ordinary fits remain supported; `fixed_budget` retains the known-scale exact-record conjugate audit only. The formerly admitted reflected-record audit is now explicitly indeterminate with no audit streams attempted. Use explicit `not_assessed` for ordinary censored or estimated-scale fits. No fit or estimand is changed. Historical route descriptions and the former precision example below are retained for traceability only; do not run them as current settings. Choose an explicit supported mode; no silent migration or certificate claim. See [#5](https://github.com/Chain-Frost/ffa-toolkit/issues/5).

The bounded #6 workflow is installed; the [supported-calculation matrix](initial-delivery-matrix.md)
records additional family/exposure/rating admissions and remaining work. See [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1)
for accepted heads and actual qualification receipts. The earlier #53/#55 and #59/#65/#68/#69
certificate contributions remain historical evidence, not current controls.

Tracking: [#6](https://github.com/Chain-Frost/ffa-toolkit/issues/6).
This implementation composes the existing WP06 target, curvature proposal,
explicit gamma scaling, weighted sampler and WP08 reports.
No native Flike comparison or engineering qualification is claimed.

## Source and settings contract

Use `ffa fit --ams INPUT.csv --settings SETTINGS.json --output NEW_DIRECTORY`.
The exact shared JSON decoder rejects duplicate keys and nonstandard constants.
All nested settings keys are explicit; no hidden defaults are selected.

- `schema_version`: `ffa-lognormal-bayesian/1`; `estimator`: `lognormal_bayesian`.
- `source_format`: `year_ams_csv` uses strict Year,AMS with positive exact records;
  `classified_systematic_csv` uses exactly `Year,Kind,Value,Lower,Upper`.
  Each row is a distinct positive integer systematic year. Exact records need
  a positive Value and empty bounds. Left/right censoring needs only the
  appropriate positive bound; interval censoring needs two ordered positive
  bounds. Optional retained positive measurement must be consistent with bounds.
  Explicit missing/excluded classifications carry no active censor bounds;
  missing carries no value. No inferred zero, historical exposure, grouped
  records, threshold law, native flags or rating correction.
- `source`, `discharge_unit`, `year_definition`, and the literal
  `caller_asserted_classified_systematic_annual_maxima` classification are
  caller declarations. Reference discharge is positive in the declared units.
- `fixed_log_sd` is the **natural log of the standard deviation** of
  ln(Q/reference), or explicit JSON null for estimated log-SD. A value of zero
  fixes the actual log-flow SD to one, not zero.
- `prior`: mode supplied, source, ordered coordinate names, means and full
  positive-definite covariance. Free coordinates are mean log-flow and, when
  estimated, log of the SD of log-flow. No default prior or prior Jacobian
  outside these declared coordinates is inferred.
- `proposal`: starting vector in prior coordinate order, gamma, scales and
  explicit local SciPy BFGS / central-difference controls. Gamma multiplies
  proposal SD; covariance changes by gamma squared, target unchanged.
- `sampling`: exact RNG identifier python_random_gauss, count, uint64 seed,
  minimum ESS and maximum single weight. Those gates are not output precision.
- `outputs`: strictly increasing non-exceedance levels and positive fixed
  discharges (one or both tables; at most 200 combined), central interval mass.
- `precision` accepts `{"mode":"not_assessed"}`, [single-run standard errors](#single-run-monte-carlo-standard-errors)
  or an explicit `fixed_budget` object as in the fixed example. Fixed-budget requests identify a meaning, tolerance in
  that output's unit, and all applicable axes; unused axes are JSON null.
  Legacy parameter mean requests apply to the single known-scale free coordinate.
  Reflected or other nonconjugate records cannot receive a fixed_budget audit pass; the
  audit records an explicit indeterminate or undefined state without audit draws.
  The former `fixed_budget_reference/1` mode is rejected before fitting; no deterministic certificate is generated.
  No adaptive stopping. The declared total draw and scalar-evaluation budgets
  reserve a report run in addition to the unchanged audit schedule (the audit
  replays the same primary seed; independent seeds are never pooled). The
  report reservation is a conservative scalar-output accounting rule, not a
  wall-time limit or a cap on optimization work.

The report includes exact input/settings snapshots verified against SHA-256,
source coordinates, separate estimands, seed and actual stream description,
proposal mean/covariance and local diagnostics. For selected requests the
JSON contains the full precision attempt ledger, admission, criteria and
per-request states. CSV and text show result-point precision states. JSON and text
also show parameter-mean precision states. The ledger shows whether the primary
replay was attempted. A conditional
pass applies only to the audited primary estimate; a different numerical
result path cannot inherit it. Unrequested outputs remain not_assessed. Existing fixed-budget reports retain their shape.
Numerical integration intervals are not posterior probability limits or
bootstrap sampling uncertainty.
Existing deterministic report schemas and contents are retained. Existing
destinations, parent traversal, symbolic links and Windows reparse points are
rejected before calculation and checked again at publication. Publish into an
output parent you control. The staged rename is not a portable atomic no-replace
operation against a directory inserted between the final check and rename.

## Mathematical basis and independent references

See ARR Book 3 v4.2 Chapter 2 §§2.6.3.6–7, Eqs 3.2.52–54 and 3.2.56;
Kuczera (1999), p. 1554, Eqs (16)–(17);
[importance sampling](methods/importance-sampling-reference.md),
[lognormal binding](wp06-lognormal-binding.md),
[output precision](wp06-output-precision.md), and the
[reference register](references.md). These are the repository's previously
reviewed mathematical sources. The orchestration adds no new inference law.
With y = ln(Q/reference), the likelihood for an exact positive flow has
normal density in y divided by Q. A left/right/interval-censored year uses
normal CDF, survival, or interval probability, respectively. A supplied
Gaussian prior is defined directly in the free coordinates. The normalized
weights are proportional to likelihood times prior divided by the scaled
proposal density. Quantile at the mean coordinates, mean/median of per-draw
quantiles, inverse expected CDF, expected AEP and reciprocal expected AEP
remain distinct.

In the synthetic known-scale example, log flows 1, 2, 3, SD 1 and prior
N(0,1) imply posterior N(1.5, 0.25) by completing the square. Predictive log
flow is N(1.5, 1.25). At non-exceedance p, z = Phi^-1(p), the expected-coordinate
quantile is exp(1.5+z), the posterior mean is exp(1.5+z+0.125) and the predictive
quantile exp(1.5+sqrt(1.25)*z). AEP at exp(2) is 1-Phi((2-1.5)/sqrt(1.25)).
The example audits only the expected AEP, with deliberately synthetic
criteria and a broader proposal, not an engineering tolerance.

The estimated-scale censored example has exact log flows -0.4 and 0.5,
left censor at -0.2, right censor at 0.1, independent N(0,0.16) mean and
N(0,0.0144) log-SD priors. Independent midpoint quadrature of the product
of the two Normal densities, left CDF and right survival probabilities
and prior densities, with 81x81 and 161x161 grids over +/-9 prior SDs,
gives posterior means 0.003598304886871672 and -0.01338564667751898 and
expected AEP at exp(0.35) of 0.3686203803796388 (grid agreement better than
1e-12). Independent approximate inverse-curvature covariance
[[0.102946298,-0.000059604],[-0.000059604,0.0141626883]] gives quadrature
SNIS variance coefficients 0.106215, 0.014182 and 0.013989. Six reference
asymptotic standard errors at 4000 draws, rounded outward, are 0.032,
0.012 and 0.012. These fixed synthetic comparison tolerances are not
precision admission, universal guarantees or native tolerances. The
existing binding tests also integrate the independent reference with the
actual proposal. Under the full Gaussian estimated-log-SD prior, for F>0.5
the design quantile's posterior mean diverges; the CLI omits it explicitly
without calculating a finite simulated replacement. Other estimated/censored
precision is unassessed in the existing example, which does not select
the versioned deterministic-reference mode.

## Example and acceptance

The **historical, now refused** [precision settings](../tests/fixtures/withdrawn-reference/bayesian-precision-settings.json)
and [single left-censored annual maximum](../tests/fixtures/withdrawn-reference/bayesian-precision-ams.csv)
use narrow independent Gaussian priors, a deliberately broad local proposal
and 40 draws per stream, with synthetic criteria only. The reference flow
is 2 m3/s. Conditional integration over eta gives the normalizer 1/2,
location mean -0.0007803205570087061 and expected AEP at the threshold
0.49968702530850073. See the independently derived
[centered SD regression](work/wp06-estimated-scale-sd-audit.md).
These settings fail explicitly and the original bytes are retained only in the repository's
[withdrawn-reference fixtures](../tests/fixtures/withdrawn-reference/README.md), excluded from
both wheel and sdist. The source test and installed-wheel smoke use the fixture to verify refusal
without publishing a report. For an ordinary estimated-scale censored fit use the existing
supported example, with its original sampling budget:

```console
ffa examples --output examples
ffa fit --ams examples/bayesian-censored-ams.csv --settings examples/bayesian-censored-settings.json --output censored-bayes
```

Its precision mode is explicitly `not_assessed`; genuine undefined upper design means remain
undefined, never finite replacements.

The supported fixed-scale and estimated-scale examples under [examples](examples/) use generated
mathematical data included in wheel and sdist. Run the command examples from
[quantile estimands](methods/quantile-estimands.md). Endpoint
tests cover the above independent references, source hashes and exact bytes,
distinct estimands, reproducibility, undefined mean omission, invalid
settings and input, fixed-budget acceptance and existing output rejection.
See [PR #37](https://github.com/Chain-Frost/ffa-toolkit/pull/37) for exact-head
acceptance evidence.

## Historical integration coordination (not current instructions)

At base `affc0315e96978c22930cdb0776f90fca2f9528b`, #31 was integrated and concurrent PRs #32/#34/#35 changed the registry. #35 also changed the calculation matrix. #36 introduced deterministic plotting, formatting, packaging, installed smoke and guidance. See the [current plotting guide](methods/frequency-plots.md) for later admissions.

## Additional installed family settings

The same installed `ffa fit` and source-snapshot reporting path also accepts [bounded estimated-shape GEV and LP3 settings](wp06-estimated-shape.md).

The same installed route additionally accepts [Gumbel and fixed-shape GP annual-maximum settings](wp06-additional-family-posterior.md), including positive free-location GP. These use an explicit supplied Gaussian prior proposal and unassessed output-specific precision; the GP route is not POT.



## Historical reference-certificate routes (withdrawn from CLI)

The following describes the old settings and ledgers for historical interpretation only.
None of these routes is selectable or a required implementation increment.

Select `fixed_scale_censored_inverse` instead of `fixed_scale_censored`
in the `fixed_budget_reference/1` precision reference_controls object.
Only fixed-scale classified systematic lognormal with censoring is
admitted for the new predictive and design median/limit requests.
For this route, maximum_cells and maximum_cell_terms bound the
aggregate initial and primary endpoint grids. The report selects
direct survival inversion in the upper predictive tail and writes
the versioned `ffa-precision-reference/2` audit ledger. Each inverse
request retains both ordered discharge endpoints, complete independent
probability enclosures, exact Decimal strings and per-stream checks.
A conditional pass is a numerical integration decision, not a
posterior interval or a native compatibility result. See
[WP06 output precision](wp06-output-precision.md) for the strict
criteria and remaining admissions.

The separately reviewed finite lower design mean increment uses the existing
estimated-scale deterministic reference settings for explicitly requested
posterior_mean_quantile at non-exceedance p<=0.5. The complete raw-discharge
reference interval and independent replicate checks remain required.
The estimated-scale upper raw design mean remains undefined for p>0.5.
This is not the quantile at the expected parameters, a posterior median,
or an integrated predictive quantile. See [the finite lower mean method note](validation/lognormal-design-moments.md#finite-lower-raw-means).

Select reference_controls.route = "estimated_scale_predictive_inverse"
with the existing fixed_budget_reference/1 precision mode to request
estimated-scale predictive quantile precision explicitly. The two-dimensional
cell and cell-term limits then reserve the initial reference plus both
endpoint probabilities and complements in a separate grid per requested
predictive inverse. The distinct ffa-precision-reference/3 ledger preserves
the ordered complete endpoint probabilities and per-stream decisions.
The report evaluates predictive upper tails directly by survival.
Other inverse requests retain their explicit unadmitted states; divergent
upper design means remain undefined. See [the method note](validation/lognormal-inverse-estimands.md#predictive-mixture-inverse).

The estimated_scale_inverse route selects both the above predictive
inverse checks and estimated-scale posterior design medians/equal-tail
limits. The design endpoint request retains the complete design
non-exceedance level and ordered comparison parameters in the distinct
ffa-precision-reference/4 ledger. Older route discriminators and
serialization remain unchanged. See [the method note](validation/lognormal-inverse-estimands.md#posterior-design-limits).
Return-period inverse outputs remain unadmitted.

For posterior return-period limits, select fixed_scale_censored_period_inverse
or estimated_scale_period_inverse explicitly, matching the admitted model scale.
These routes preserve their preceding inverse capabilities and add return-period
limits at configured positive discharges, with tolerance in years. The distinct
ffa-precision-reference/5 ledger identifies endpoint periods, fixed discharge,
direct reciprocal/Normal-score intervals, complete probability bounds and
per-stream checks. Existing /1-/4 report shapes are preserved when disabled.
See [the period-limit method note](validation/lognormal-inverse-estimands.md#posterior-return-period-inverse).

For the complete admitted fixed-scale censored scalar and inverse set,
select fixed_scale_censored_full explicitly. The reference ledger /6 adds
the complete known-scale transformed moment admission, while preserving
all previous inverse gates. Log-space audit estimates replay the same
primary stream and replace only already-defined matching log moments.
See [the method note](validation/lognormal-design-moments.md#fixed-scale-moments); no other model
inherits these precision criteria.

## Fixed-shape GEV and LP3

Use `ffa-fixed-shape-bayesian/1`, estimator `gev_bayesian` or `lp3_bayesian`.
Replace the lognormal `fixed_log_sd` field with `fixed_shape` and `fixed_log_scale`.
A number fixes log-scale (GEV ln(scale), LP3 ln(SD of ln(Q/reference))); explicit null estimates it.
GEV takes a null reference and EVT xi > -1; LP3 takes a positive physical reference in source units,
and |skew| < 2, excluding the nonzero near-normal approximation band. Shape zero is exact.
The prior is supplied in the exact ordered free coordinates: GEV location then log-scale if free;
LP3 natural-log mean then log-SD if free. The full covariance is required. No scale Jacobian
is applied to a prior already in log-scale; exact LP3 density includes the separate 1/Q Jacobian.

The examples below use consecutive exact synthetic years, including tied flows. They are not
engineering recommendations or Flike defaults. The same schema accepts the classified systematic CSV
with left/right/interval censoring, missing and excluded rows. A classified input must not request
empirical graphics. Original source and settings bytes and hashes travel with the report.

```console
ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-fixed-shape-gev-fixed.json --output gev-fixed --frequency-report
ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-fixed-shape-gev-estimated.json --output gev-estimated --frequency-report
ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-fixed-shape-lp3-fixed.json --output lp3-fixed --frequency-report
ffa fit --ams docs/examples/bayesian-fixed-shape-ams.csv --settings docs/examples/bayesian-fixed-shape-lp3-estimated.json --output lp3-estimated --frequency-report
```

All runs explicitly use the existing local-curvature proposal, gamma and seeded sampler. The
examples use `not_assessed`. Eligible fits can request [approximate Monte Carlo standard errors](#systematic-fixed-shape-gev-and-lp3-and-classified-lognormal-exposure)
for expected AEP and predictive discharge.
The report separates expected-parameter, posterior mean/median and predictive quantiles and
pointwise posterior limits. For estimated-scale LP3, the raw design mean exists only when the
standardized log-flow quantile is nonpositive. At nonzero skew the cutoff is the Gamma CDF
(or survival for negative skew) at its mean. Requests in the unresolved numerical neighborhood
of that cutoff fail explicitly; zero skew uses the exact F=0.5 cutoff. Every positive raw
predictive moment diverges under the full Gaussian estimated-log-scale law, even though predictive
quantiles exist. GEV log10 moments are not admitted without population positivity of the
design quantile; signed raw quantiles are retained. Finite output representability and inherited
support guards still apply. See the [one-dimensional references](wp06-fixed-family-posterior.md)
and [two-dimensional references and moment proof](wp06-estimated-scale.md).
Further prior and exposure combinations, precision for other quantities (#5) and historical
or rating inference (#9/#10) remain separate.

## Bounded estimated-shape GP annual maxima (issue #62)

The separate `ffa-gp-bounded-shape-bayesian/1` schema exposes the existing independently specified
fixed-location and free-location bounded-shape GP posterior models. It is a law for one annual
maximum, not a POT law or event-rate annualization. These supplied priors are illustrative, not native defaults.

- Use `gp_fixed_location_estimated_shape_annual_maxima_bayesian` with a finite nonnegative
  `fixed_location` in the declared discharge units, or
  `gp_free_location_estimated_shape_annual_maxima_bayesian` with explicit JSON null for `fixed_location`.
  In both cases `reference_discharge` must be null; no `fixed_shape` or `fixed_log_sd` key is admitted.
- The fixed-location model estimates `gp.log_scale` and physical `gp.shape_xi`; the free-location
  model additionally estimates `gp.log_location`, the natural logarithm of positive location.
  The physical EVT convention is xi = -ARR kappa.
- Supply `gaussian_scaled_logit` prior law, nonempty provenance, ordered latent coordinates, means,
  the complete lower triangular factor (positive diagonal and explicit upper zeros) and finite open
  `shape_bounds` with -1 strictly below the lower bound. Fixed-location latent coordinates are
  `gp.log_scale`, `gp.logit_shape_fraction`; prepend `gp.log_location` for free location.
  Correlations are in latent coordinates, not physical shape. Existing conditioning, Jacobian,
  support and representability checks apply.
- Specify `scaled_prior_innovations` proposal with admitted finite gamma (2 gamma squared > 1),
  explicit sampling controls, ordered requested probabilities/discharges, central interval mass,
  and `precision: {"mode": "not_assessed"}`. The existing seed and density/weight rules are unchanged.
- Both exact Year,AMS and classified systematic CSV support tied observations. Classified records
  retain exact, left/right/interval-censored, missing and excluded distinctions. Fixed-location exact
  observations and finite upper censor bounds must lie strictly above the location.
  At a queried positive discharge at or below the fixed location, F=0, AEP=1 and period/limits=1 year.
  Unresolved mathematically positive expected tails fail explicitly.

Two original synthetic example pairs demonstrate the respective bindings:

```console
ffa fit --ams docs/examples/bayesian-gp-fixed-location-estimated-shape-ams.csv --settings docs/examples/bayesian-gp-fixed-location-estimated-shape-settings.json --output gp-fixed-shape-estimate
ffa fit --ams docs/examples/bayesian-gp-free-location-estimated-shape-ams.csv --settings docs/examples/bayesian-gp-free-location-estimated-shape-settings.json --output gp-free-shape-estimate
```

The first uses exact annual maxima and fixed location; the second uses all admitted censor types and
explicit missing/excluded records. Both report the posterior mean of physical xi (not an inverse-logit
of the mean latent shape), the distinct expected-parameter, posterior mean/median and predictive
quantiles, central weighted empirical quantile limits, log10 design moments, probabilities and return
periods. The finite fixed-probability design moments are not raw predictive discharge moments.
A raw predictive moment of order h>0 exists precisely when h times the upper shape bound is at most
one. The examples deliberately distinguish divergence of the predictive variance alone from divergence
of both the predictive mean and variance; neither implies divergent interior design quantiles.
No finite surrogate for divergent quantities is supplied. Numerical integration precision is not
assessed; global weight diagnostics are not precision evidence.

Numerical JSON, CSV and text plus exact source/settings snapshots and SHA-256 support replay.
The existing low-discharge advisories apply without changing observations or results. Both estimated-shape
GP estimators admit frequency plots only for complete consecutive strictly positive exact Year,AMS
records with requested quantiles. The fixed-location example can be run with `--frequency-report`;
for the free-location exact example, follow the [separate settings walkthrough](methods/frequency-plots.md#estimated-shape-gp-annual-maxima).
The original classified free-location example remains numerical-only. Historical/grouped exposure,
rating errors, zero mixtures, inferred/default priors, POT, and new precision machinery are not
admitted. The existing fixed-shape GP report paths are unchanged.
See [GP model derivations and independent references](work/issue-62-gp-free-parameters.md) and
[issue #62](https://github.com/Chain-Frost/ffa-toolkit/issues/62) for separate scientific/installed acceptance.
Native Flike qualification remains unestablished.

## Classified historical and grouped exposure

The separately versioned fixed- or estimated-log-SD workflow accepts byte-pinned classified exposure JSON
through the same `--ams` source argument. For the supplied Gaussian prior workflow, see
the [optional standard errors](#systematic-fixed-shape-gev-and-lp3-and-classified-lognormal-exposure)
and [source/settings contract](work/installed-classified-exposure.md).
The bundled example is `classified-exposure.json` with `classified-exposure-settings.json`.
~~~console
ffa fit --ams classified-exposure.json --settings classified-exposure-settings.json --output exposure-report --frequency-report
~~~
The [frequency report guide](methods/frequency-plots.md#historical-exposure-and-censored-observations)
covers explicit single- and multiple-threshold exposure, single-threshold historical count rank
bounds and systematic censor rank bounds. The byte-exact source snapshot is
`source-exposure.json`. The separate `ffa-marked-history-lognormal/1` workflow fits
undated peaks under a complete-detection and explicit independent reporting law at either scale
setting. GEV with fixed EVT shape, LP3 with fixed log-flow skew, and Gumbel
use the same source and reporting law. See the
[lognormal examples](work/installed-classified-exposure.md#fixed-scale-lognormal-fit-for-measured-peaks-without-dates)
and [GEV, LP3 and Gumbel examples](work/installed-classified-exposure.md#gev-lp3-and-gumbel-fits-for-measured-peaks-without-dates)
for numerical fitting and replay.

## Systematic shared rating for Gumbel and GP (issues #10 and #62)

Use `ffa-shared-rating-gumbel-gp/1` with the measured annual CSV, its SHA-256
and declared joint epoch scenarios. Supply a Gaussian prior and Normal proposal
for Gumbel location and log-scale, or GP log-scale at fixed location and shape.
See the [settings and independent checks](methods/correlated-rating-error.md#systematic-gumbel-and-gp-with-shared-rating).
Reports use unshifted true discharge. Measured-source plots and combined
historical or grouped rating are outside these two bindings.

## Shared-rating lognormal schema (issue #10)

The separate `ffa-shared-rating-lognormal-bayesian/1` schema binds a fixed- or estimated-log-SD
systematic lognormal posterior to the declared whole-record joint rating scenario
law, with an explicit supplied Normal proposal, byte-pinned annual CSV and
source/settings snapshots. It reports true-discharge estimands and refuses
frequency plots and precision-audit requests. See the bundled
[shared rating method page](methods/correlated-rating-error.md) for the complete
configuration, synthetic example, independent references and limitations.

The distinct `ffa-classified-exposure-shared-rating-lognormal/1` schema binds
fixed- or estimated-log-SD classified annual/historical/grouped exposure to the same explicit joint scenario
law, with measured-discharge thresholds. The original estimator assigns every standalone
annual year and complete period ID to exactly one epoch. The [combined installed example and replay](methods/correlated-rating-error.md#combined-exposure-and-rating-explicit-installed-workflow)
uses the existing classified source JSON format, supplied Gaussian prior (one coordinate for
fixed scale, both ordered coordinates with full covariance for null fixed_log_sd),
Normal proposal and unassessed precision. Reports retain the exact source JSON and settings,
count distinctions, canonical rating hash, and whole-scenario marginal likelihood at the
posterior mean coordinates. All discharge estimates refer to true flow.

The [pooled estimator](methods/correlated-rating-error.md#one-grouped-count-across-two-rating-epochs)
also admits complete counts across two or more known epochs per group. List each year of
that group in the corresponding `pooled_group_years` list. The likelihood sums over possible allocations of
exceedances. Historical periods with known peaks remain whole. For the supplied
lognormal prior, the original whole-period fits use /1 and /2 and two-epoch pooled fits
use /3 and /4 for fixed and estimated log-SD respectively. Larger pools and independent
regional priors use [separate method identifiers](methods/correlated-rating-error.md#regional-training-and-multiple-rating-epochs).
Estimated log-SD fits omit divergent upper raw design means and flag raw predictive
moment divergence. True-frame thresholds, zero-threshold laws, precision audits and
frequency reports remain unsupported.

[Fixed-shape GEV and LP3](methods/correlated-rating-error.md#pooled-counts-for-fixed-shape-gev-and-lp3)
also accept pooled measured counts with their own estimator names and a supplied
Gaussian prior on location and log-scale.

The [original installed and focused acceptance receipt](https://github.com/Chain-Frost/ffa-toolkit/issues/1#issuecomment-7397013478) is distinct from the previously merged internal model and native qualification. See tracker #1 for composed-tree acceptance.

## Supplied regional Gaussian prior (issue #63)

The `ffa-regional-lognormal-bayesian/1` schema requires a complete declared disjoint
regional training cohort. Numeric `fixed_log_sd` requires a location-only Gaussian with
one declared variance. Null `fixed_log_sd` requires a full joint Gaussian on location
and log-SD. The software does not reduce a joint law to one coordinate. See [the regional contract](work/issue-63-regional-prior.md)
for the source/settings identity, reference translation, example, numerical criteria
and refusal domain. The separate `ffa-classified-exposure-regional-lognormal/1`
schema admits [classified historical and grouped exposure](methods/censored-historical-likelihood.md#regional-priors-for-classified-lognormal-exposure)
with the same regional prior and an explicit Gaussian proposal at the local
reference. Both exclude shared rating, overlapping evidence and precision audits.
Optional frequency reports
are admitted only for complete consecutive positive exact annual maxima; see the
[regional example](methods/frequency-plots.md#regional-prior-lognormal-and-scale-only-gevlp3-examples).

## Fixed-location and fixed-shape, estimated scale

The separate `ffa-scale-only-family-bayesian/1` schema uses a supplied Gaussian prior.
It supports the [two optional numerical standard errors](#systematic-fixed-shape-gev-and-lp3-and-classified-lognormal-exposure).
Optional frequency reports require complete consecutive positive exact annual maxima.
See the [scale-only contract](work/issue-63-scale-only.md) and [examples](methods/frequency-plots.md#regional-prior-lognormal-and-scale-only-gevlp3-examples).

## Explicit low-flow screening and censor adoption

See [the screen/adopt/fit workflow](work/installed-low-flow.md) for `ffa screen-low-flow`,
`ffa adopt-low-flow` and the fixed-log-SD classified fit of the approved derivative. Screening
is advisory; approval, exact candidate membership, source hashes and a strictly interior positive
threshold are required for adoption. The practical discharge warning is independent of selection.

## Single-run Monte Carlo standard errors

In `ffa-lognormal-bayesian/1`, set `"precision": {"mode": "approximate_mcse"}`
to request numerical standard errors for expected annual exceedance probability
(AEP) at each input discharge and posterior predictive discharge at each input
non-exceedance probability. This applies to systematic annual maxima with a supplied
Gaussian prior and known or estimated log-flow SD, including supported censoring.
It uses the original draws, proposal and normalized weights. There is no additional
sampling, audit decision, tolerance or automatic stopping rule.

```console
ffa examples --output examples
ffa fit --ams examples/bayesian-censored-ams.csv --settings examples/bayesian-censored-mcse-settings.json --output mcse-report
```

The selected rows in `results.json` and `results.csv` carry
`precision_state=approximate_mcse` and a numeric `approximate_mcse`.
The units are the same as the estimate, a fraction for AEP and the recorded
discharge unit for predictive flow. See also `report.txt`. Other rows remain
unassessed and their CSV error cells are empty. Existing `not_assessed` and
`fixed_budget` runs retain their report layouts.

In the synthetic example, seed 51 with 4,000 draws gives approximately 28.57 m3/s
at 0.1% AEP, with a numerical standard error of 0.33 m3/s. At 29.329845 m3/s the
expected AEP is about 0.0009285 with standard error 0.0000304. The four requested
flows come from [independent quadrature for this example](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7878739406)
at 50%, 10%, 1% and 0.1% AEP. The 0.1% reference discharge differs from the
sampled estimate by more than two estimated standard errors. A single run can
miss important tail contributions even with high global effective sample size.
Do not interpret the error as a bound, a hydrological probability limit or a
statement of native compatibility.

### Basis and limitations

Use the self-normalized importance ratio variance from
[Owen, Chapter 9, section 9.2, equation (9.9)](https://artowen.su.domains/mc/Ch-var-is.pdf).
For normalized weights w and conditional survival values h at a specified flow,
the standard error is the Euclidean norm of `w_i (h_i - sum_j w_j h_j)`.
The direct survival calculation preserves small AEPs. For AEP above one half,
centered conditional CDFs have the opposite sign and the same norm, avoiding
subtraction of nearly equal survival values. The independent draws are conditional
on the fitted proposal. No extra factor of the square root of sample size applies.

For the predictive inverse, evaluate the smaller probability tail at the reported
discharge q. Divide its standard error by the weighted mean of conditional
lognormal densities at q, computed from log densities in discharge units.
This is implicit differentiation of the predictive CDF equation at a regular
root. On a compact neighbourhood of any positive q the conditional density
is positive and bounded above by a constant times exp(-eta), where eta is
log-SD. Its derivative is bounded by a constant times exp(-eta) + exp(-2 eta)
because the standard Gaussian density and its product with the standardized
coordinate are bounded. The Gaussian envelope below integrates these factors.
Consequently the predictive derivative exists, and the sampled mixture slope
converges locally by the law of large numbers and the integrable derivative
bound. Linearizing the sample root gives the density divisor. This reasoning
excludes posterior empirical limits, discrete atoms and divergent means.

For a fixed log-flow SD sigma, the Gaussian envelope variance B combines
the prior precision with `n_exact / sigma^2`. Censor probabilities are at
most one. For estimated scale use the prior covariance B because the
likelihood is bounded by a constant times `exp(-n_exact eta)`. For proposal
covariance C, the squared target divided by the proposal has a Gaussian
upper bound with precision `2 inverse(B) - inverse(C)`, up to linear terms.
The smallest generalized eigenvalue of (C, B) must exceed one half for this
sufficient condition. The implementation withholds the error within relative 1e-12 of
the boundary to guard against rounding. The condition gives finite second moments for the weighted
bounded probabilities, even though it can reject some otherwise valid proposals.

The opt-in fit refuses to publish if the moment check fails, normalized weights
vanish, a mixture probability saturates, weighted residuals lack representable
variation on both sides, or an error is unrepresentable. The predictive inverse
also requires agreement with its direct smaller tail to relative tolerance
2e-11, the existing continuous inverse regression criterion. An individual
rounded probability need not imply saturation of the mixture. Ordinary fits
remain available with `not_assessed` if their own checks pass.

### Fixed-shape GEV and LP3 exposure

For `ffa-classified-exposure-fixed-shape-family/1` change `"precision": null` to
`"precision": {"mode": "approximate_mcse"}` in either
`classified-exposure-gev-settings.json` or `classified-exposure-lp3-settings.json`.
Fit against the corresponding classified exposure JSON, retaining its source hash.
The default null setting leaves numerical precision unassessed.

These models estimate location and log-scale together. At fixed EVT shape
xi > −1 the standard GEV density is bounded. For LP3 the admitted absolute
skew below two implies a gamma shape above one, also with bounded density.
For any fixed positive measured flow the LP3 transformation adds a constant
Jacobian. Each exact or dated density thus contributes at most a constant
times exp(−eta), where eta is log-scale. Count and censor probabilities are
bounded by one. The same Gaussian envelope check above therefore applies
using the prior covariance. Continuity and the same integrable local bound
on density justify the mixture derivative at a regular predictive root.
Exclude zero likelihood draws from the sums, retaining the original
normalisation. Refuse underflow of positive weights, saturated probabilities,
unresolved roots or a nonpositive numerical standard error.

[Independent regressions](../tests/test_wp06_family_exposure.py) reconstruct
the proposed samples, mixed likelihood, conditional tails and densities
from scalar GEV and Erlang laws with both signs of shape. They check the
1% AEP predictive discharge and expected AEP at 18 m³/s separately.
Agreement checks the calculation for these samples. A single standard error
does not establish repeated-sampling coverage or identify missing tail mass.

### Systematic fixed-shape GEV and LP3 and classified lognormal exposure

The same option applies to systematic GEV and LP3 fitted with
`ffa-fixed-shape-bayesian/1` or `ffa-scale-only-family-bayesian/1`. Set
`"precision": {"mode": "approximate_mcse"}` in the supplied Gaussian settings.
The calculation covers fixed or estimated log-scale, including the scale-only
binding with a fixed location. It checks the actual curvature-based proposal
against the prior covariance and can refuse a precision request if that
proposal is too narrow for the sufficient second-moment condition.

In `ffa-classified-exposure-lognormal/1`, replace `"precision": null` with
the same object to request the two diagnostics. The supplied Gaussian prior
can use a fixed or estimated log-flow SD. The option uses the declared
proposal, classified likelihood and actual draws, including dated peaks and
period counts. It is limited to the supplied-prior classified lognormal
schema and leaves all other reported quantities unassessed.

The same finite-variance and regular-root requirements apply. See the
[independent calculation checks](work/issue5-mcse-workflows.md) for
the envelope argument and the fixture settings.
