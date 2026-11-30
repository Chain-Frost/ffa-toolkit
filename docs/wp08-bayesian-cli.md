# Explicit lognormal Bayesian file-to-report workflow

**Current acceptance (29 November 2026):** #6 is closed for the bounded installed explicit lognormal workflow. #48/#52 added admitted bounded-shape and additional-family workflows; #51 completed their exact-record reports. #53/#55 accepted internal precision routes, not installed controls. The 30 November grouped candidate adds bounded installed fixed-shape, historical/grouped and shared-rating paths (#57, #56/#64, #58/#67) and opt-in precision controls/inverses/finite lower means (#59/#65/#68/#69). Their standalone receipts are recorded in the source PRs; combined-tree qualification is pending. See [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1).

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
  explicit local Newton / central-difference controls. Gamma multiplies
  proposal SD; covariance changes by gamma squared, target unchanged.
- `sampling`: exact RNG identifier python_random_gauss, count, uint64 seed,
  minimum ESS and maximum single weight. Those gates are not output precision.
- `outputs`: strictly increasing non-exceedance levels and positive fixed
  discharges (one or both tables; at most 200 combined), central interval mass.
- `precision`: either {"mode":"not_assessed"} or an explicit fixed_budget
  object as in the fixed example. Requests identify a meaning, tolerance in
  that output's unit, and all applicable axes; unused axes are JSON null.
  Legacy parameter mean requests apply to the single known-scale free coordinate.
  Under the versioned estimated-scale mode, `parameter_mean` identifies only
  the location coordinate (`lognormal.mean_loge_flow`), recorded in the ledger;
  the log-SD parameter mean remains unassessed.
  Exactly reflected records can use the bounded reflection route for eligible requested scalars.
  Inverse acceptance still requires independent endpoint probability bounds.
  The explicit versioned mode `fixed_budget_reference/1` additionally requires
  a `reference_controls` object with exactly these keys:
  `route` (the explicit reference routes listed below), integer
  `extent`, `dyadic_level`, `maximum_cells` and `maximum_cell_terms`.
  The fixed route requires known log-SD and at least one included censor;
  the estimated route requires free log-SD. The existing `maximum_log_ratio`
  sets the ratio ceiling. Neither route grants admission to new exposure,
  rating or family bindings. The controls select the accepted internal
  deterministic reference routes, including estimated-coordinate transforms
  and centered log10 design SD. Unsupported, undefined and indeterminate
  results retain their explicit states. The cell-term budget is separate
  from the stochastic scalar-evaluation budget. No adaptive refinement.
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
result path cannot inherit it. Unrequested outputs remain not_assessed.
The top-level settings and report schema versions remain /1. The new opt-in
mode adds a `precision_audit.reference_schema` discriminator
(`ffa-precision-reference/1` through `/6`, depending on the selected route) and complete deterministic reference records
with Decimal endpoints encoded as exact strings, including nested scalar
checks, normalizer and omitted-tail bounds. A refused reference retains
the plan, every scheduled attempt and reason. Fixed-budget legacy reports
retain their existing shape. Selected estimated-scale log moments use the
accepted direct log-space primary replay arithmetic when available,
regardless of acceptance state; other outputs retain the existing primary
path and cannot inherit a conditional pass if estimates differ.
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

The opt-in [precision settings](examples/bayesian-precision-settings.json)
and [single left-censored annual maximum](examples/bayesian-precision-ams.csv)
use narrow independent Gaussian priors, a deliberately broad local proposal
and 40 draws per stream, with synthetic criteria only. The reference flow
is 2 m3/s. Conditional integration over eta gives the normalizer 1/2,
location mean -0.0007803205570087061 and expected AEP at the threshold
0.49968702530850073. See the independently derived
[centered SD regression](work/wp06-estimated-scale-sd-audit.md).
Run the same fit command as above, substituting these two paths; inspect
the ledger rather than assuming a pass. The undefined upper design mean
is retained as an explicit refusal, never a finite result.
The synthetic configuration is included in wheel/sdist and exercised by
the clean installed-wheel smoke.

The four files under [examples](examples/) are generated mathematical data,
also included in wheel and sdist. Run both command examples from
[quantile estimands](methods/quantile-estimands.md). Endpoint
tests cover the above independent references, source hashes and exact bytes,
distinct estimands, reproducibility, undefined mean omission, invalid
settings and input, fixed-budget acceptance and existing output rejection.
See [PR #37](https://github.com/Chain-Frost/ffa-toolkit/pull/37) for exact-head
acceptance evidence.

## Historical integration coordination

Base `affc0315e96978c22930cdb0776f90fca2f9528b` includes #31. Concurrent PRs #32/#34/#35 update the registry, #35 updates the calculation matrix, and #36 updates the CLI, formatter, packaging, installed smoke and guidance. Reconcile these shared files against the actual latest main before validation. Preserve #36's deterministic-only plot admission, the Bayesian output-specific audit and both sets of example resources and tests. No existing branch or main has been overwritten.

The same installed `ffa fit` and source-snapshot reporting path also accepts [bounded estimated-shape GEV and LP3 settings](wp06-estimated-shape.md).

The same installed route additionally accepts [Gumbel and fixed-location/fixed-shape GP annual-maximum settings](wp06-additional-family-posterior.md). Both use an explicit supplied Gaussian prior proposal and unassessed output-specific precision; the GP route is not POT.



## Fixed-scale censored inverse audit (opt-in)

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
or an integrated predictive quantile. See [the finite lower mean method note](work/wp06-estimated-scale-lower-means.md).

Select reference_controls.route = "estimated_scale_predictive_inverse"
with the existing fixed_budget_reference/1 precision mode to request
estimated-scale predictive quantile precision explicitly. The two-dimensional
cell and cell-term limits then reserve the initial reference plus both
endpoint probabilities and complements in a separate grid per requested
predictive inverse. The distinct ffa-precision-reference/3 ledger preserves
the ordered complete endpoint probabilities and per-stream decisions.
The report evaluates predictive upper tails directly by survival.
Other inverse requests retain their explicit unadmitted states; divergent
upper design means remain undefined. See [the method note](work/wp06-estimated-predictive-inverse.md).

The estimated_scale_inverse route selects both the above predictive
inverse checks and estimated-scale posterior design medians/equal-tail
limits. The design endpoint request retains the complete design
non-exceedance level and ordered comparison parameters in the distinct
ffa-precision-reference/4 ledger. Older route discriminators and
serialization remain unchanged. See [the method note](work/wp06-estimated-design-inverse.md).
Return-period inverse outputs remain unadmitted.

For posterior return-period limits, select fixed_scale_censored_period_inverse
or estimated_scale_period_inverse explicitly, matching the admitted model scale.
These routes preserve their preceding inverse capabilities and add return-period
limits at configured positive discharges, with tolerance in years. The distinct
ffa-precision-reference/5 ledger identifies endpoint periods, fixed discharge,
direct reciprocal/Normal-score intervals, complete probability bounds and
per-stream checks. Existing /1-/4 report shapes are preserved when disabled.
See [the period-limit method note](work/wp06-return-period-inverse.md).

For the complete admitted fixed-scale censored scalar and inverse set,
select fixed_scale_censored_full explicitly. The reference ledger /6 adds
the complete known-scale transformed moment admission, while preserving
all previous inverse gates. Log-space audit estimates replay the same
primary stream and replace only already-defined matching log moments.
See [the method note](work/wp06-fixed-scale-moments.md); no other model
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
only admitted precision mode is `not_assessed`; global weight checks are not precision admission.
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
Further prior/exposure combinations, free GP location/shape (#8), quantity-specific precision (#5)
and historical/rating inference (#9/#10) remain separate.

## Classified historical and grouped exposure

The separately versioned fixed-log-SD candidate accepts byte-pinned classified exposure JSON
through the same `--ams` source argument, with no native interpretation or output-specific
precision admission. See [the source/settings contract](work/installed-classified-exposure.md).
The bundled example is `classified-exposure.json` with `classified-exposure-settings.json`.
~~~console
ffa fit --ams classified-exposure.json --settings classified-exposure-settings.json --output exposure-report --frequency-report
~~~
The optional plot is limited to explicitly verified single-threshold exposure and preserves
the exact decimal/rational positions separately from binary64 graph coordinates. The byte-exact
source snapshot is named `source-exposure.json`.

## Shared-rating lognormal schema (issue #10)

The separate `ffa-shared-rating-lognormal-bayesian/1` schema binds a fixed-log-SD
systematic lognormal posterior to the declared whole-record joint rating scenario
law, with an explicit supplied Normal proposal, byte-pinned annual CSV and
source/settings snapshots. It reports true-discharge estimands and refuses
frequency plots and precision-audit requests. See the bundled
[shared rating method page](methods/correlated-rating-error.md) for the complete
configuration, synthetic example, independent references and limitations.

## Supplied regional Gaussian prior (issue #63 candidate)

The explicit `ffa-regional-lognormal-bayesian/1` settings select the estimated-log-SD
lognormal model with a complete declared disjoint regional training cohort and full
source-coordinate covariance. See [the regional contract](work/issue-63-regional-prior.md)
for the source/settings identity, reference translation, example, numerical criteria
and refusal domain. Other family/exposure/rating combinations, overlapping regional
information, numerical precision audits and plots are not admitted by this increment.
