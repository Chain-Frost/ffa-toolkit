# Fixed-H GEV ordinary L and LH mathematical fitting

**Method ID:** `lh-moments-gev`. Fixed H=0–4 point fitting, provisional direct-simulation selected H and optional parametric bootstrap are available for complete exact annual maxima. Native Flike qualification remains open.

## Purpose and required inputs

The installed `ffa fit` command fits one GEV distribution to a *complete, strictly positive, exact, equally weighted* annual-maximum series. It uses only the documented `Year,AMS` CSV layout already parsed by WP02 and an **explicit** `ffa-gev-fixed-h/1` JSON configuration. The caller must affirm that every row is a valid annual maximum for the declared `year_definition` and `discharge_unit`. That declaration is recorded, not externally authenticated.

Years may appear in any order. The complete record must contain every year between the earliest and latest years exactly once.

Missing cells, reported zeroes, unknown native flags, excluded observations, historical/interval/threshold censoring and grouped exposure are **not** silently discarded or fitted. A file3.10 `.fld` project is not a valid input to this bounded CLI path. The choice of `lh_shift` and desired non-exceedance probabilities is required; no vendor/default estimator, H optimization, prior or bootstrap selection is inferred.

## Mathematical coordinates and estimator

For sorted exact annual peaks `q(1) <= ... <= q(n)`, define sample LH moments from unbiased combinations of order statistics on subsets of `H+r` data (`r=1,2,3,4`; `H=0` yields ordinary L moments). For H=0, the production estimator uses `scipy.stats.lmoment(standardize=False)` after centering and scaling the sample, preserving the raw moment definitions. For H>0 it retains Wang's adjacent-spacing formula with integer combinatorial counts. It fits the first three sample moments using `scipy.optimize.brentq` to invert the population LH-skew ratio, keeping the corresponding GEV population LH moments (ARR Book 3, Table 3.2.4; equations 3.2.64–3.2.77; Wang 1997).

The numerical backend is versioned as `arr-wang-gev-fixed-h/2` (selected-H `wang-direct-lh-selected-h/2`); the result settings record the sample-moment and shape-inversion backends and SciPy version. Input schema and model are unchanged. See `docs/work/lmoment-library-assessment.md` for independent comparison evidence.

The explicitly documented `k` convention is

```text
F = non-exceedance probability,  AEP = 1 - F
Q(F) = u + alpha/k * [1 - (-ln F)**k],  alpha > 0,  k > -1
k -> 0: Q(F) = u - alpha * ln(-ln F)
```

Parameters `u`, `alpha` and `k` are **deterministic point estimates**, not posterior means or Monte Carlo summaries. The fixed `H` is 0–4. No transform into unverified vendor shape sign, log-scale or zero atom is applied.

## Reproducible installed example

The package includes original, synthetic `resources/examples/fixed-gev-ams.csv` and `resources/examples/fixed-gev-settings.json` data. Copy those two files to a writable directory before running:

```console
ffa fit --ams fixed-gev-ams.csv --settings fixed-gev-settings.json --output fixed-gev-report
ffa explain lh-moments-gev --format markdown
```

The output directory must not exist and its parent must already exist. It contains `results.json`, `results.csv` and `report.txt`. These files include input/settings SHA-256 digests; explicit units, year definition, fixed H and probability choices; named point estimates; fitted quantiles; the actual sample LH moments and observation count; and, when available, the **unstandardized** fourth-to-second LH ratio residual. That raw residual is **not** Wang (1998)'s standardized optimized-H z statistic.

The sample is a synthetic mathematical example, **not** a native Flike run or flood-design recommendation. SHA-256 records the actual file bytes but does not authenticate the caller's source classification.

## Fitted support and interpretation

In ARR coordinates, the endpoint is `b = u + alpha/k` for nonzero k.
For k>0, the support is (-infinity, b]; for k<0 it is [b, infinity);
for k=0 both directions are unbounded. The finite endpoint is in the
closure of the support. Equality is distinct from strictly outside and
is not evidence of an interior observation or a finite likelihood density.

Every admitted deterministic fixed-H fit reports the endpoint direction,
exact rational endpoint of the fitted binary64 coordinates, approximate
binary64 endpoint (null if outside its representable range), unit, observation
count, and separate outside/at-endpoint counts and year/discharge identities.
Classification compares the exact mathematical endpoint to the actual
binary64 values consumed by the estimator; it does not compare to a rounded
display bound, add a tolerance, or round-trip scale through logarithms.
This is a diagnostic of the computed fit, not of uncertainty in the
parameters or original decimal-to-binary64 conversion. A finite endpoint
whose approximation is null is not an unbounded distribution.

The JSON field `gev_fitted_support`, the GEV-only CSV column
`gev_fitted_support_json` (the same JSON object on each quantile row), and
the fitted-support section of report.txt preserve the same finding. No
observation is removed, modified, censored or refitted. A valid algebraic
L/LH estimate remains reportable, even if some observations are strictly
outside and have zero exact continuous likelihood density. At an endpoint,
density limits depend on the shape; likelihood admission must separately
evaluate the chosen likelihood and its numerical/regularity conditions.
Wang (1998), printed p.3497, discusses the limitation of fitted-distribution
Anderson–Darling and Kolmogorov–Smirnov tests when observations fall beyond
bounds. His LH-kurtosis comparison is a different statistic. This diagnostic
does not redefine that statistic, select H, reject bootstrap replicates,
or certify engineering suitability.

For a synthetic upper-bound warning, create a Year,AMS file with consecutive
years 2000–2009 and flows 1,100,101,102,103,104,105,106,107,108; use the
bundled explicit H=0 settings above. The expected upper endpoint is about
106.56, with 2008 and 2009 outside. For a lower-bound warning use flows
1,2,3,4,5,6,7,8,9,100 with H=4; the endpoint is about 5.62, with years
2000–2004 outside. These are synthetic cases, not native examples.

## Selected H and parametric bootstrap

In fixed-H settings, replace `lh_shift` with `critical_z` and `calibration_seed`, set `schema_version` to `ffa-gev-selected-h/1` and set `estimator` to `gev_lh_selected_h`. All five fits use the same annual maxima. Wang's statistic divides the raw fourth-ratio residual by the simulated conditional standard deviation. Reports give each candidate's signed z, precision bounds, cutoff decision and fitted-support observations. The first passing H supplies the reported quantiles. If every candidate fails the cutoff, the report contains candidate results with no selected quantiles. An out-of-range fit or numerically unresolved decision gives an error. The provisional range is 20–60 observations and fitted ARR shape in [-0.8, 0.6] at every H.

From the example directory exported by `ffa examples --output examples`, run

~~~console
ffa fit --ams selected-h-ams.csv --settings selected-h-settings.json --output selected-report --frequency-report
~~~

The 50 synthetic annual maxima use year `1950+i` and discharge
`20 - log(-log((i-0.35)/50.3))` for `i=1..50`. The cutoff 1.96 and calibration seed 7
give five candidate diagnostics and select H=0. The requested F=0.9 corresponds to 10% AEP.
These regularly spaced theoretical Gumbel probabilities illustrate the calculation.
They cannot establish how often random records select H=0.

The example uses 24 bootstrap attempts and a 50% interval to illustrate the attempt ledger in
a short run. These demonstration settings do not establish adequate precision for design work.
Remove the entire `bootstrap` object for a point fit only.

JSON and text contain the candidate diagnostics and support observations. CSV includes candidate support alongside the numerical results. An all-rejected report has one CSV row carrying support with empty result fields.

When no candidate passes, the CLI identifies the candidate report and states that there are no fitted quantiles. A diagnostic selection alone exits 0. A requested bootstrap cannot run without a fit and exits 2 with zero attempts. For either outcome, omit `--frequency-report` to retain the candidate report.

Either GEV schema accepts an optional `bootstrap` object with explicit `replications`, `seed`, `confidence`, `maximum_failure_fraction` and `endpoint_tolerance`. The last value is in the declared discharge unit. Each simulated record is generated by the original fitted GEV and refitted at the declared fixed H or with the entire five-H selection repeated. Selected-H simulations reuse the declared calibration seed inside each refit. Percentile limits use type-7 sample quantiles conditional on successful refitting and, where applicable, successful reselection. The report retains an ordered attempt ledger with selected shifts and failure reasons. If an interval check fails, the CLI exits with status 2. Run without `--frequency-report` to retain the numerical point fit and ledger. A refused interval cannot be plotted and the combined plot request publishes no bundle. The percentile limits express model-based sampling uncertainty, and the endpoint bounds express finite-simulation precision. See the [calibration and bootstrap specification](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/wp04-optimized-h-specification.md) for gates and interpretation.

Negative mathematical predictions are reported with a warning. Physical support and engineering suitability require separate appraisal.

### What a short record can support

The ordinary L-moment and fixed or selected H workflows count every year of
the complete exact record once, including ties. For the smallest requested AEP
the expected number of exceedances of the true design flow is `n × AEP`.
The CLI flags a value below one. Separately it flags a fitted quantile above
the largest observation or below the smallest. An interval endpoint alone
does not trigger this check. Neither flag changes the fit or sets a minimum
record length.

For a fixed population quantile with non-exceedance probability F, each
independent year of a stationary record contributes a factor F to the chance
of seeing no exceedance. At 1% AEP over 20 years, `0.99^20` gives about 81.79%.
This probability says nothing about the chance that an estimate fitted to
the same data is correct. Compare design flows from plausible distributions
on the same record and examine how much the largest peaks influence them.
Document the assumptions behind the adopted estimate.

A point estimate can exist when the bootstrap cannot supply an interval.
For example, a synthetic study compared records of 20 and 60 years at 1% AEP.
With fixed H=0, median absolute error was larger at 20 years under all three
parents. At ARR k=-0.2, only 30 of 512 short records gave an interval.
All 30 upper limits were below the true quantile. The other 482 fits failed
the endpoint precision check. This check measures simulation precision.
The records that pass it can differ systematically from the others.

With selection across H=0 to 4, 26 of 48 short records gave a point and none
gave an interval. At 60 years 46 of 48 gave a point and four gave an interval.
The study used location 20 m3/s, scale 1 m3/s, 48 refits, 80% central limits,
a 1 m3/s endpoint tolerance and zero refit failures allowed. The rates depend
on these settings and the generating distributions. They establish no universal
minimum record length. Check the attempt ledger and sensitivity to plausible
tail assumptions. Do not change the fit or precision controls after the fact
to force the software to print an interval.

### Sensitivity to the choice of H

When several shifts pass, compare their discharges at the smallest requested
AEP. For example, `h2_passing_quantile_f=0.99` gives the H=2 value at 1% AEP.
The numerical report lists each passing value for that probability and
summarises their range. This diagnostic leaves the lowest passing H in place.
The range describes variation across those fits and has no confidence
level. Review each candidate's fitted support alongside the discharge.
If any alternative overflows, the report withholds the entire comparison.
Zero or one passing shift provides no comparison.

For each selected-H bootstrap with attempts, the diagnostics
`bootstrap_successful_h0` through `bootstrap_successful_h4` count successful
refits by shift, even when the interval is withheld. Their sum equals
`bootstrap_successful`. An attempt that selects H but fails to evaluate a
requested quantile contributes only to the failure count. Compare the counts
with the original H and review the failed attempts before interpreting how
often the selected shift changes. These frequencies depend on the fitted
parent and the stated simulation controls.

### Interpreting selected-H bootstrap failures

When attempts fail, the CLI prints a summary on standard error. The report
also records nonzero counts as diagnostics named `bootstrap_failed_` followed
by the category below. Count each attempt at its first failure. These counts
sum to `bootstrap_failed`, even when the declared failure policy permits an
interval. Use `bootstrap_attempts` in the JSON settings for the individual
stages and reasons. For a failure-fraction refusal, the full explanation
remains in `bootstrap_refusal_detail` in the same settings.

| Category | Interpretation and next check |
| --- | --- |
| `domain` | A candidate fitted shape is outside [-0.8, 0.6]. Check which H and bound occur in the ledger. All five candidates must be eligible. |
| `variance` | The calibration missed its variance precision target. Check the candidate and reported precision. |
| `cutoff` | The calibration variance passed its precision check, but uncertainty in absolute z spans the declared cutoff. The decision is unresolved. |
| `no_pass` | All five decisions resolved and none passed. There is no selected fit for this attempt. |
| `numerical` | A candidate fit or calibration failed numerically. Inspect its H and error message. |
| `other` | Inspect the stage for generation, quantile evaluation or another unclassified failure. |

### Deciding whether to report an interval

Choose the failure limit, precision tolerance, confidence level, probabilities
and replication budget before fitting. There is no default failure allowance.
The packaged example uses `maximum_failure_fraction=0.25` to demonstrate the
ledger. It does not recommend accepting one failure in four for design work.

Read `bootstrap_refusal_code` in the numerical report. The first failed
check withholds **all** requested intervals for this fit.

| Code | What the check means |
| --- | --- |
| `failure_fraction` | No attempt succeeded, or failed attempts divided by all attempts exceeded the declared limit. Equality passes this check. A failure in any requested quantile rejects that entire attempt. |
| `endpoint_count` | Too few complete attempts remain to bracket both percentile endpoints at the requested confidence and number of probabilities. |
| `endpoint_precision` | At least one bracket extends farther from its endpoint estimate than the absolute tolerance in discharge units. Convert the tolerance when converting units. |

For example, one failure in 48 attempts exceeds a zero allowance. Whether
the remaining 47 can support an interval is a separate question. With a
positive allowance, failures may concentrate in records with extreme peaks.
Review the failed stages and the selected shifts even when the interval
passes. The bounds describe the successful refits only. More attempts can
improve endpoint precision but cannot restore missing information about the
catchment or correct systematic loss of difficult refits. Do not change the
seed or relax the controls after seeing the outcome.

In eight synthetic 40-year Gumbel records at 1% AEP, all original fits
selected H=0. Of 384 attempts, 366 succeeded. Every record had a failure,
so the study's zero allowance withheld all eight intervals. Coverage among
issued intervals was **undefined**. The pooled success rate cannot determine
whether any one record passes. This study establishes no record-length rule.

ARR Book 3 section 2.6.4.6 describes using the parametric bootstrap for
quantile confidence limits and cautions against using it for expected
probabilities. The refusal checks above are Toolkit controls. Passing them
does not establish nominal coverage or account for model bias under
extrapolation. Consider the flood processes, historical evidence and
sensitivity to other plausible fits before adopting a rare design flow.

ARR 2019 Book 3 Chapter 2 §§2.6.4.5 and 2.8.10.3 gives the LH estimators and standardized statistic in equations 3.2.64–3.2.78 and Table 3.2.4. Wang (1997) establishes the LH moments, and Wang (1998) gives the conditional-variance construction used by the provisional standardized diagnostic. See `ffa references ARR3`, `ffa references WANG1997` and `ffa references WANG1998`.

See the [development requirements](../development.md) for the historical, censored, zero and Bayesian workflows and native qualification.
