# Historical and censored annual-maximum likelihood

**Method ID:** `censored-historical-likelihood`. **Legacy target:** Flike 5.0.306.0, file 3.10. **Qualification:** no integrated, settings-matched legacy likelihood is yet established.

## Practical purpose and required evidence

An observed year may provide an exact annual maximum, only a lower/upper limit, an interval, no measurement, or an explicit exclusion. Historical threshold information can record years with no floods above an understood perception threshold. It supplies *exposure*, not invented exact annual values. Do not turn missing years into zeros or combine a historical count with annual records describing the same years.

Inputs must retain source year labels, discharge units, source flags, exact/censored/excluded/missing kinds, lower and upper limits, historical time span, threshold/count grouping and any overlap. Supported distribution, zero threshold, prior/no-prior and rating-error settings require separate qualification.

## General mathematical foundation — not an asserted Flike default

For a continuous annual-maximum law with density `f(q|theta)` and CDF `F(q|theta)=P(Q<=q|theta)`, the conventional contributions are:

| Evidence | Single-year likelihood contribution |
| --- | --- |
| Exact q | `f(q|theta)` |
| Left-censored at U | `F(U|theta)` |
| Right-censored at L | `1-F(L|theta)` |
| Interval L to U | `F(U|theta)-F(L|theta)` |

The last expression must be computed stably for narrow or extreme-tail intervals. An independently established zero-threshold atom or discrete bound convention changes these formulas and must not be silently ignored.

For a disjoint exchangeable group with `n_low` at/below threshold T and `n_high` above, the independent product is `F(T|theta)^n_low * [1-F(T|theta)]^n_high`, with a grouping coefficient where the observed sampling definition requires it. Which constants the legacy engine retains is a separate conformance question. Verify independence and nonoverlap before multiplying any group with individual years.

## Undated historical peaks

Use `ffa-marked-history-lognormal/1` for undated measured peaks only if every
exceedance above a constant measured threshold was detected. Each peak must
belong to one homogeneous period. The fit sums over eligible years without
assigning dates. Supply every category count and an independent reporting
law with fixed probabilities for retaining the date and magnitude, only
the magnitude, or only the occurrence. Preferential retention of larger
floods invalidates this law.

Use a numeric `fixed_log_sd` and one-coordinate Gaussian prior to hold the
log-flow standard deviation constant. To estimate it, set `fixed_log_sd` to
`null` and supply a joint Gaussian prior and proposal for the mean of
ln(Q/reference) and the logarithm of its standard deviation. In this
second model, posterior mean design flows diverge for AEP below 50%.
Use the predictive quantile or the posterior median of the design
quantile according to the analysis objective. See the [fixed-scale
example](../work/installed-classified-exposure.md#fixed-scale-lognormal-fit-for-measured-peaks-without-dates)
and [estimated-scale example](../work/installed-classified-exposure.md#estimated-scale-lognormal-fit-for-measured-peaks-without-dates).
Both fits exclude rating errors, plots and native mapping.

## Regional priors for classified lognormal exposure

Use `ffa-classified-exposure-regional-lognormal/1` for a supplied Gaussian
prior based on disjoint regional training gauges. From the exported examples
directory run either command.

```console
ffa fit --ams classified-exposure.json --settings classified-exposure-regional-fixed-settings.json --output regional-fixed
ffa fit --ams classified-exposure.json --settings classified-exposure-regional-estimated-settings.json --output regional-estimated
```

Declare one analysed gauge for the whole source, the full training gauge list
in a common namespace, evidence provenance, `site_in_regional_estimate: false`
and `overlap_policy: "disjoint_training_gauges_only"`. Verify that regional
training excludes every local record, including historical and counted observations.
The program checks declared identities. It cannot detect aliases or verify independence.

Both examples combine ten local years with one regional density. Changing the
reference from 20 to 10 m3/s adds ln(2) to the regional location mean.
Units must agree. The proposal uses the local reference. At fixed log-SD
the prior is a Gaussian on location alone. With `fixed_log_sd` set to null,
supply both coordinates and the full covariance, including the cross term.
The prior translation leaves log-SD and covariance unchanged. At estimated
scale the upper design-flow mean diverges for AEP below 50%. Use predictive
quantiles or posterior limits according to the analysis objective.

The [regional contract](../work/issue-63-regional-prior.md) documents the
training assumptions and independent reference calculations. No regional
fitting, shared rating, undated peak model, precision audit, plot or native
qualification is included in this combination.

## Plotting, uncertainty and current status

ARR Book 3 §2.6.2 equations 3.2.35–3.2.36 give the plotting starting point, **not permission to re-rank a reduced uncensored sample**. Historical perception duration, excluded years and distinct count groups change the available ranking evidence. A later report must identify input provenance, accepted count structure, nonoverlap check, likelihood model, posterior or bootstrap uncertainty as applicable, plus integration error separately. The installed classified-exposure lognormal workflow admits explicitly disjoint systematic records, counted groups and declared historical periods with fixed or estimated log-SD and a supplied Gaussian prior. The single-threshold frequency report is available for its admitted exposure/rank contract; wider threshold, censor, family and rating combinations remain separately specified. See [installed classified exposure](../work/installed-classified-exposure.md) and the [supported-calculation matrix](../initial-delivery-matrix.md). The prepared likelihood implementation reuses validated evidence and constants during sampling, with the same contributions used for explicit ledger reporting; this changes execution, not the observation law or its native qualification.

**Scientific basis:** ARR 2019 Book 3 Chapter 2 §§2.6.2, 2.6.3.1–2.6.3.4 and equations 3.2.35–3.2.36, 3.2.40–3.2.49 (`ARR3`); Kuczera (1999), DOI 10.1029/1999WR900012 (`KUCZERA1999`).

**Observed legacy evidence:** some samples retain excluded individual rows, others grouped counts; source-run pairings and rules are not yet established (`LEGACY_SAMPLES`). **Implementation rule:** preserve original evidence, reject double-counting, do not fabricate undated years. **Unresolved:** matched native likelihood, multiplicity constants, historical exposure settings, measurement/rating effects and numerical diagnostics. Bundled citations are available through `ffa references`.
