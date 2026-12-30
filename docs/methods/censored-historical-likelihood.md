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

Use a marked-history workflow for undated measured peaks only if every
exceedance above a constant measured threshold was detected. Each peak must
belong to one homogeneous period. The fit sums over eligible years without
assigning dates. Supply every category count and an independent reporting
law with fixed probabilities for retaining the date and magnitude, only
the magnitude, or only the occurrence. Preferential retention of larger
floods invalidates this law.

In `ffa-marked-history-lognormal/1`, use a numeric `fixed_log_sd` and one-coordinate Gaussian prior to hold the
log-flow standard deviation constant. To estimate it, set `fixed_log_sd` to
`null` and supply a joint Gaussian prior and proposal for the mean of
ln(Q/reference) and the logarithm of its standard deviation. In this
second model, posterior mean design flows diverge for AEP below 50%.
Use the predictive quantile or the posterior median of the design
quantile according to the analysis objective. See the [fixed-scale
example](../work/installed-classified-exposure.md#fixed-scale-lognormal-fit-for-measured-peaks-without-dates)
and [estimated-scale example](../work/installed-classified-exposure.md#estimated-scale-lognormal-fit-for-measured-peaks-without-dates).
For GEV with fixed EVT shape or LP3 with fixed log-flow skew, use
`ffa-marked-history-fixed-shape-family/1`. For Gumbel, use `ffa-marked-history-gumbel/1`.
Each uses the same likelihood because all placements use the same annual density
and threshold probabilities. Gumbel uses the zero-shape limit of the GEV law.
For LP3 the exact-peak density includes the discharge Jacobian, while the counts
use the Pearson III CDF and survival probability evaluated at the log threshold.
See the [worked family examples](../work/installed-classified-exposure.md#gev-lp3-and-gumbel-fits-for-measured-peaks-without-dates)
for coordinates and output limits. Marked-history workflows exclude rating
errors, plots and native mapping.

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
fitting, shared rating, undated peak model or precision audit is included in this combination.
Add `--frequency-report` to either example for its admitted single-threshold plot.
Other plot declarations require their own [source and rank conditions](frequency-plots.md#historical-exposure-and-censored-observations).

## Gumbel and fixed-location GP with historical exposure

Use `ffa-classified-exposure-gumbel-gp/1` with a disjoint
`ffa-classified-exposure/1` source. The source and SHA-256 identify the
annual observations, counted groups and dated historical peaks used together.
The measurements must represent annual maxima. The GP location is the
lower endpoint of the annual law. A historical perception threshold
describes the observation process. Neither defines a peaks-over-threshold
sample or event rate.

After exporting the synthetic examples, run these commands in the exported directory.

```console
ffa fit --ams classified-exposure.json --settings classified-exposure-gumbel-settings.json --output gumbel-history
ffa fit --ams classified-exposure.json --settings classified-exposure-gp-settings.json --output gp-history
```

- `classified_exposure_gumbel_bayesian` estimates location and log-scale with
  a joint Gaussian prior. Set both fixed fields to `null`. The law allows
  negative discharge, so log-discharge design summaries are undefined.
- `classified_exposure_gp_annual_maxima_bayesian` estimates log-scale only.
  Supply a fixed nonnegative location and fixed EVT shape xi > -1, with
  xi = -ARR kappa. As in the systematic fit, a nonzero xi must be a normal
  binary64 value. Every exact annual or dated historical peak must exceed
  the location. At or below that endpoint every annual peak exceeds the
  threshold almost surely. Any non-exceedance count there contradicts
  the model. A negative xi also gives a moving upper endpoint.
- Both require `reference_discharge` set to `null`, a supplied Gaussian
  prior in the named coordinates and that same proposal with gamma 1.
  The posterior design means exist. For GP a positive raw predictive
  moment of order h exists exactly when h times xi is less than 1.

For the ten-year example, four systematic peaks and the 1991 peak supply
five densities. The remaining three historical and two grouped years
supply five factors of F(10). Inspect the likelihood ledger at the posterior
mean coordinates and retain both source snapshots. The illustrative
1% AEP results depend on family, prior and support assumptions.
A short record does not establish which upper tail is appropriate.

These fits provide numerical reports with unassessed integration precision.
Add `--frequency-report` to either example for the five measured positions.
The [classified plot contract](frequency-plots.md#classified-gumbel-and-fixed-gp-reports)
also covers multiple historical thresholds and separate systematic rank envelopes.
Shared rating uses a separate numerical schema. This plot excludes rating,
undated peaks and regional priors. See the [mathematical checks](../wp06-additional-family-posterior.md#classified-exposure-for-gumbel-and-fixed-gp)
and ARR Book 3 sections 2.6.3.1 to 2.6.3.3 for the observation model.

## Plotting, uncertainty and current status

ARR Book 3 §2.6.2 equations 3.2.35–3.2.36 give the plotting starting point, **not permission to re-rank a reduced uncensored sample**. Historical perception duration, excluded years and distinct count groups change the available ranking evidence. A later report must identify input provenance, accepted count structure, nonoverlap check, likelihood model, posterior or bootstrap uncertainty as applicable, plus integration error separately. The installed classified-exposure lognormal workflow admits explicitly disjoint systematic records, counted groups and declared historical periods with fixed or estimated log-SD and a supplied Gaussian prior. The installed frequency reports include admitted single- and multiple-threshold histories, single-threshold and highest-band count rank ranges and separate systematic censor envelopes. Each report has source and family eligibility requirements described in the [plotting guide](frequency-plots.md). See [installed classified exposure](../work/installed-classified-exposure.md) and the [supported-calculation matrix](../initial-delivery-matrix.md). The prepared likelihood implementation reuses validated evidence and constants during sampling, with the same contributions used for explicit ledger reporting; this changes execution, not the observation law or its native qualification.

**Scientific basis:** ARR 2019 Book 3 Chapter 2 §§2.6.2, 2.6.3.1–2.6.3.4 and equations 3.2.35–3.2.36, 3.2.40–3.2.49 (`ARR3`); Kuczera (1999), DOI 10.1029/1999WR900012 (`KUCZERA1999`).

**Observed legacy evidence:** some samples retain excluded individual rows, others grouped counts; source-run pairings and rules are not yet established (`LEGACY_SAMPLES`). **Implementation rule:** preserve original evidence, reject double-counting, do not fabricate undated years. **Unresolved:** matched native likelihood, multiplicity constants, historical exposure settings, measurement/rating effects and numerical diagnostics. Bundled citations are available through `ffa references`.
