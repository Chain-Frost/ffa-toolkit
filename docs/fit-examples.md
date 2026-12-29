# Fit settings and worked examples

Start with the [engineering guide](engineering-guide.md) for record preparation and model comparison.
Use the [calculation matrix](initial-delivery-matrix.md) to check the exact combination before fitting.

## Interpreting a short record

A short record can give a plausible point estimate and still provide little information
about a rare flood. In a [synthetic 1% AEP study](work/wp04-tail-coverage.md),
the median absolute error with fixed H=0 was higher for 20 years than for 60 years
under all three distributions. Under the tested settings, selected-H returned
26 point estimates from 48 short records and no intervals. Check the reported
support and refit failures before relying on the estimate. An interval passing
a numerical precision check can still miss the true flow.
In a [paired experiment](work/wp04-budget-scale.md)
on 64 heavy-tailed 20-year samples, increasing the refit budget from 48 to 192
yielded 22 intervals instead of eight. Only one of those 22 covered the known
1% AEP flow. Check model sensitivity before adopting a design discharge.

The model choice also matters. In the 40-year synthetic example in `ffa manual`,
Gumbel, GEV and LP3 estimates span 218–224 m³/s at 10% AEP and 348–440 m³/s
at 1% AEP. This spread measures sensitivity to the choice of model. It is
separate from uncertainty within any one model.

## Choosing an example

Use `ffa capabilities --format json` for the installed fit catalogue. Filter either
`capabilities` or `examples` by distribution (`ln`, `lp3`, `gev`, `gp`, `gumbel`) and
method (`bayesian`, `deterministic`). With a filter, `examples` prints runnable
commands or exports the matching settings and source files together. Without
filters it retains the full inventory, including templates.

For example, check a GEV fit before running it.

```console
ffa examples --distribution gev --method bayesian --output gev-examples
cd gev-examples
ffa examples --distribution gev --method bayesian
ffa validate --ams ordinary-ams.csv --settings bayesian-location-shape-gev.json
ffa fit --ams ordinary-ams.csv --settings bayesian-location-shape-gev.json --output gev-result
```

Validation reports declared and informative years without fitting or writing files.
Include `--frequency-report` during validation to check plot eligibility. Numerical
convergence, support of the fitted model and report publication are checked during
the actual fit. A preflight pass says nothing about hydrological reliability.

For CSV, classified exposure, marked history and low-flow screening, see [discharge units](work/installed-classified-exposure.md#discharge-units)
for explicit L/s and m³/s conversion. For a 1% AEP quantile use
[non-exceedance fraction](frequency-conventions.md) 0.99.

Add `--frequency-report` to a historical threshold example for positions of measured
peaks or to a censor rank example for the range of possible ranks. The Gumbel
and GP examples use the plotting declaration stored with the source.
For the censored LP3 example the same option plots rank bounds for four informative years.
The two omitted years stay in the source ledger. Neither is assigned a rank.
Known-year historical plots also support lognormal and fixed-skew LP3 fits with an explicit
plotting declaration.

Use `--frequency-report` for bounded-shape GEV and LP3 on complete, consecutive, positive exact records, including fixed scale or location. For the [fixed-location
fits](methods/quantile-estimands.md#bounded-shape-at-fixed-gev-location-or-lp3-log-flow-mean),
GEV location is a discharge and LP3 location is the mean of the natural log
of the flow relative to the stated reference. Gumbel and GP admit historical
exposure and shared rating separately or jointly. Each measured period in a
combined fit must belong to one epoch. The GP exposure and rating examples
fix both the lower endpoint and shape and use annual maxima.

Shared-rating fits report true discharge. They refuse plots that mix measured observations
with true-discharge predictions. Normally each period belongs to one rating epoch. The
[pooled count example](methods/correlated-rating-error.md) lists the years belonging
to each of two epochs. It sums over the possible allocations of the exceedance count.
The same calculation accepts three or more epochs for lognormal fits with fixed or
estimated log-SD, fixed-shape GEV and fixed-skew LP3. Only lognormal fits accept regional information.
Regional training must be disjoint from the site and independent of rating calibration.

The [positive-threshold model](methods/legacy-zero-threshold.md) requires an explicit
decision to group observations at or below the threshold. It retains the original measurements.
The [numerical standard errors](wp08-bayesian-cli.md#single-run-monte-carlo-standard-errors)
estimate simulation noise in expected AEP and predictive discharge for eligible systematic
lognormal fits and fixed-shape GEV or LP3 classified exposure. They do not measure hydrological uncertainty.

The [analytic lognormal fits](methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior)
require an explicit prior measure. Add `--frequency-report` to either flat-prior
example to plot pointwise limits for the design flow. In the estimated-scale example,
the median design flow at 1% AEP is 16.05 m³/s. The predictive quantile is 77.83 m³/s.
The first describes the design flow across fitted parameters. The second also accounts
for year-to-year variation. The posterior mean design flow diverges.

Both undated examples require complete detection and a declared reporting process.
They count the monitored years without assigning dates to individual peaks.
When estimating scale, supply a joint prior for location and log-SD. For a regional
prior with fixed scale, supply the location prior directly and identify the training gauges.

The [regional exposure examples](work/issue-63-regional-prior.md) combine counted
groups and dated historical peaks with a supplied prior. The training gauges must exclude
the analysed site. Both support `--frequency-report` with the declared historical positions.

Systematic regional-prior lognormal and scale-only GEV/LP3 support optional frequency reports
for complete consecutive positive exact annual maxima only.

When selected-H bootstrap refits fail, the CLI reports counts by reason and retains the
ordered attempts. See [selected-H guidance](methods/lh-moments-gev.md) before
interpreting an interval or changing the settings.

The separate `ffa screen-low-flow`
and `ffa adopt-low-flow` commands preserve source evidence and require analyst approval before
preparing a fixed-log-SD censor-fit source. A practical discharge warning does not select or censor
observations. See the [low-flow workflow](work/installed-low-flow.md) and
[delivery matrix](initial-delivery-matrix.md).

The existing opt-in known-scale exact-record lognormal fixed-budget diagnostic remains bounded;
other models do not inherit its numerical precision claims.

## Settings shared by all fit workflows

Existing settings files continue to work. The optional `ffa-fit/2` format separates
the calculation from the requested outputs. Set `workflow` to the exact schema
listed by `ffa capabilities`. Put the original estimator, source declarations and
all remaining model, prior, sampling and precision settings in `model`. Preserve
Bayesian `outputs` unchanged. For deterministic fits, move
`non_exceedance_probabilities` into `outputs`. For example, the following request
uses `ordinary-ams.csv` and returns the 50% and 10% AEP quantiles.

```json
{
  "schema_version": "ffa-fit/2",
  "workflow": "ffa-ordinary-lmoments/1",
  "model": {
    "estimator": "gumbel_lmoments",
    "discharge_unit": "m3/s",
    "year_definition": "synthetic_calendar_year",
    "source_classification": "caller_asserted_complete_exact_positive_annual_maxima"
  },
  "outputs": {"non_exceedance_probabilities": [0.5, 0.9]}
}
```

The report identifies the resolved workflow. Provenance uses the original input
bytes, so changing the settings format changes the settings hash. No estimator,
prior or observation classification is inferred.
