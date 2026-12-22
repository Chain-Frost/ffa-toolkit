# FFA Toolkit

Independent flood frequency analysis software, delivered as the `ffa` command-line tool.
Alpha software under Sustainable Use License 1.0; not OSI-approved open source.
FFA Toolkit is not affiliated with or endorsed by TUFLOW, BMT or WMAwater.

## Install and run

The alpha covers the [documented CLI workflows](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/initial-delivery-matrix.md).
Use a clean Python 3.11 environment. Hosted qualification targets Windows CPython 3.11.
For a source checkout use `python -m pip install .` from the repository root.
Install the latest published alpha and try the bundled synthetic examples. Record the version for reproducibility.

```console
python -m pip install --pre ffa-toolkit
ffa --version
ffa --help
ffa explain lh-moments-gev
ffa explain l-moments --format markdown
ffa manual > method-manual.html
ffa examples
ffa examples --output examples
cd examples
ffa fit --ams ordinary-ams.csv --settings ordinary-settings.json --output ordinary-result --frequency-report
ffa fit --ams bayesian-fixed-ams.csv --settings bayesian-fixed-settings.json --output bayesian-fixed-report --frequency-report
ffa fit --ams fixed-gev-ams.csv --settings fixed-gev-settings.json --output example-result --frequency-report
```

After installing a wheel, run these same commands (starting at `ffa --help`) from any writable
working directory outside the checkout. `ffa examples` lists every bundled synthetic input and
settings file, marking templates that require analyst input. Export requires a new directory
under an existing parent; existing files/directories are refused. If an I/O failure interrupts
the export, inspect the partial directory and use a new destination for the retry.

The offline manual (`ffa manual > method-manual.html`) contains two complete getting-started
walkthroughs: [ordinary L-moments](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/manual.html#examples) and
[explicit fixed-log-SD Bayesian lognormal](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/manual.html#bayesian-example).
Inspect the exported `Year,AMS` files and settings before fitting. For real work, use admitted
annual maxima and record the actual year definition, units, source and justified model settings.
Non-exceedance F=0.9 means AEP=0.1 (10%) and a 10-year return period, not a periodic event.
Read `results.json`, `results.csv`, `report.txt` and `report.html`; retain the exact
`source-ams.csv` and `source-settings.json` and their recorded hashes. A point fit does not
provide uncertainty limits. Bayesian pointwise quantile limits describe parameter uncertainty,
not Monte Carlo integration error. The synthetic priors, sample budgets and precision
criteria are illustrative, not engineering defaults or evidence of native Flike compatibility.

The examples use generated annual maxima. Installed deterministic paths include fixed-H GEV L/LH,
ordinary Gumbel, LN2, LP3 and fixed/free-location GP L-moment fits for complete positive annual
maxima, provisional selected-H GEV and explicit parametric bootstrap. The explicit Bayesian workflow
supports fixed/estimated-scale lognormal, fixed- and bounded estimated-shape GEV/LP3, Gumbel and
GP annual-maximum models with fixed or positive estimated location and fixed or bounded estimated
shape, explicit supplied priors and admitted classified systematic records. Optional
[static frequency reports](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/frequency-plots.md) cover admitted consecutive exact positive
annual maxima, including fixed- or bounded estimated-shape GP with fixed or positive estimated
location, and completed bootstrap intervals. Classified estimated-shape GP remains numerical-only.
See the [Bayesian workflow scope](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/wp08-bayesian-cli.md) and
[supported-calculation matrix](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/initial-delivery-matrix.md) for exact settings and limitations.

### Interpreting a short record

A short record can give a plausible point estimate and still provide little information
about a rare flood. In a [synthetic 1% AEP study](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/wp04-tail-coverage.md),
the median absolute error with fixed H=0 was higher for 20 years than for 60 years
under all three distributions. Under the tested settings, selected-H returned
26 point estimates from 48 short records and no intervals. Check the reported
support and refit failures before relying on the estimate. An interval passing
a numerical precision check can still miss the true flow.
In a [paired experiment](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/wp04-budget-scale.md)
on 64 heavy-tailed 20-year samples, increasing the refit budget from 48 to 192
yielded 22 intervals instead of eight. Only one of those 22 covered the known
1% AEP flow. Check model sensitivity before adopting a design discharge.

The model choice also matters. In the 40-year synthetic example in `ffa manual`,
Gumbel, GEV and LP3 estimates span 218–224 m³/s at 10% AEP and 348–440 m³/s
at 1% AEP. This spread measures sensitivity to the choice of model. It is
separate from uncertainty within any one model.

### Choosing an example

Run `ffa examples --output examples` and change into `examples`. Each row below pairs a synthetic
source with a settings file. Run `ffa fit --ams SOURCE --settings SETTINGS --output NEW_DIRECTORY`
with the filenames in that row. Use a fresh output directory each time.

| Calculation | Source | Settings |
| --- | --- | --- |
| GEV with fixed location, estimated scale and bounded shape | `ordinary-ams.csv` | `bayesian-fixed-location-shape-gev.json` |
| LP3 with fixed log-flow mean, estimated scale and bounded skew | `ordinary-ams.csv` | `bayesian-fixed-location-shape-lp3.json` |
| GEV shape only at fixed location and scale | `ordinary-ams.csv` | `bayesian-shape-only-gev.json` |
| LP3 skew only at fixed log-flow mean and log-SD | `ordinary-ams.csv` | `bayesian-shape-only-lp3.json` |
| GEV location and shape at fixed scale | `ordinary-ams.csv` | `bayesian-location-shape-gev.json` |
| LP3 log-flow mean and skew at fixed log-SD | `ordinary-ams.csv` | `bayesian-location-shape-lp3.json` |
| Gumbel with combined exposure and rating | `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-gumbel.json` |
| Annual-maximum GP with combined exposure and rating | `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-gp.json` |
| Gumbel with classified exposure | `classified-exposure.json` | `classified-exposure-gumbel-settings.json` |
| Annual-maximum GP with classified exposure | `classified-exposure.json` | `classified-exposure-gp-settings.json` |
| Gumbel historical thresholds | `classified-multiple-thresholds.json` | `classified-history-gumbel-multiple.json` |
| GP historical thresholds | `classified-multiple-thresholds.json` | `classified-history-gp-multiple.json` |
| Gumbel censor ranks | `classified-informative-ranks.json` | `classified-informative-ranks-gumbel.json` |
| GP censor ranks | `classified-informative-ranks.json` | `classified-informative-ranks-gp.json` |
| Gumbel with shared rating | `bayesian-shared-rating-ams.csv` | `bayesian-shared-rating-gumbel.json` |
| Annual-maximum GP with shared rating | `bayesian-shared-rating-ams.csv` | `bayesian-shared-rating-gp.json` |
| Lognormal numerical standard errors | `bayesian-censored-ams.csv` | `bayesian-censored-mcse-settings.json` |
| Positive-threshold LP3 | `bayesian-positive-threshold-ams.csv` | `bayesian-positive-threshold-lp3-settings.json` |
| Historical GEV with two or more threshold strata | `classified-multiple-thresholds.json` | `classified-history-gev-multiple.json` |
| LP3 with measured-frame historical exposure and shared rating | `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-lp3.json` |
| Censored LP3 with explicit informative-year ranks | `classified-informative-ranks.json` | `classified-informative-ranks-lp3.json` |
| Lognormal with a flat prior on location and fixed log-SD | `bayesian-flat-ams.csv` | `bayesian-flat-fixed.json` |
| Lognormal with a flat prior on location and log-SD | `bayesian-flat-ams.csv` | `bayesian-flat-estimated.json` |
| Undated historical peaks, fixed log-SD | `marked-history.json` | `marked-history-settings.json` |
| Undated historical peaks, estimated log-SD | `marked-history.json` | `marked-history-estimated-settings.json` |
| Fixed log-SD with a regional location prior | `bayesian-regional-exact-ams.csv` | `bayesian-regional-fixed-settings.json` |
| Fixed log-SD with a count spanning two rating epochs | `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-pooled.json` |
| Estimated log-SD with a count spanning two rating epochs | `classified-exposure-shared-rating.json` | `classified-exposure-shared-rating-pooled-estimated.json` |
| Regional location prior with classified exposure | `classified-exposure.json` | `classified-exposure-regional-fixed-settings.json` |
| Joint regional prior with classified exposure | `classified-exposure.json` | `classified-exposure-regional-estimated-settings.json` |

Add `--frequency-report` to a historical threshold example for positions of measured
peaks or to a censor rank example for the range of possible ranks. The Gumbel
and GP examples use the plotting declaration stored with the source.
For the censored LP3 example the same option plots rank bounds for four informative years.
The two omitted years stay in the source ledger. Neither is assigned a rank.
Known-year historical plots also support lognormal and fixed-skew LP3 fits with an explicit
plotting declaration.

The fixed-scale estimated-shape and shared-rating examples produce numerical reports only. For the [fixed-location
fits](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/quantile-estimands.md#bounded-shape-at-fixed-gev-location-or-lp3-log-flow-mean),
GEV location is a discharge and LP3 location is the mean of the natural log
of the flow relative to the stated reference. Gumbel and GP admit historical
exposure and shared rating separately or jointly. Each measured period in a
combined fit must belong to one epoch. The GP exposure and rating examples
fix both the lower endpoint and shape and use annual maxima.

Shared-rating fits report true discharge. They refuse plots that mix measured observations
with true-discharge predictions. Normally each period belongs to one rating epoch. The
[pooled count example](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/correlated-rating-error.md) lists the years belonging
to each of two epochs. It sums over the possible allocations of the exceedance count.
This works with fixed or estimated log-SD and requires no guessed exceedance dates.

The [positive-threshold model](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/legacy-zero-threshold.md) requires an explicit
decision to group observations at or below the threshold. It retains the original measurements.
The [numerical standard errors](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/wp08-bayesian-cli.md#single-run-monte-carlo-standard-errors)
estimate simulation noise in expected AEP and predictive discharge for eligible systematic
lognormal fits. They do not measure hydrological uncertainty.

The [analytic lognormal fits](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior)
require an explicit prior measure. Add `--frequency-report` to either flat-prior
example to plot pointwise limits for the design flow. In the estimated-scale example,
the median design flow at 1% AEP is 16.05 m³/s. The predictive quantile is 77.83 m³/s.
The first describes the design flow across fitted parameters. The second also accounts
for year-to-year variation. The posterior mean design flow diverges.

Both undated examples require complete detection and a declared reporting process.
They count the monitored years without assigning dates to individual peaks.
When estimating scale, supply a joint prior for location and log-SD. For a regional
prior with fixed scale, supply the location prior directly and identify the training gauges.

The [regional exposure examples](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/issue-63-regional-prior.md) combine counted
groups and dated historical peaks with a supplied prior. The training gauges must exclude
the analysed site. Both examples produce numerical reports only.

Systematic regional-prior lognormal and scale-only GEV/LP3 support optional frequency reports
for complete consecutive positive exact annual maxima only.

When selected-H bootstrap refits fail, the CLI reports counts by reason and retains the
ordered attempts. See [selected-H guidance](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/methods/lh-moments-gev.md) before
interpreting an interval or changing the settings.

The separate `ffa screen-low-flow`
and `ffa adopt-low-flow` commands preserve source evidence and require analyst approval before
preparing a fixed-log-SD censor-fit source. A practical discharge warning does not select or censor
observations. See the [low-flow workflow](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/installed-low-flow.md) and
[delivery matrix](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/initial-delivery-matrix.md); routine and clean installed-wheel acceptance passed; applicable full scientific acceptance is tracked in #1.
The existing opt-in known-scale exact-record lognormal fixed-budget diagnostic remains bounded;
other models do not inherit its numerical precision claims. Independent synthetic posterior comparisons and
bounded selected-H/bootstrap operational evidence are integrated through #70; #83 optimises runtime
without changing the scientific contracts. The #109 selected-H stream cache passed the paired installed
benchmark (2.0524× median speedup for the retained 24-refit workload, with identical reports and attempts).
See the matrix for admissions and limitations.

Further family and prior bindings, broader exposure and rating combinations,
practical numerical accuracy, general censored reports, operational reliability and genuinely
matched published-result comparisons remain active requirements. Unspecified native prior,
threshold and unknown-year historical laws remain unsupported pending explicit disposition.
Internal components are not all installed workflows. Unsupported workflows fail explicitly. The [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) records current assignments.

Prefer maintained NumPy/SciPy statistical and numerical operations over custom algorithms.
Routine engineering fits should take seconds, and demanding analyses minutes at most. See the
[library-first numerical strategy](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/library-first-numerics.md).

Mathematical verification and native Flike qualification are separate. No native equivalence is claimed.
The reference compatibility profile is Flike 5.0.306.0 / file3.10; it is not a certification.
CLI only: static reports, plots and offline documentation are permitted. No GUI, TUI, plugin, service,
browser application or separately supported public Python API is in scope.

See [development](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/development.md), [architecture](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/architecture-and-validation.md),
[method register](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/method-registry.json), [scientific references](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/references.md),
[compatibility contract](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/compatibility-contract.md), [fixture admission](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/sample-data-audit.md)
and [third-party notices](https://github.com/Chain-Frost/ffa-toolkit/blob/main/THIRD_PARTY_NOTICES.md).

The distribution name is `ffa-toolkit`; the internal import namespace remains `ffa_methods`.
See the [changelog](https://github.com/Chain-Frost/ffa-toolkit/blob/main/CHANGELOG.md) and [publication procedure](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/publishing.md).
