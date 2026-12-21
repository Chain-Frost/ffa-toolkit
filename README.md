# FFA Toolkit

Independent flood frequency analysis software, delivered as the `ffa` command-line tool.
Development-stage software under Sustainable Use License 1.0; not OSI-approved open source.
FFA Toolkit is not affiliated with or endorsed by TUFLOW, BMT or WMAwater.

## Install and run

Use Python 3.11 for development and validation on Windows, Linux or macOS. The toolkit is intended
for any operating system supporting its Python and dependency requirements. The minimum supported
Python version remains 3.11; compatibility and qualification evidence are limited to tested environments.

```console
python -m pip install .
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
walkthroughs: [ordinary L-moments](docs/methods/manual.html#examples) and
[explicit fixed-log-SD Bayesian lognormal](docs/methods/manual.html#bayesian-example).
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
[static frequency reports](docs/methods/frequency-plots.md) cover admitted consecutive exact positive
annual maxima, including fixed- or bounded estimated-shape GP with fixed or positive estimated
location, and completed bootstrap intervals. Classified estimated-shape GP remains numerical-only.
See the [Bayesian workflow scope](docs/wp08-bayesian-cli.md) and
[supported-calculation matrix](docs/initial-delivery-matrix.md) for exact settings and limitations.

### Interpreting a short record

A short record can give a plausible point estimate and still provide little information
about a rare flood. In a [synthetic 1% AEP study](docs/work/wp04-tail-coverage.md),
the median absolute error with fixed H=0 was higher for 20 years than for 60 years
under all three distributions. Under the tested settings, selected-H returned
26 point estimates from 48 short records and no intervals. Check the reported
support and refit failures before relying on the estimate. An interval passing
a numerical precision check can still miss the true flow.

### Choosing an example

Run `ffa examples --output examples` and change into `examples`. Each row below pairs a synthetic
source with a settings file. Run `ffa fit --ams SOURCE --settings SETTINGS --output NEW_DIRECTORY`
with the filenames in that row. Use a fresh output directory each time.

| Calculation | Source | Settings |
| --- | --- | --- |
| GEV with fixed location, estimated scale and bounded shape | `ordinary-ams.csv` | `bayesian-fixed-location-shape-gev.json` |
| LP3 with fixed log-flow mean, estimated scale and bounded skew | `ordinary-ams.csv` | `bayesian-fixed-location-shape-lp3.json` |
| Gumbel with classified exposure | `classified-exposure.json` | `classified-exposure-gumbel-settings.json` |
| Annual-maximum GP with classified exposure | `classified-exposure.json` | `classified-exposure-gp-settings.json` |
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

Add `--frequency-report` to the historical GEV example for positions of measured peaks.
For the censored LP3 example the same option plots rank bounds for four informative years.
The two omitted years stay in the source ledger. Neither is assigned a rank.
Known-year historical plots also support lognormal and fixed-skew LP3 fits with an explicit
plotting declaration.

The first six examples produce numerical reports only. For the [fixed-location
fits](docs/methods/quantile-estimands.md#bounded-shape-at-fixed-gev-location-or-lp3-log-flow-mean),
GEV location is a discharge and LP3 location is the mean of the natural log
of the flow relative to the stated reference. Gumbel and GP admit historical
exposure and shared rating separately. The GP examples fix both the lower
endpoint and shape and use annual maxima.

Shared-rating fits report true discharge. They refuse plots that mix measured observations
with true-discharge predictions. Normally each period belongs to one rating epoch. The
[pooled count example](docs/methods/correlated-rating-error.md) lists the years belonging
to each of two epochs. It sums over the possible allocations of the exceedance count.
This works with fixed or estimated log-SD and requires no guessed exceedance dates.

The [positive-threshold model](docs/methods/legacy-zero-threshold.md) requires an explicit
decision to group observations at or below the threshold. It retains the original measurements.
The [numerical standard errors](docs/wp08-bayesian-cli.md#single-run-monte-carlo-standard-errors)
estimate simulation noise in expected AEP and predictive discharge for eligible systematic
lognormal fits. They do not measure hydrological uncertainty.

The [analytic lognormal fits](docs/methods/quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior)
require an explicit prior measure. Add `--frequency-report` to either flat-prior
example to plot pointwise limits for the design flow. In the estimated-scale example,
the median design flow at 1% AEP is 16.05 m³/s. The predictive quantile is 77.83 m³/s.
The first describes the design flow across fitted parameters. The second also accounts
for year-to-year variation. The posterior mean design flow diverges.

Both undated examples require complete detection and a declared reporting process.
They count the monitored years without assigning dates to individual peaks.
When estimating scale, supply a joint prior for location and log-SD. For a regional
prior with fixed scale, supply the location prior directly and identify the training gauges.

The [regional exposure examples](docs/work/issue-63-regional-prior.md) combine counted
groups and dated historical peaks with a supplied prior. The training gauges must exclude
the analysed site. Both examples produce numerical reports only.

Systematic regional-prior lognormal and scale-only GEV/LP3 support optional frequency reports
for complete consecutive positive exact annual maxima only.

When selected-H bootstrap refits fail, the CLI reports counts by reason and retains the
ordered attempts. See [selected-H guidance](docs/methods/lh-moments-gev.md) before
interpreting an interval or changing the settings.

The separate `ffa screen-low-flow`
and `ffa adopt-low-flow` commands preserve source evidence and require analyst approval before
preparing a fixed-log-SD censor-fit source. A practical discharge warning does not select or censor
observations. See the [low-flow workflow](docs/work/installed-low-flow.md) and
[delivery matrix](docs/initial-delivery-matrix.md); routine and clean installed-wheel acceptance passed; applicable full scientific acceptance is tracked in #1.
The existing opt-in known-scale exact-record lognormal fixed-budget diagnostic remains bounded;
other models do not inherit its numerical precision claims. Independent synthetic posterior comparisons and
bounded selected-H/bootstrap operational evidence are integrated through #70; #83 optimises runtime
without changing the scientific contracts. The #109 selected-H stream cache passed the paired installed
benchmark (2.0524× median speedup for the retained 24-refit workload, with identical reports and attempts).
See the matrix for admissions and limitations.

Further GP/free-parameter and family/prior bindings, broader exposure/rating combinations,
practical numerical accuracy, general censored reports, operational reliability and genuinely
matched published-result comparisons remain active requirements. Unspecified native prior,
threshold and unknown-year historical laws remain unsupported pending explicit disposition.
Internal components are not all installed workflows. Unsupported workflows fail explicitly. The [delivery tracker #1](https://github.com/Chain-Frost/ffa-toolkit/issues/1) records current assignments.

Prefer maintained NumPy/SciPy statistical and numerical operations over custom algorithms.
Routine engineering fits should take seconds, and demanding analyses minutes at most. See the
[library-first numerical strategy](docs/work/library-first-numerics.md).

Mathematical verification and native Flike qualification are separate. No native equivalence is claimed.
The reference compatibility profile is Flike 5.0.306.0 / file3.10; it is not a certification.
CLI only: static reports, plots and offline documentation are permitted. No GUI, TUI, plugin, service,
browser application or separately supported public Python API is in scope.

See [development](docs/development.md), [architecture](docs/architecture-and-validation.md),
[method register](docs/method-registry.json), [scientific references](docs/references.md),
[compatibility contract](docs/compatibility-contract.md), [fixture admission](docs/sample-data-audit.md)
and [third-party notices](THIRD_PARTY_NOTICES.md).

The distribution name is `ffa-toolkit`; the internal import namespace remains `ffa_methods`.
PyPI publishing is [prepared but disabled](docs/publishing.md). No package release has been published.
