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

The integrated FFA3 delivery (#152) adds fixed- or estimated-log-SD classified historical/grouped lognormal fits,
explicit single- and multiple-threshold historical plots, and systematic shared-rating lognormal fits
with fixed or estimated log-SD. It also adds supplied disjoint regional Gaussian priors for estimated-
scale systematic lognormal fits and supplied-prior GEV/LP3 fits with fixed location/shape and
estimated scale. Regional-prior lognormal and scale-only GEV/LP3 support optional frequency reports
for complete consecutive positive exact annual maxima only. Shared-rating plots are not admitted. The bounded
combined historical/grouped and measured-frame rating workflow has explicit JSON settings,
fixed or estimated log-SD, whole-period epoch assignments and source replay; broader rating laws are
not admitted. See #1/#10 for estimated-scale acceptance. The separate `ffa screen-low-flow`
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
matched published-result comparisons remain active requirements. Unspecified no-prior,
zero-threshold and unknown-year historical laws remain unsupported pending explicit disposition.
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
