# FFA Toolkit

Estimate flood quantiles from annual maxima with the `ffa` command-line tool.
Fit discharge or water depth, compare models and export numerical results and
static frequency plots. Elevations require a fixed reference surface and a common datum.
The fitted quantity is then depth in metres.

**Alpha software** for independent analysis. No native Flike equivalence is claimed.
FFA Toolkit is independent of TUFLOW, BMT and WMAwater.

[Documentation](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/README.md) ·
[Engineering guide](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/engineering-guide.md) ·
[Supported calculations](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/initial-delivery-matrix.md) ·
[Changelog](https://github.com/Chain-Frost/ffa-toolkit/blob/main/CHANGELOG.md)

## Install and run

Use Python 3.11–3.14 in a virtual environment. Hosted qualification targets Windows
CPython 3.11. Install from PyPI or use `python -m pip install .` from a source checkout.

```console
python -m pip install --pre ffa-toolkit
ffa --version
```

Run this example in a writable directory. Both `demo` and `gumbel` must be new.
The three synthetic peaks are enough to check the workflow. They cannot establish
a reliable design flood.

```console
ffa init --example ordinary-settings.json --output demo
ffa inspect --ams demo/ordinary-ams.csv
ffa validate --ams demo/ordinary-ams.csv --settings demo/ordinary-settings.json --frequency-report
ffa fit --ams demo/ordinary-ams.csv --settings demo/ordinary-settings.json --output gumbel --frequency-report
```

Open **gumbel/report.html** offline. Compare the fitted Gumbel curve in
`frequency.svg` with the observations. The settings request non-exceedance
probabilities of 0.5 and 0.9, corresponding to 50% and 10% annual exceedance
probability (AEP). This point fit supplies no uncertainty interval.

![Three observed peaks and two fitted Gumbel quantiles](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/ordinary-frequency.svg?raw=true)

Keep `results.json`, `results.csv`, the source and settings snapshots, and the
recorded software version together. Check the warnings before using any estimate.

## Prepare annual maxima

- For [DWER cross-tabs](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/dwer.md),
  select the water-year start and year label explicitly with `ffa convert-dwer`.
- [Screen the record](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/ams-qa.md)
  with `ffa screen-ams`. Record analyst decisions before `ffa adopt-ams-review`.
  Missing years, exclusions, zeros and censored observations have different meanings.
- Declare [discharge units](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/installed-classified-exposure.md#discharge-units)
  or use the [depth and elevation settings](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/work/depth.md).
  Verify the quantity, year definition and source evidence before fitting.

## Choosing an example

```console
ffa capabilities --distribution gev
ffa examples --distribution gev --method bayesian
ffa explain l-moments --format markdown
ffa manual > method-manual.html
```

The offline manual walks through ordinary L-moments and Bayesian lognormal
analysis. See [fit settings and examples](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/fit-examples.md)
for filtered exports, classified observations and the optional unified settings format.
Use `ffa agent-usage` for the offline [automation guide](https://github.com/Chain-Frost/ffa-toolkit/blob/main/AGENT_USAGE.md).

| Analysis | Available options |
| --- | --- |
| Deterministic | Ordinary L-moments, GEV LH-moments, selected-H and parametric bootstrap |
| Bayesian | Lognormal, Gumbel, GEV, LP3 and annual-maximum GP with explicit model settings |
| Additional evidence | Selected historical, censored, regional-prior and shared-rating combinations |
| Reports | Numerical outputs and optional static plots for eligible records and models |

Check the installed combination with `ffa validate` including `--frequency-report`
when a plot is required. Unsupported combinations fail explicitly. Validation checks
the request. The analyst remains responsible for hydrological suitability.

## Interpret the result

In the manual's 40-year synthetic example, Gumbel, GEV and LP3 estimates span
218–224 m³/s at 10% AEP and 348–440 m³/s at 1% AEP. Model choice can matter
most where observations are sparse. Compare models and review the uncertainty
within each fit separately from Monte Carlo precision.

Check [frequency conventions](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/frequency-conventions.md)
before comparing with [Ryan Hydrology regional estimates](https://github.com/Chain-Frost/ryan-hydrology/blob/main/docs/ffa-comparison.md).
[Ryan Core](https://github.com/Chain-Frost/ryan-core) supplies shared unit and file operations.

## Project

The supported interface is the CLI. See the [development guide](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/development.md),
[compatibility contract](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/compatibility-contract.md)
and [third-party notices](https://github.com/Chain-Frost/ffa-toolkit/blob/main/THIRD_PARTY_NOTICES.md).
[Sustainable Use License 1.0](https://github.com/Chain-Frost/ffa-toolkit/blob/main/LICENSE) applies.
This licence is not OSI-approved open source.
