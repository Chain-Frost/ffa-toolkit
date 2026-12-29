# Engineering guide

## Prepare the annual series

An annual maximum series (AMS) has one peak per defined year. Record the station
or site, quantity and units, calendar or water-year boundaries and year labelling,
and the source of each peak. Check that the measurement basis matches the design
quantity. A maximum daily mean discharge and a maximum instantaneous discharge
represent different quantities. Review record gaps, incomplete years, changes in
catchment or gauge conditions, the discharge rating and any historical evidence.
Assess whether the maxima can reasonably be modelled as independent draws from
a stationary annual distribution before using that model for design.

For a supported complete exact record, supply a CSV with the header `Year,AMS`.
Each row must describe one unique year and an established annual maximum in the
declared source units. Use [DWER extraction](work/dwer.md) for candidate discharge
series from supported exports and [AMS review](work/ams-qa.md) to document the
evidence and the analyst's decisions before fitting. For depth or elevation use
the [depth and datum declarations](work/depth.md).

| Evidence for a year | Interpretation |
| --- | --- |
| An established annual maximum | Exact observation. Preserve its measured value and document rating limitations. |
| An observed zero | Keep the original observation. Check the [threshold workflow](methods/legacy-zero-threshold.md) for an admitted treatment. |
| A bound on the annual maximum | Censoring retains evidence about the peak. Use the supported left, right or interval bounds only where the evidence establishes them. |
| A gap, unobserved year or excluded observation | Preserve the year and the reason in the ledger. A gap alone supplies no peak magnitude or bound. |
| Historical peaks or information about detection | Document the years, recorded events, detection thresholds and evidence of coverage. Check for overlap with gauged exposure and use an admitted [classified-exposure workflow](work/installed-classified-exposure.md). |

Very small annual peaks may influence the fitted upper tail. Review flagged years
against site evidence and examine sensitivity to a justified treatment. Keep the
source, evidence, analyst decision and effective fit inputs together. See
[low-flow screening and controlled censoring](work/installed-low-flow.md).

## Select a method and check the fit

Use `ffa capabilities --format json` and the [supported-calculation matrix](initial-delivery-matrix.md)
to match the observation type, family, estimator, prior or rating model and
requested outputs. `ffa examples --format json` lists bundled source/settings pairs.
`ffa explain l-moments` and `ffa explain quantile-estimands` give offline method guidance.

| Question | Installed starting point and checks |
| --- | --- |
| How does the fitted curve change with the distribution on a complete annual series? | Compare ordinary L-moment fits with identical observations and probabilities. L-moments summarize the distribution from ordered observations. Compare tail behaviour and allowable support at the requested probabilities. |
| How sensitive is a GEV fit to emphasis on larger peaks? | Use the documented fixed H settings. H=0 gives ordinary L-moments; higher H gives more weight to larger observations. Check the record requirements and any selected-H refit or bootstrap failures. [GEV L/LH methods](wp04-fixed-h-gev-evidence.md) |
| What changes when using prior information, censored observations, historical exposure or rating uncertainty? | Use the corresponding admitted Bayesian family and observation model. Justify the prior in its stated coordinates and the evidence for each observation treatment. Check the chosen rating frame, effective sample size, weight concentration and output-specific numerical diagnostics. [Bayesian workflows](wp08-bayesian-cli.md) |

Use `ffa inspect` to review source structure and `ffa validate` with the intended
settings before fitting. Include `--frequency-report` on both validation and fit
when requesting plots. A successful preflight establishes input eligibility for
that workflow. Review the fit diagnostics and hydrology separately.

## Read and compare results

- **Probability and units.** Non-exceedance `F = 0.99` gives annual exceedance
  probability `AEP = 1 − F = 0.01` (1%) and a 100-year average return period under
  the fitted annual model. An AEP describes each year under that model.
  Check the quantity, units and axis labels before comparing. [Frequency conventions](frequency-conventions.md)
- **Estimand.** A deterministic point fit evaluates the fitted distribution.
  A Bayesian expected-parameter quantile evaluates the distribution at posterior
  mean parameters in the documented coordinates. Posterior design-quantile
  summaries describe the distribution of a fixed-probability quantile across
  parameter draws. A predictive quantile inverts the distribution for a future
  annual maximum after averaging over parameter uncertainty. An expected AEP
  averages the exceedance probability at a supplied flow. [Quantile estimands](methods/quantile-estimands.md)
- **Uncertainty and extrapolation.** Check which quantity an interval covers,
  its level and whether the interval is available. The plotted intervals are
  pointwise where provided. Bootstrap and posterior limits use different
  constructions. Monte Carlo error describes numerical integration precision.
  Check sensitivity across justified choices of model, priors and thresholds,
  particularly when estimating a rare quantile beyond the observed record.
  [Frequency plots](methods/frequency-plots.md)
- **Replay and adoption.** Retain the report folder with its exact source and
  settings snapshots and recorded hashes. Read the diagnostics and warnings
  alongside the numerical rows before adopting a design estimate. Record the
  chosen model and estimand, data decisions, uncertainty and sensitivity.
  Native Flike qualification requires a separate settings-matched comparison
  under the [compatibility contract](compatibility-contract.md).

## Work through the installed examples

Run these commands after installation in a writable working directory. Each
`--output` names a fresh directory. The examples use synthetic data and explicit
settings for demonstrations. Use site evidence to select engineering settings.

### 1. Fit and review a complete discharge series

```console
ffa init --example ordinary-settings.json --output ordinary-input
ffa inspect --ams ordinary-input/ordinary-ams.csv
ffa validate --ams ordinary-input/ordinary-ams.csv --settings ordinary-input/ordinary-settings.json --frequency-report
ffa fit --ams ordinary-input/ordinary-ams.csv --settings ordinary-input/ordinary-settings.json --output ordinary-fit --frequency-report
```

Find the fitted Gumbel point estimates of approximately 2.03 and 4.75 m³/s at
50% and 10% AEP in `results.csv`. Open `report.html` and check that the curve
and probability labels agree with the
numerical result and coordinate CSV. This point fit supplies no interval.

### 2. Compare two models on the same series

```console
ffa init --example ordinary-lp3-settings.json --output lp3-input
ffa fit --ams lp3-input/ordinary-ams.csv --settings lp3-input/ordinary-lp3-settings.json --output lp3-fit --frequency-report
ffa compare ordinary-fit lp3-fit
```

At 10% AEP, the LP3 estimate is approximately 5.71 m³/s, about 0.97 m³/s above
the Gumbel estimate. The comparison
verifies saved reports and requires matching input bytes, year definition, units
and observation frame. Its differences quantify model sensitivity for these
settings. Use the individual diagnostics and site evidence when evaluating the
models.

### 3. Distinguish Bayesian outputs

```console
ffa init --example bayesian-fixed-settings.json --output bayesian-input
ffa fit --ams bayesian-input/bayesian-fixed-ams.csv --settings bayesian-input/bayesian-fixed-settings.json --output bayesian-fit --frequency-report
```

Locate the 10% AEP design outputs and the probability-at-flow output in
`results.json`. Inspect the 80% posterior design-quantile limits and the separate
numerical precision diagnostic for the expected AEP. Settings describe a
synthetic Gaussian prior on mean log flow and fix the log-flow standard
deviation at 1 (its natural logarithm is 0).

### 4. Convert elevations to depths and replay the fit

```console
ffa init --example elevation-annual-settings.json --output elevation-input
ffa validate --ams elevation-input/elevation-annual.csv --settings elevation-input/elevation-annual-settings.json --frequency-report
ffa fit --ams elevation-input/elevation-annual.csv --settings elevation-input/elevation-annual-settings.json --output depth-fit --frequency-report
ffa fit --ams depth-fit/source-ams.csv --settings depth-fit/source-settings.json --output depth-replay --frequency-report
```

Check that the original elevation input and fixed reference share a datum in the
settings. Read the reported quantiles in metres of depth above that reference and
verify the replay results. The source snapshot retains the original elevations.
The [depth guide](work/depth.md) also walks through classified historical evidence.
