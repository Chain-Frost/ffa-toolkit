# Using FFA Toolkit from an agent

Use the installed `ffa` command. Run `ffa --version` and record the version with each analysis.
Run `ffa agent-usage` to read this guide offline. All examples below use synthetic annual
maxima. They exercise the software and carry no recommended site assumptions.

For current [engineering examples](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/engineering-guide.md)
and [validation evidence](https://github.com/Chain-Frost/ffa-toolkit/blob/main/docs/validation/README.md),
check the revision against your installed version. Use `ffa capabilities` for available workflows.

Tools that index installed Python packages can read the curated `capabilities.json` resource
with `importlib.resources.files("ffa_toolkit")`. The synthetic recipes use
the installed CLI to check Gumbel and ordinary LP3 quantiles, fixed-H GEV support
and diagnostics, and same-source comparisons at matched AEPs.
The installed `ffa capabilities` command lists the full workflow catalogue.

## Prepare a gauge record

Use an explicitly selected year convention. This example assumes a July start and June ending year.
Replace `001` with the actual site identifier, preserving leading zeroes.

```console
ffa convert-dwer --input daily.xlsx --water-year-start-month 7 --year-label end --station 001 --output peaks --format json
ffa screen-ams --ams peaks/AMS_001.csv --evidence peaks/QA_001.json --output review --format json
```

Inspect the extraction manifest and review register. Stop for analyst decisions.
Never manufacture approval, replace blanks with zeros or assume missing quality evidence is satisfactory.
Use `ffa adopt-ams-review --help` for adoption and optional classified output.
These discharge checks are separate from statistical low-flow screening.

For water depths use the explicit quantity declaration and length units.
For elevations require the reference elevation and common datum before fitting.
Never infer a bed elevation from a record minimum or identify a quantity by units alone.

## Try a comparison

Run these commands from a writable directory. Each output directory must be new.
The Gumbel and two-parameter lognormal examples use the same three observations.

```console
ffa capabilities --distribution gumbel --format json
ffa examples --method deterministic --format json
ffa schema --workflow ffa-ordinary-lmoments/1 --unified
ffa init --example ordinary-settings.json --unified --output demo --format json
ffa init --example ordinary-ln2-settings.json --output alternative --format json
ffa inspect --ams demo/ordinary-ams.csv --format json
ffa validate --ams demo/ordinary-ams.csv --settings demo/ordinary-settings.json --frequency-report --format json
ffa validate --ams demo/ordinary-ams.csv --settings alternative/ordinary-ln2-settings.json --format json
ffa fit --ams demo/ordinary-ams.csv --settings demo/ordinary-settings.json --output gumbel --frequency-report --format json
ffa fit --ams demo/ordinary-ams.csv --settings alternative/ordinary-ln2-settings.json --output ln2 --format json
ffa compare gumbel ln2/results.json --format json
```

Three years are insufficient to infer a reliable rare design discharge. Use this example
to verify command handling, file pairing, units and signed changes.

## Prepare a real analysis

1. Preserve the original bytes. Inspect the source before selecting a method.
   `ffa inspect --ams SOURCE --format json` accepts `Year,AMS` CSV, classified
   `Year,Kind,Value,Lower,Upper` CSV and supported exposure or marked-history JSON.
   Review the year range, gaps, annual counts, period ledger and warnings. A gap
   supplies no exposure. A missing year, an excluded record, an observed zero and a
   censored measurement have different meanings. Do not remove or recode them to make a fit pass.
2. Intersect `candidate_workflows` with the requested analysis and `ffa capabilities --format json`.
   Candidates are structural possibilities. Confirm the unit, year definition, record
   classification, threshold, rating frame, prior evidence, fixed parameters and requested
   estimands with the analyst or the supplied project specification. Never choose a prior,
   censor threshold or model because an example happens to run. Use `ffa explain` for the
   method register and `ffa manual` for the offline HTML manual.
3. Use `ffa examples --workflow SCHEMA_ID --format json` to obtain exact filenames.
   `ffa init --distribution gumbel --method deterministic --output starter` selects a
   unique discharge combination. Use `--example SETTINGS_FILENAME` for explicit depth or elevation
   templates and when more than one discharge template matches.
   `--unified` selects the optional `ffa-fit/2` envelope. `--non-exceedance 0.5 0.9 0.99`
   replaces the probability grid in either format. The command validates and exports
   a synthetic source and settings together. Keep any real analysis in separate files.
4. Export the matching Draft 2020-12 schema with `ffa schema --workflow SCHEMA_ID`.
   Add `--unified` for `ffa-fit/2`. Use the exact workflow ID even for unified settings.
   The schema checks structure. Only the fit validators check source hashes, dimensions,
   ordering, support and cross-field restrictions. Review all source declarations before
   binding a required `source_sha256` to the digest returned by inspection. Never replace
   a mismatched digest without establishing which source was intended.
5. Run `ffa validate` with the final bytes and the same plot flag intended for `ffa fit`.
   Check declared versus informative years and the returned SHA-256 digests. Resolve
   warnings with the analyst. Validation runs no inference, writes no files and cannot
   establish convergence, fitted support, uncertainty coverage or bootstrap success.
6. Run `ffa fit` once per agreed configuration. Keep each report directory intact.
   Every published fit includes the original source and settings bytes. The report
   records their SHA-256 digests and the Python, NumPy and SciPy versions. Check the
   receipt status and warnings before using any values.

## Interpret and compare

Settings use non-exceedance probability F. For a 1% annual exceedance probability
(AEP), specify F = 0.99. Keep the discharge unit explicit. An AEP is an annual
probability, not a prediction of when the next flood will occur.

Read `results.json` for provenance, diagnostics, settings and typed results.
Keep `results.csv` and `report.txt` with it. Where supported, `--frequency-report`
adds static SVG, coordinate CSV and HTML files. Plot eligibility depends on
the workflow and the record. The JSON receipt and results document share a
`warnings` list of messages and `warning_details` with stable codes.

Pass two or more report directories or `results.json` files to `ffa compare`. Input
digests, discharge units, year definitions and rating frames must match. Comparison
checks the workflow, estimator, family and method of each report. For a directory,
it checks both saved snapshots against that report and labels its snapshot status
`verified` when both are present and consistent. Standalone files and older
directories missing a snapshot are `unverified`. Review scientific validity
separately. The first report is the baseline. Each difference is the corresponding value minus the baseline
in the reported unit. Arrays follow argument order. A null cell has no comparable
value. Review partial and unmatched rows separately. Comparison does not interpolate,
convert units or rank models. Check original reports for selection and bootstrap failures.

Distinguish a fitted quantile, a quantile at expected parameters, posterior mean and
median quantiles, and a posterior predictive quantile. Compare like estimands and
interval constructions. Monte Carlo standard errors describe numerical variability.
They do not measure flood uncertainty. State where precision is unassessed, identify
extrapolation beyond the observed record and retain divergent-moment warnings.
Independent mathematical fits do not establish native Flike equivalence.

## Automation contract

Use an argument vector and capture stdout, stderr and exit status separately. For
the fit commands above, `--format json` emits one JSON document to stdout.
`ffa schema` always emits JSON. Discovery lists are arrays. On failure read
`error.code` and `error.message` in `ffa-error/1`. Avoid parsing the message.

| Exit | Code or result | Action |
| --- | --- | --- |
| 0 | Validation or inspection | Check warnings and the nominated workflow before fitting. |
| 0 | Fit status `fitted` | Open the receipt's `results` path and check diagnostics. |
| 0 | Fit status `no_selection` | Report the candidate ledger. No fitted quantile exists. |
| 1 | `io_error` | Check paths, permissions and installed resources. |
| 2 | `invalid_arguments`, `unsupported_workflow` | Recheck help and the installed catalogue. |
| 2 | `template_not_found`, `ambiguous_template`, `invalid_template` | Check selectors and the requested grid. Use `error.choices` when present. |
| 2 | `invalid_source`, `invalid_settings`, `invalid_inputs` | Correct source or settings against the intended evidence and revalidate. |
| 2 | `plot_unsupported` | Check whether a numerical-only deliverable is acceptable. |
| 2 | `output_exists` | Preserve existing work and choose a new output directory. |
| 2 | `fit_refused` | Review the model assumptions, inputs and numerical diagnostics. |
| 2 | `bootstrap_refused` | Inspect `error.results` when present. A refused bootstrap with an explicit plot request leaves no report directory. |
| 2 | `invalid_comparison` | Check report completeness, provenance and compatible coordinates. |

Never relax acceptance criteria, silently change the probability grid or rerun with
different seeds to obtain a preferred result.
