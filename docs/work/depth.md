# Annual maximum depth and water elevation

Issue [#194](https://github.com/Chain-Frost/ffa-toolkit/issues/194) extends the existing annual maxima
fits to explicitly declared water depth. Use metres for every effective depth. Discharge remains
the default when quantity is omitted.

## Declare the series

For `Year,AMS` and `Year,Kind,Value,Lower,Upper` CSV inputs, declare quantity and source unit in fit
settings. In `ffa-fit/2`, put these fields in `model`. Keep the CSV headers unchanged.

```json
{
  "quantity": "depth",
  "source_length_unit": "mm"
}
```

For elevations, declare the vertical datum and one fixed, physically meaningful reference surface
for the entire series. The reference needs its own unit and the same datum. For example, a water
level of 102.4 m AHD above a fixed bed at 100.0 m AHD gives a depth of 2.4 m.

```json
{
  "quantity": "elevation",
  "source_length_unit": "m",
  "vertical_datum": "AHD",
  "reference_elevation": {"value": "100.0", "unit": "m", "datum": "AHD"}
}
```

Use `m` or `mm` for either length unit. Supply the reference as a decimal string. Both lengths
are converted to metres before exact decimal subtraction, followed by the numerical range
checks used by the fit. A negative absolute elevation can yield positive depth. A common shift
in the levels and reference leaves the converted depths invariant. Choose the reference from
survey or physical evidence and use a single datum for every supplied level, including censor
bounds and historical thresholds.

In classified exposure JSON, put the same declarations in the **source file**. Omit
`discharge_unit` and `source_discharge_unit` for either depth or elevation. All declared annual
measurements, retained measurements, censor bounds, group thresholds, known historical peaks and
plot thresholds use the source length unit. The settings retain the SHA-256 of the original source
bytes. Update the digest after any edits to that file.

## Fitting and reporting

Ordinary L-moment and GEV L/LH-moment workflows take complete positive exact depth maxima.
Systematic Bayesian fits accept the CSV formats already supported for their model. Classified
exposure Bayesian fits admit the same classified annual rows, count groups and known-year
historical records as their discharge counterparts, subject to each model's support constraints.
The established frequency plot eligibility rules also apply. Plot coordinates and ranks use the
converted depths. Counts, years, source IDs and frequency definitions carry through.

Use **metres** for dimensional model settings, outputs and dimensional precision tolerances.
Existing setting names such as `reference_discharge` and Bayesian `outputs.discharges` refer to
effective depths in a depth analysis. A log model uses the ratio of depth to the declared positive
reference depth, and prior coordinates retain their established identifiers and transformations.
Depth analyses require depth-appropriate settings and any supplied prior to have depth-appropriate
provenance.

All admitted measured depths and active censor bounds and detection thresholds must be positive.
A genuine zero is distinct from a missing observation and is refused as an active measurement or
bound. This applies to log models and the installed continuous fits. Explicit exclusions still
reserve their years and contribute no density. The source and report never silently clip, offset,
reclassify or discard a measured depth. Shared-rating workflows, imported discharge regional priors,
ARR threshold workflows, undated marked history, and discharge low-flow screening and advisories
are unsupported for depth. Exact CSV inspection lacks model declarations. Use `ffa validate` with
both source and settings to preflight a depth or elevation CSV.

Depth reports identify the input representation, source length unit, reference and datum when
applicable, and the effective metre unit. Numeric report JSON identifies the quantity as
`depth`. Established schema keys and model coordinates in JSON retain their names. Frequency
coordinate CSV and plots identify depth directly. Report snapshots retain the input and settings
bytes for replay. Reports carry the existing independent mathematical status.

## Worked CLI examples

Export a paired synthetic elevation example, validate it and generate its report.

```console
ffa init --example elevation-annual-settings.json --output depth-example
ffa validate --ams depth-example/elevation-annual.csv --settings depth-example/elevation-annual-settings.json --frequency-report
ffa fit --ams depth-example/elevation-annual.csv --settings depth-example/elevation-annual-settings.json --output depth-report --frequency-report
```

`depth-annual-settings.json` is the equivalent direct-depth example. The observed quantities in
both frequency reports are 2.4, 3.2, 1.5, 4.1 and 2.0 m in original source-year order.

The classified exposure example uses millimetre elevations above a -100 m reference, giving
measured annual depths of 13, 8, 6 and 3 m, a known historical peak at 15 m and a historical
threshold at 10 m. The two historical count sources contribute five non-exceedances in total.

```console
ffa init --example elevation-classified-exposure-settings.json --output historical-example
ffa fit --ams historical-example/elevation-classified-exposure.json --settings historical-example/elevation-classified-exposure-settings.json --output historical-depth-report --frequency-report
ffa fit --ams historical-depth-report/source-exposure.json --settings historical-depth-report/source-settings.json --output historical-depth-replay --frequency-report
```
