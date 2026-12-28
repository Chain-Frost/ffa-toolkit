# Convert DWER daily cross-tabs to annual maxima

`ffa convert-dwer` prepares per-gauge annual peak candidates from an existing WA Department of
Water and Environmental Regulation (DWER) daily cross-tab. Its numeric output uses the Toolkit
`Year,AMS` convention. Assess coverage and peak evidence before declaring a series admissible for a
flood frequency fit.

```console
ffa convert-dwer --input dwer-export.xlsx --water-year-start-month 7 --year-label end --output ams
```

Require both year settings. A July–June year ending in June 1976 is labelled `1976` with
`--year-label end` or `1975` with `--year-label start`. Select calendar years with
`--water-year-start-month 1` and either label convention. Day counts follow the Gregorian calendar.

For the Mt Samson selection described in [issue #189](https://github.com/Chain-Frost/ffa-toolkit/issues/189):

```console
ffa convert-dwer --input dwer-export.xlsx --water-year-start-month 7 --year-label end --station 706207 --first-year 1968 --last-year 2001 --station-names site-names.json --output mt-samson
```

Use a JSON mapping such as `{"706207":"MtSamson"}` in `site-names.json`. Repeat `--station` to
select multiple site references. The range is inclusive in the selected labels. Omitted selectors
take all identified sites and the observed first or last year at each site, as applicable.
Output requires a new directory beneath an existing parent. Site IDs and optional name
components in output filenames begin with an ASCII letter or digit and may also contain periods,
underscores and hyphens.

## Admitted source layout

Open a local `.xlsx` workbook in read-only mode, or provide an equivalent comma-separated UTF-8
`.csv` with the same header (a UTF-8 BOM is permitted). The first nonblank row in the source sheet
must identify `Site Ref`, `Collected Date`, `Discharge (m³/s) MAX` and a `Quality` column immediately
after the maximum. The ASCII unit spelling `m3/s` is also accepted. Header matching ignores case
and differences in whitespace. Workbooks with multiple possible source worksheets require
`--worksheet NAME`. The repeated `Quality` label is expected in a cross-tab, with the active field
identified by its position immediately after the maximum-discharge column.

Enter text dates as `YYYY-MM-DD`. The converter also accepts native Excel dates and uses the
calendar date of a native Excel datetime. Site references remain strings, preserving text leading
zeros and Excel integer zero-padding formats such as `000000`. Numeric text is read as a decimal,
including exponent notation. Non-numeric sentinels, non-finite or negative discharge, malformed
dates and formulas in required source fields are recorded as input issues. A structurally invalid
quality cell is reported and an otherwise present discharge remains a candidate. Quality codes
are retained as opaque values and imply no station or flow acceptance.

## Output and extraction evidence

- `AMS_<site_ref>.csv` or `AMS_<site_ref>_<name>.csv` contains `Year,AMS` with ascending labels and
  decimal flow in m³/s. A measured zero is `0`. A year without usable discharge is omitted from
  that CSV. A site with no numeric peak candidates appears in the manifest without an AMS CSV.
- `dwer-extraction.json` (`ffa-dwer-extraction/1`) records the source SHA-256, selected worksheet,
  original one-based worksheet rows or logical CSV record numbers, selected columns and explicit
  year convention. Keep the original source available with the manifest to verify the digest.
- `QA_<site_ref>[_<name>].json` (`ffa-ams-qa-evidence/1`) carries the matching AMS digest, water-year
  definition, coverage and a single peak date when unique. Its gap intervals identify dates in
  the declared year where the export has no usable discharge maximum. Physical reasons for the
  gaps require independent evidence. Use this sidecar with the AMS QA workflow in
  [issue #188](https://github.com/Chain-Frost/ffa-toolkit/issues/188).
- `--format json` prints an `ffa-dwer-summary/1` receipt. The default text summary reports sites and
  years exported, missing, partial, incomplete and zero-peak years, warning counts and unresolved
  date conflicts. These counts overlap where applicable. For example, an incomplete year can have
  a zero peak candidate.

Coverage counts distinguish expected daily observations, distinct observed dates including stage-only
dates, usable discharge dates, zero, blank, malformed, duplicate and conflicting observations.
`gap_days` counts absent rows and `discharge_gap_days` counts dates without a usable discharge
maximum. The partial boundary flags identify a first or last observed date inside the declared
period. A year within a station's record can also have inadequate discharge coverage. A station/date
duplicate with the same parsed discharge and quality retains all row identities and counts as one
daily observation. Conflicting discharge or quality excludes the contested date from peak selection
and records the original alternatives for review. Check the original data and resolve the conflict
explicitly before adopting a peak from an affected year.

A peak in an incomplete year is the largest usable daily maximum in the download. Its status
requires review against independent information such as monitoring coverage or actual flood events.
All tied peak dates and quality codes are in the manifest. Use `ffa validate` with analyst-approved
settings to check an admitted fit input. The numeric CSV lacks the extraction coverage details
needed to establish whether the record is complete, and zero flows or missing years can require
an explicitly classified exposure workflow. The converter makes no hydrological corrections or
quality-code interpretations.

## Validation

The acceptance case described in #189 uses the local, unredistributed Mt Samson source workbook and
34-year reference CSV for direct comparison. The July–June ending-year example places the December
1975 peak in water year 1976. Synthetic regression cases cover that boundary and other month
choices, multi-site extraction, a derived worksheet, leap-year day counts, missing exposure,
zeros, conflicts, input errors, and the existing `ffa validate` and `ffa fit` entry points.

Read-only XLSX parsing uses `openpyxl` (MIT) with `defusedxml` (PSFL), and CSV parsing uses the Python
standard library. Formulas are read as source tokens and produce diagnostics in required fields.

On Linux x86-64 with CPython 3.11.18 and openpyxl 3.1.5, two fresh CLI processes converted a
synthetic 39,812-row, 22-column XLSX in 12.5 and 14.1 seconds with peak resident memory of 59.7
and 61.0 MiB. The four-station input included two stage-only stations, sparse discharge and a
derived sheet. The resulting bundles were byte-identical and contained 56 exported peak
candidates and 56 missing water years. Direct comparison with the original Mt Samson workbook
and CSV remains pending access to both source files.
