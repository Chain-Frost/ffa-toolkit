# Hydrological QA for annual maxima

The review checks a systematic annual maximum series (AMS) against supplied
hydrological evidence before fitting. The analyst decides how to handle each
candidate. The sequence follows the data review, annual maxima, rating error,
missing record and low-flow guidance in Australian Rainfall and Runoff
Book 3, Chapter 2, §§2.3.1, 2.3.3, 2.3.7, 2.3.11, 2.6.3.8 and 2.6.3.9.
[ARR Book 3 v4.2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf)

## Screen

```console
ffa screen-ams --ams SOURCE --evidence EVIDENCE.json --output NEW_REVIEW_DIRECTORY
```

The screen accepts discharge `Year,AMS` CSV, classified systematic
`Year,Kind,Value,Lower,Upper` CSV and systematic
[`ffa-classified-exposure/1` JSON](installed-classified-exposure.md).
Duplicate year labels and duplicate row identities make the review
ambiguous and are refused. Missing years between source rows are listed
as unlisted ranges. A year enters the ledger only through a source row
or an explicit unobserved declaration in the evidence. A CSV row ID
`csv-row-N` counts data records from 1, excluding the header. An evidence-only
unobserved year has ID `evidence-year-YYYY`.

The output directory contains exact input bytes in `source.snapshot` and
`evidence.json` (when supplied), a reproducible `review.json`, and a static
`review.csv` ordered by year. Omit `--evidence` to review source-only
properties. The report records `not_assessed` wherever there is insufficient
applicable evidence. Keep the reference records cited in the evidence with
the project data and use stable file IDs, hashes and record locations in
references. The commands snapshot the submitted evidence JSON and use its
assertions. The analyst verifies the cited records.

### Evidence format

All keys shown below are optional except `schema_version`, `station_id`,
`years` and each entry's `year`. Use ISO calendar dates and decimal strings for
discharges. Include the source hash when producing evidence from a fixed
source. When a classified JSON source declares a source and effective unit,
provide evidence in its original measurement unit.

```json
{
  "schema_version": "ffa-ams-qa-evidence/1",
  "station_id": "Example gauge",
  "discharge_unit": "m3/s",
  "water_year_start": "07-01",
  "water_year_label": "end",
  "boundary_candidate_days": 2,
  "high_peak_threshold": "500",
  "years": [
    {
      "year": 2002,
      "peak_date": "2001-10-12",
      "measurement_basis": "instantaneous",
      "completeness": "incomplete",
      "monitoring_gaps": [
        {"start": "2001-08-01", "end": "2001-08-14", "reference": "Gauge outage log"}
      ],
      "maximum_established": {
        "reference": "Independent gauge comparison",
        "detail": "Flood season hydrographs corroborate the annual maximum outside the monitoring gap."
      },
      "evidence_refs": ["Original peak series, 2001-10-12"]
    }
  ]
}
```

`water_year_label` is `start` or `end` and refers to the calendar year
containing the first or last day. Supply it together with
`water_year_start` (`MM-DD`). A January 1 year has the same label under both
conventions. The original classified source year definition stays in the
report and derivative. For CSV, unit and water-year definition are required
when producing a derivative. Review calendar assertions and the absence of
any normalisation of a time zone or timestamp before interpreting dates.

| Year evidence | Accepted content |
| --- | --- |
| `peak_date`, `event_id` | Original peak date and a documented event identifier. An identifier requires `evidence_refs`. An event ID shared by valid dates in adjacent water years flags documented dependency. |
| `completeness` | `complete`, `incomplete` or `missing`. A year with no source row needs `missing` or `incomplete` and no observed `peak_date`. |
| `monitoring_gaps`, `maximum_established` | Inclusive gap dates and a reference. The optional `maximum_established` contains a `reference` and `detail` explaining how a maximum was established despite a gap. |
| `quality_flags` | Objects with `code`, `status`, `reference` and optional `meaning`. Supply the documented interpretation of agency-specific codes. |
| `checks` | Objects keyed by `instrument`, `rating_curve`, `ams_extraction`, `boundary_dependency`, `pilf`, `extreme_high_peak` or `non_homogeneity`. Each has `status`, `reference` and `detail`. |
| `measurement_basis`, `discharge_unit` | Row-level basis `instantaneous`, `daily_mean`, `averaged` or `unknown`, and original row unit for checking against the AMS unit. |
| `value_status` | `true_zero`, `missing_sentinel` or `invalid`; requires references to corroborating records in `evidence_refs`. |
| `verified_maximum` | Independently established annual maximum with decimal `discharge`, `reference` and optional `peak_date`. The replacement date, if supplied, must fall within the declared water year. |
| `evidence_refs` | List of stable references to the supporting evidence snapshot and records. |

### Findings

Each check records `verified_problem`, `candidate`, `not_assessed` or
`clear`, along with a reason and the evidence needed to resolve it. The report
shows the strongest finding and preserves the individual details and
references. A clear subcheck describes the stated evidence, such as the peak
date agreeing with the boundary. It certifies only the check described.

| Reason code | Review |
| --- | --- |
| `incomplete_water_year` | Check monitoring gaps against flood season and corroborating data. A documented maximum can clear an incomplete year. Unassessed gaps remain candidates regardless of coverage percentage. |
| `instrument` | Resolve invalid quality codes, telemetry problems, spikes and clipping using the primary measurements or other verified data. |
| `rating_curve` | Check rating epoch, extrapolation, calibration and datum. Consider an admitted rating-error workflow for a genuine flood with measurement uncertainty. |
| `boundary_dependency` | Check actual event identity using hydrographs or other corroboration. `boundary_candidate_days` (integer 1–366) flags close valid dates in adjacent years. Distance alone supplies an advisory flag and cannot establish independence. After confirmed dependency, assess the next-largest independent peak in the affected year. |
| `ams_extraction` | Check year labels, instantaneous versus averaged observations, units and any independently verified maximum. Reconcile incorrect year assignments against the original series and rerun the review with superseding source bytes. |
| `zero_negative_missing` | Distinguish true zero, missing and sentinel values, invalid negatives and small positive values. A genuine zero needs supporting evidence. Any inference involving zeros requires an explicitly admitted workflow. |
| `pilf` | Cite results from [`ffa screen-low-flow`](installed-low-flow.md) as advisory evidence. New censoring uses the separate `ffa adopt-low-flow` approval workflow. The fit-time [physical low-discharge advisory](issue150-discharge-advisory.md) remains a different check. |
| `extreme_high_peak` | Optional `high_peak_threshold` flags observed peaks at or above a specified discharge. Check stage, rating, hydrograph, rainfall, historical information and nearby gauges. Retain corroborated extreme peaks. |
| `non_homogeneity` | Assess documented regulation, gauge relocation, changes in contributing area, land use, datum and representativeness. Select analysis periods with engineering justification. |

Heuristics are opt-in. Review uses only supplied thresholds, evidence and the
source's explicit records. Grouped, historical, depth and elevation sources
require separate analysis. Daily-resolution DWER files may provide review
context. An extracted daily value must be shown to meet the intended
instantaneous sampling basis before it serves as an instantaneous annual
maximum.

## Approve dispositions

```console
ffa adopt-ams-review --review REVIEW_DIRECTORY --decision DECISION.json --output NEW_ADOPTION_DIRECTORY
```

The decision schema is `ffa-ams-qa-decision/1`. Required top-level fields
are `schema_version`, `source_sha256`, `evidence_sha256`, `review_sha256`,
`approve` (literal `true`), `analyst` (nonempty identity) and `decisions`.
Set `evidence_sha256` to JSON null if evidence was omitted. Hash the exact
snapshot, evidence and `review.json` bytes, respectively. Adoption replays
the review and verifies equality before applying decisions. Revised
inputs require a new review and renewed approval.

Each decision includes `source_row_id`, `year`, `disposition`,
`justification` and `evidence_refs`. Add decimal `corrected_discharge`
for a correction. References must appear in the year’s reviewed evidence
or findings. Each approved disposition is recorded by identity and year.
Omitted decisions leave the existing source classification and any
unresolved flags visible in the audit register.

| Disposition | Application |
| --- | --- |
| `retain` | Keep the original measured or threshold-classified record. Genuine exact zero may be retained in the QA ledger with supporting evidence. |
| `correct` | Use the matching `verified_maximum` for the same year, in recorded units, with the specified reference. Adoption records original and approved values, peak dates when available, reason and approval. |
| `exclude` | Preserve the year and original token as excluded. A new exclusion requires supporting hydrological evidence for an unresolved finding. PILF selection or a high-peak advisory alone supplies no basis for exclusion. |
| `missing` | Preserve or establish an explicitly unobserved year. Converting a sentinel into a missing row requires evidence and keeps the original token in the audit. |
| `censor` | Record an existing explicit censor disposition. New censor bounds require the applicable separate workflow and approval. |

Add `--derive` to also write `likelihood-source.json`, a separately validated
classified exposure source. A real year keeps its ID and membership. Missing
and excluded years occupy the declared ledger without likelihood terms.
Existing valid censor bounds keep their real-year likelihood contributions.
Two informative years cannot both be approved or exported with the same documented
flood event ID. For a replacement, cite an independently established alternative
maximum and provide its distinct `verified_maximum.event_id` with supporting evidence.
Supply the new peak date when known. A different date or magnitude alone
cannot establish independence. Event IDs are unique to a flood across the
station record, even when peak dates are unavailable. A report-only partial review can
leave the other year unresolved. Mere proximity of peak dates remains advisory.

The original CSV or JSON and evidence remain in immutable audit snapshots.
The likelihood derivative sets `plotting` to null because the original rank
population may no longer apply. The adoption report records
`source_plotting_omitted`. Review plotting assumptions separately before
requesting a frequency report. The derivative preserves decimal tokens accepted by its schema. Fortran
exponents and surrounding CSV field whitespace are normalised only for
JSON admission. Review/adoption preserves the exact originals. Cases
outside classified exposure admission, including an exact zero, can be
reviewed and approved in report-only mode. Use `ffa validate` with the
derivative and intended settings to check method-specific admission.
Adoption gives no native Flike qualification.

The review and adoption reports count source-declared and total declared
years, exact positive, exact zero, exact negative, informative continuous,
missing, excluded, censored, and stated threshold categories. The corrected
count is a subset reported separately. Informative continuous counts
combine exact positive and censored rows. These are category counts for
review, before any fit-specific validation. The CSVs provide a static
year-versus-peak table with gaps and final dispositions; use JSON for the
full references, checks and byte identities.

## Installed synthetic example

From a clean installation, export the bundled examples into a new directory:

```console
ffa examples --output examples
cd examples
ffa screen-ams --ams low-flow-source.json --evidence ams-qa-evidence.json --output screened
```

The synthetic evidence identifies an unrecoverable logger failure in 2003,
a verified transcription correction from 120 to 180.00 m³/s in 2005, and a
corroborated extreme flood of 500 m³/s in 2010. Inspect the flagged records and
`ams-qa-decision-template.json`. The following approval is specific to this
synthetic example.

```python
import json
from hashlib import sha256
from pathlib import Path

decision = json.loads(Path("ams-qa-decision-template.json").read_bytes())
for field, name in (
    ("source_sha256", "source.snapshot"),
    ("evidence_sha256", "evidence.json"),
    ("review_sha256", "review.json"),
):
    decision[field] = sha256((Path("screened") / name).read_bytes()).hexdigest()
decision["approve"] = True
Path("decision.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")
```

```console
ffa adopt-ams-review --review screened --decision decision.json --derive --output adopted
```

Compare `adopted/adoption.json` and both sources. The original and approved
ledgers each declare 13 real years. The original has 11 positive exact
observations, one excluded year, and one missing year. The approved source
has 10 positive exact observations, including one correction, two excluded
years and one missing year. Year 2010 keeps its original value.

Use the same explicitly specified fixed-log-SD lognormal fit to examine
sensitivity. The bundled `low-flow-fit-settings-template.json` supplies
the model, prior, proposal variance, sampler controls and requested outputs.
Bind its settings to each file’s exact hash. The example uses the analytic
conjugate log-location mean as each proposal centre, with the same prior,
likelihood model, scale and requested estimands.

```python
import json
from hashlib import sha256
from math import fsum, log
from pathlib import Path

for label, source in (
    ("original", Path("low-flow-source.json")),
    ("approved", Path("adopted/likelihood-source.json")),
):
    raw = source.read_bytes()
    rows = json.loads(raw)["annual"]
    logged = [log(float(row["value"]) / 100) for row in rows if row["kind"] == "exact"]
    settings = json.loads(Path("low-flow-fit-settings-template.json").read_bytes())
    settings["source_sha256"] = sha256(raw).hexdigest()
    settings["proposal"]["means"] = [fsum(logged) / (len(logged) + 1)]
    Path(f"settings-{label}.json").write_text(json.dumps(settings, indent=2), encoding="utf-8")
```

```console
ffa validate --ams low-flow-source.json --settings settings-original.json
ffa validate --ams adopted/likelihood-source.json --settings settings-approved.json
ffa fit --ams low-flow-source.json --settings settings-original.json --output fit-original
ffa fit --ams adopted/likelihood-source.json --settings settings-approved.json --output fit-approved
```

In each `results.json`, match the `posterior_median_quantile` rows at
`input_non_exceedance_probability` 0.90 and 0.99. The source hashes differ,
so read the two reports directly. The `ffa compare` command requires the same
input hash.

| AEP | Original median (m³/s) | Approved median (m³/s) | Median change |
| --- | ---: | ---: | ---: |
| 10% | 199.3 | 213.3 | +7.0% |
| 1% | 566.6 | 606.4 | +7.0% |

This synthetic sensitivity quantifies the effect of the approved changes on
the stated model. The QA evidence justifies the input decisions. For an
engineering assessment also compare the reported posterior uncertainty,
sampling diagnostics and effective informative record length. These results
were reproduced in a CPython 3.11 CLI regression on the synthetic source.

### Spreadsheet handling

In `review.csv` and `adoption.csv`, the text columns `station_id`, `source`,
`discharge_unit` and `id` receive a leading apostrophe if the first
non-whitespace character is `=`, `+`, `-` or `@`. Numeric tokens keep their
original sign and precision. Use the JSON reports and source snapshots for
exact identifiers and evidence replay.
