# Installed advisory low-flow screening and analyst adoption (#84)

This independently specified, bounded workflow is **not native Flike
qualification**. It uses the existing USGS MGBT 1.0.7 MGBT17c conditional
probabilities, published sweeps and WP07 real-year paired-censor adapter.
The initial installed path is systematic, explicitly classified annual
maxima only. Grouped/historical inputs, prior/rating extensions, general
plots and quantity-specific precision are separate admissions.

## Source and settings

Use the same JSON row format as classified exposure: schema
`ffa-classified-exposure/1`, explicit classification
`caller_asserted_disjoint_classified_annual_maximum_exposure`, unique row
IDs and calendar-year labels, source/unit/year definition, decimal strings
for measured discharges, nullable bounds and reasons. For this screening
path groups and historical_periods must be empty arrays and plotting null.
Exact measured values must be nonnegative; excluded rows retain their
values and reasons; missing rows retain their years and null values.
Native flags, pre-censored observations and undeclared exposure are not
interpreted. The screening settings schema `ffa-low-flow-screen/1`
requires the original source SHA-256, method `usgs-mgbt-1.0.7-mgbt17c`,
explicit ordered screened_years and candidate_count (integer or null,
meaning floor(n/2) for the pinned comparator). Named comparator settings
are not a claim about Flike defaults.

The report includes original source content, exact screened year order,
rank-to-year mapping, candidate years, raw flow and transformed rank
statistics, p-values, absolute integration error estimates, sweep settings
and selected ranks, existing excluded/missing/zero years and the first
retained flow. Tied cutoff splits refuse in WP07; ties are not broken by
the year or source identity. The statistic-only log floor never replaces a
source zero. Screening is advisory, and writes no changed fitting source.

## Explicit conversion between L/s and m³/s

To screen measurements recorded in L/s using m³/s, set `"source_discharge_unit": "L/s"`
and `"discharge_unit": "m3/s"` on the classified source. Update the screening
settings hash to match the new source bytes. Both directions and the
[classified exposure aliases](installed-classified-exposure.md#discharge-units)
are supported. The embedded source retains the original measurements.
The statistics, candidate decision and first retained flow use the effective
`discharge_unit`. Keep this unit fixed when comparing equivalent inputs.
The pinned MGBT logarithm floor is a fixed number in the effective unit,
so changing that unit can change the statistic for zeros and very small flows.

When the source declares `source_discharge_unit`, the analyst must include
`discharge_unit` in the approval decision and specify the threshold in the
effective unit. For example, `"censor_threshold": "10.00"` and
`"discharge_unit": "m3/s"` approve 10 m³/s. The adoption ledger records
that threshold and both units. The derived source retains its original
measurements in L/s and stores the corresponding bound of 10,000 L/s.
The fit parser then converts the measurements and bound together.
Single-unit sources still accept the existing decision template without a unit.

## Approval and fitting

The separate decision schema `ffa-low-flow-decision/1` requires the
screening report SHA-256, `treatment: "paired_censor"`, literal
`approve: true`, explicit candidate years, source of approval, decimal
censor_threshold, threshold_source and negative synthetic_start_year.
All candidate years must match, and the complete exact systematic cohort
must have been screened. The decimal and binary64 thresholds must both
lie strictly between the highest selected and lowest retained flows.
Neither the first retained flow nor a default threshold is adopted.
Zero-valued exact source observations refuse the paired lognormal route:
a positive threshold does not qualify an LN/LP3 zero law.

Adoption replays the calculation from the exact source and settings bytes
and checks the complete report against the approved hash. Replay uses exact
report byte equality; if another platform/library revision changes the
numerical report, regenerate the screen and obtain approval of that report,
rather than editing it or silently accepting another result. Keep the
screening and adoption directories as immutable audit artifacts.

The derived source changes only the selected real-year likelihood kind and
upper bound, adding the analyst reason. Selected original flow tokens,
years and source IDs are retained. The source label binds the original,
screening and decision SHA-256 identities; adoption.json records the
derived source hash and exposure counts. The negative editor placeholder
group appears only in the adoption ledger, never in the likelihood.
The original selected exact densities are replaced by one log CDF per
selected year: k log F(h), not k exact densities plus k count terms.

Use the existing installed classified-exposure fixed-log-SD lognormal fit,
with its supplied Gaussian prior/proposal, explicit sampler controls and
derived-source SHA-256. The fit report retains the derived source and
settings snapshots. Keep the adoption bundle alongside it to preserve
the complete original source/decision chain. Screening and adoption are
not themselves fits. The separate fit-time physical low-discharge advisory
(#150/#151) reviews positive observed and modelled discharges against a
unit-aware warning threshold. It does not select MGBT candidates, modify
source rows or supply an adopted censor threshold. An advisory override
belongs to fit settings only, not the screening or decision schema. No automatic exclusion-only operation, partial-tie
or subset adoption, unknown zero-threshold, native variant or historical
group treatment is enabled by this workflow. Posterior numerical precision
is not assessed by screening/adoption, and no flood uncertainty is inferred
from screening probabilities.

## Complete synthetic example

With the wheel installed in a clean environment, use a working directory
outside the checkout where `examples` does not already exist. Export
the approved synthetic examples and enter the new directory:

```console
ffa examples --output examples
cd examples
```

Run the screen and all remaining commands in this directory, with no
existing output folders:

```console
ffa screen-low-flow --ams low-flow-source.json --settings low-flow-screen-settings.json --output screened
```

Inspect screened/screening.json before adoption. The synthetic years 2000
and 2001 have equal discharges (distinct original decimal tokens), the
first retained flow is 20 m³/s, and the illustrative censor threshold is
10.00 m³/s. The prior excluded year 2011 and missing year 2012 remain distinct.
The synthetic decision template is *not* valid until its report identity
is filled in. In a real case the analyst must make the decision and supply
the reason and evidence; do not automatically copy the template approval.

For this synthetic example only, after reviewing the report, bind the
decision to its exact bytes:

```python
import json
from hashlib import sha256
from pathlib import Path

report = Path("screened/screening.json").read_bytes()
assert json.loads(report)["candidate_years"] == [2000, 2001]
decision = json.loads(Path("low-flow-decision-template.json").read_bytes())
assert decision["censor_threshold"] == "10.00"
decision["screening_sha256"] = sha256(report).hexdigest()
Path("decision.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")
```

```console
ffa adopt-low-flow --screening screened --decision decision.json --output adopted
```

Compare the exported annual series in `low-flow-source.json` with
`adopted/likelihood-source.json` and check the counts in `adopted/adoption.json`.
Both sources contain 13 declared years and 11 informative years. The original
has 11 exact observations. The adopted source has nine exact observations and
two left-censored observations (2000 and 2001), each with an upper bound of
10.00 m³/s. Year 2011 remains excluded and 2012 remains missing. The adopted
likelihood has zero groups, and the adoption bundle retains the original
source, screening and decision snapshots.

Bind a separate copy of the fit template to each source. Both fits use a
standard Normal prior on the location of ln(Q/100), a reference discharge of
100 m³/s and `fixed_log_sd: 0` (standard deviation 1 for ln(Q/100)). They
share the requested outputs, proposal variance 0.09, seed 87, 4,000 draws,
minimum effective sample size 2,500 and maximum single weight 0.01.
The template proposal centre of −0.26 fails the weight adequacy check for the
original source. Use its analytic posterior mean of −0.5870505385 as the
original proposal centre. This changes the sampling proposal and leaves the
prior and likelihood for the original observations as specified.

```python
import json
from hashlib import sha256
from pathlib import Path

for label, source in (
    ("original", "low-flow-source.json"),
    ("adopted", "adopted/likelihood-source.json"),
):
    settings = json.loads(Path("low-flow-fit-settings-template.json").read_bytes())
    settings["source_sha256"] = sha256(Path(source).read_bytes()).hexdigest()
    if label == "original":
        settings["proposal"]["means"] = [-0.5870505385]
    Path(f"fit-settings-{label}.json").write_text(json.dumps(settings, indent=2), encoding="utf-8")
```

```console
ffa fit --ams low-flow-source.json --settings fit-settings-original.json --output fitted-original
ffa fit --ams adopted/likelihood-source.json --settings fit-settings-adopted.json --output fitted-adopted
```

The original fit returned an effective sample size of 3,989.16 and a largest
weight of 0.000259861. The adopted fit returned 3,992.52 and 0.000258001.
Both pass the configured checks. In order of original and adopted, the
sampled log-flow location means and SDs were (−0.585371, 0.289556) and
(−0.263455, 0.292223). The independent conjugate reference for the original
is (−0.5870505385, 0.2886751346). The quadrature reference for the adopted fit
is (−0.2651979345, 0.2914513157), using nine exact densities and two
left-censor likelihood factors with the same prior.

### Change in design discharge

Read both `results.json` files. The input non-exceedance probabilities 0.90
and 0.99 correspond to annual exceedance probabilities (AEPs) of 10% and
1%. For each probability, use `posterior_median_quantile` and the lower
and upper `quantile_monte_carlo_probability_limit` rows with
`reported_probability_level` of 0.90. The limits form a central, pointwise
90% posterior interval for the design quantile, estimated by importance
sampling. The weight checks above assess the overall sampling weights.
Calculate the change as 100 × (adopted median / original median − 1) from
the report values before rounding.

| AEP | Original median [lower, upper] (m³/s) | Adopted median [lower, upper] (m³/s) | Change in median |
| --- | ---: | ---: | ---: |
| 10% | 199.3 [124.7, 322.9] | 275.3 [171.9, 447.4] | +38.1% |
| 1% | 566.6 [354.4, 917.9] | 782.5 [488.8, 1,272.0] | +38.1% |

Allowing the two low peaks to contribute as values below 10 m³/s shifts
the fitted log-flow location upward in this synthetic record. With the
lognormal scale held fixed, the location shift multiplies the median
design discharge by the same factor at both AEPs.

## Qualification

The original workflow at `0545aaafacb2fe8824adc65da595c4d9937d2169`
passed 1,358 tests, quality, distribution and clean installed CLI checks
in [run 46520850589](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46520850589)
and [run 46526108935](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46526108935).
The [independent scientific review](https://github.com/Chain-Frost/ffa-toolkit/pull/94#pullrequestreview-6122645888)
accepted the bounded systematic route; the
[actual screen/adopt/fit receipt](https://github.com/Chain-Frost/ffa-toolkit/pull/94#issuecomment-7295059628)
records the independent likelihood and posterior comparisons. These are
historical results for that exact revision, not acceptance of a subsequent
combined tree.

Current reconciliation uses CPython 3.11 on any supported operating system,
with the existing required hosted Windows gate; see
[development.md](../development.md). Recheck the installed workflow against
the current prepared likelihood, report and advisory implementations;
retain the original independent reference criteria. Record the exact
combined revision and executed checks on #94/#84. No native qualification
or broader inference admission follows from the historical evidence.
