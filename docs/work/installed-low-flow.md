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

Copy the four example resources from the repository docs/examples directory
or from an installed wheel, using:

```python
from importlib.resources import files
from pathlib import Path

root = files("ffa_methods").joinpath("resources", "examples")
for name in (
    "low-flow-source.json",
    "low-flow-screen-settings.json",
    "low-flow-decision-template.json",
    "low-flow-fit-settings-template.json",
):
    Path(name).write_bytes(root.joinpath(name).read_bytes())
```

Run the screen in a directory with no existing output folders:

```console
ffa screen-low-flow --ams low-flow-source.json --settings low-flow-screen-settings.json --output screened
```

Inspect screened/screening.json before adoption. The synthetic years 2000
and 2001 have equal discharges (distinct original decimal tokens), the
first retained flow is 20, and the proposed illustrative censor threshold
is 10.00. The prior excluded year 2011 and missing year 2012 remain distinct.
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
decision["screening_sha256"] = sha256(report).hexdigest()
Path("decision.json").write_text(json.dumps(decision, indent=2), encoding="utf-8")
```

```console
ffa adopt-low-flow --screening screened --decision decision.json --output adopted
```

Inspect adopted/adoption.json: 13 declared annual years, 11 informative
years, two selected real-year left-censors, zero likelihood groups. The
source snapshots and decision are retained byte-for-byte. Bind the
synthetic fit settings to the derived bytes:

```python
import json
from hashlib import sha256
from pathlib import Path

derived = Path("adopted/likelihood-source.json").read_bytes()
settings = json.loads(Path("low-flow-fit-settings-template.json").read_bytes())
settings["source_sha256"] = sha256(derived).hexdigest()
Path("fit-settings.json").write_text(json.dumps(settings, indent=2), encoding="utf-8")
```

```console
ffa fit --ams adopted/likelihood-source.json --settings fit-settings.json --output fitted
```

The independent one-dimensional posterior reference for this illustrative
case is proportional to a standard Normal prior on the mean of ln(Q/100),
nine exact lognormal densities and two factors of Phi(ln(10/100)-mu).
The fixed log-SD is 0 (SD = 1), the reference posterior mean is approximately
-0.2651979345, and the SD approximately 0.2914513157. Finite sampled
estimates are not exact quadrature values or native qualification.
The candidate selection and posterior reference are for the synthetic
case only. No release or merge is implied.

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
