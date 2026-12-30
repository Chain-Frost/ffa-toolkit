# Annual maxima frequency plots

**Method ID:** `frequency-plots` — independent bounded static presentation, version 1.
Native Flike comparison, model suitability and engineering adoption are not established.

## Purpose and interpretation

Compare observed annual peaks with the fitted design quantiles. A plotting position is a
rank-based visual diagnostic, not the actual flood probability inferred from a distribution.
Adjacent ranks are statistically dependent; a visual fit is not an independent goodness-of-fit test.

Use the Cunnane position from ARR Book 3 v4.2 Chapter 2 section 2.6.2,
printed pp. 35–36, equations (3.2.35) and (3.2.36):
`AEP_i = (i - 0.4)/(n + 0.2)`, `F_i = 1 - AEP_i`. Here n is the number of
supplied gauged annual maxima and i=1 is the greatest discharge. Equal flows receive
consecutive ranks ordered by ascending year; this is a project presentation decision, not
a native convention or an additional statistical estimator. Rank order uses the original decimal value before conversion to binary64 for the plot.
The source snapshot retains the exact recorded decimal, and the coordinate table retains the
plotted value and source record identity.

The horizontal coordinate is proportional to -log10(AEP), with 100% at the left
and rarer events to the right. For spans of up to three decades, intermediate 2/5-decade
AEP labels aid reading; open fitted markers keep coincident observed points visible.
The vertical axis is linear in the supplied discharge unit
and includes zero and signed fitted quantiles; it does not clip nonphysical predictions.
The deterministic graph requires one fitted quantile for each requested non-exceedance
probability. The renderer rejects missing, extra or mismatched probabilities. Lines between
points are visual guides. The point-fit route calculates no intervals.
The exact-record Bayesian route presents already calculated posterior intervals as described below. Support warnings remain visible; refer to the full
analysis and check assumptions before adopting a design discharge.

## Offline worked examples

Use the already bundled, original synthetic examples for each installed deterministic path:

~~~console
ffa fit --ams fixed-gev-ams.csv --settings fixed-gev-settings.json --output gev-plot --frequency-report
ffa fit --ams ordinary-ams.csv --settings ordinary-settings.json --output gumbel-plot --frequency-report
ffa explain frequency-plots --format markdown
ffa manual > method-manual.html
~~~

Copy the source resources from an installed wheel using
`importlib.resources.files("ffa_methods").joinpath("resources", "examples")`.
For fixed GEV, select each explicit H=0–4 in a separate settings file and output directory.
For ordinary LN2, LP3 and GP fixed/free location, use the exact changes in
`ffa explain l-moments --format markdown`; retain each distinct settings file and output directory.

For the three-point ordinary sample (2000:1, 2001:2, 2002:4), descending ranks 1,2,3
have AEP 3/16, 1/2, 13/16; F is the complement. These are independently
hand-calculable plotting positions. Fitted results are the actual run values and are
not additional empirical positions. The deterministic report JSON and CSV are the authoritative
numerical records; their requested probabilities, discharge values and units are unchanged.

The opt-in report adds `frequency.svg` (standalone vector graphic), `frequency-coordinates.csv`
(full numeric F, AEP, Q, row, year and rank plus SVG pixel coordinates), and `report.html`
(self-contained, printable, with the full numerical text report and systematic data table).
It also retains byte-exact input and settings snapshots for the plotted workflows.
Use an existing, user-controlled parent and a new output directory. Files are staged before
publication. On POSIX the final existence check and rename are separate operations, so concurrent
external creation of an empty directory at the same destination is outside the safety guarantee.
Without the flag, previous outputs and schemas remain unchanged.

## Admission and limitations

The admitted deterministic and Bayesian Year,AMS schemas require complete,
consecutive, positive exact systematic annual maxima. The caller's classification,
year definition and unit remain assertions. The plot refuses unresolved gaps rather than treating
them as measured exposure or non-exceedances. Existing unplotted fits are not restricted further.
For classified JSON, see the supported [historical plots](#historical-exposure-and-censored-observations)
and [systematic censor rank bounds](#systematic-censor-rank-bounds). Shared rating,
threshold-mass models and POT remain outside the installed plotting scope.
Selected-H plots require a successfully selected candidate; bootstrap plots require completed intervals.
An annual-maxima GP fit is not a POT workflow. Independence, stationarity,
physical support, model selection, data quality, rating error and engineering adoption still
require review. No native labels or defaults are inferred.

**Sources:** ARR 2019, Book 3 v4.2, section 2.6.2, pp. 35–36, Commonwealth of Australia
(Geoscience Australia), 2019; Cunnane (1978), Journal of Hydrology 37, 205–222,
DOI 10.1016/0022-1694(78)90017-3 (publisher abstract reviewed; full paper not obtained).
Use `ffa references ARR3` and `ffa references CUNNANE1978`.
Independent numeric and installed checks are required before acceptance; native qualification is separate.

## Exact-record Bayesian frequency reporting

The installed explicit lognormal Bayesian schema `ffa-lognormal-bayesian/1` supports
`--frequency-report` for `source_format: year_ams_csv` and consecutive positive exact
systematic annual maxima. Classified-systematic CSV (including censored records) is
intentionally not admitted by this increment. A quantile request is required;
probability-at-flow-only output remains a numerical table.

The renderer consumes the typed quantile results and their canonical report rows, without
running another fit, sampling additional draws or substituting different estimands.
The separately labelled series are quantile at expected source-coordinate parameters,
posterior mean of quantiles, posterior median of quantiles, and posterior predictive
quantile (the inverse averaged CDF). Undefined posterior means remain absent; segments
do not bridge missing requested values. The exact recorded lower and upper central
posterior quantile probability limits are vertical intervals at their own requested F.
These are parameter-induced uncertainty in the model quantile, not predictive intervals,
simultaneous bands, bootstrap intervals or numerical Monte Carlo error. Interval
mass and construction, source unit, canonical one-based result-row identity and each
reported numerical precision state are retained in the coordinate CSV and HTML.
No new precision claim follows from a plot. The other Bayesian probability and
return-period quantities remain in the complete numerical report.

Run the bundled synthetic fixed-scale example (copy the two resources from the wheel
as for the deterministic examples):
~~~console
ffa fit --ams bayesian-fixed-ams.csv --settings bayesian-fixed-settings.json --output bayesian-plot --frequency-report
~~~
The bundled estimated-scale example uses the same three observations and the joint prior and sampler controls from the censored example. Run it with `--settings bayesian-estimated-settings.json --output estimated-plot`. Compare F=0.1, 0.5 and 0.9. The first two have finite posterior mean quantiles. At F=0.9 the mean diverges while the other estimands and both pointwise limits remain available.

For the fixed-scale example's three log flows 1,2,3, normal prior N(0,1) and known log SD 0 (SD=1),
the independent posterior log-location reference is N(1.5,1/4). At F=0.9 and
z=Phi^-1(F), the at-expected-parameter quantile is exp(1.5+z), the posterior
mean quantile exp(1.5+z+0.125), the posterior median quantile exp(1.5+z), and
the predictive quantile exp(1.5+sqrt(1.25)*z). The central 80% posterior
quantile interval endpoints are exp(1.5+z+0.5*Phi^-1(0.1)) and
exp(1.5+z+0.5*Phi^-1(0.9)). These analytical values are reference quantities;
the plotted values are the actual finite seeded importance-sampling outputs.
The configured AEP precision audit does not qualify those quantile points.
See `ffa explain quantile-estimands --format markdown` and the installed Bayesian
workflow guidance for the source method and limitations. Native qualification remains separate.

## Bounded-shape Bayesian examples

For the installed three-coordinate schema, copy `ordinary-ams.csv` (flows 1, 2 and 4)
and the two settings resources from the wheel. Run in a new directory:

~~~console
ffa fit --ams ordinary-ams.csv --settings bayesian-gev-plot.json --output gev-shape --frequency-report
ffa fit --ams ordinary-ams.csv --settings bayesian-lp3-plot.json --output lp3-skew --frequency-report
~~~

Both examples estimate location, log-scale and bounded shape with the declared correlated prior.
At F=0.2 and 0.9, the GEV example has both posterior mean design discharges. The LP3 example
has a finite mean at 0.2 and a divergent raw mean at 0.9. Each retains two posterior quantile
limits and a predictive quantile at both probabilities. The fit supplies the omission decision.
Precision is unassessed. See the bounded-shape method for the independent 3D integrals.
Fixed-shape GEV and LP3 use the same exact-record report contract, with the scale assumption and
fixed EVT xi or skew shown explicitly. See the [fixed-shape installed examples](../wp08-bayesian-cli.md).
Only the actual defined numerical rows are displayed; omitted divergent means are not interpolated.

## Analytic lognormal frequency reports

For `ffa-lognormal-explicit-flat-prior/1`, supply the exact CSV, its SHA-256
and the [explicit prior measure](quantile-estimands.md#analytic-lognormal-fits-with-an-explicit-flat-prior).
At least one design quantile and consecutive positive annual maxima are required.
Use a new directory for each output.

~~~console
ffa examples --output inputs
ffa fit --ams inputs/bayesian-flat-ams.csv --settings inputs/bayesian-flat-fixed.json --frequency-report --output p1
ffa fit --ams inputs/bayesian-flat-ams.csv --settings inputs/bayesian-flat-estimated.json --frequency-report --output p2
~~~

The five synthetic annual peaks include two ties at each end. From largest to
smallest, the years are 2003, 2004, 2002, 2000 and 2001, with Cunnane AEPs
3/26, 8/26, 13/26, 18/26 and 23/26. Both plots use these same positions.

At 1% AEP the examples give the following discharges in m3/s, rounded for display.

| Prior | At expected parameters | Posterior design median | Posterior design mean | 90% pointwise design interval | Predictive quantile |
| --- | ---: | ---: | ---: | ---: | ---: |
| P1, flat location, fixed log-flow SD of 1.2 | 20.939 | 20.939 | 24.182 | 8.662 to 50.620 | 27.332 |
| P2, flat location and log SD | 18.413 | 16.051 | Undefined | 4.859 to 399.848 | 77.834 |

The bars show equal-tail limits for each design quantile from the posterior
law of log design flow, Normal for P1 and noncentral Student t for P2. Each
endpoint links to a `quantile_analytic_probability_limit` result. The
predictive curve describes a future annual maximum. P1's median and
expected-parameter markers coincide. All P2 raw mean design discharges
diverge, so the plot omits the mean series. The very wide P2 upper interval
compresses the smaller flows on the linear axis. Use the HTML table or
`frequency-coordinates.csv` to read the individual values.
These analytic fits require no sampling seed. Numerical precision remains
`not_assessed` and native prior semantics remain unqualified.

## Regional-prior lognormal and scale-only GEV/LP3 examples

The regional lognormal schema `ffa-regional-lognormal-bayesian/1` and scale-only
family schema `ffa-scale-only-family-bayesian/1` admit opt-in frequency reports
only for complete consecutive positive exact `year_ams_csv` records. Use the
bundled synthetic examples from the installed resources:

~~~console
ffa fit --ams bayesian-regional-exact-ams.csv --settings bayesian-regional-exact-settings.json --output regional-plot --frequency-report
ffa fit --ams bayesian-regional-exact-ams.csv --settings bayesian-regional-fixed-settings.json --output regional-fixed-plot --frequency-report
ffa fit --ams bayesian-fixed-shape-ams.csv --settings bayesian-scale-only-gev.json --output gev-scale-plot --frequency-report
ffa fit --ams bayesian-fixed-shape-ams.csv --settings bayesian-scale-only-lp3.json --output lp3-scale-plot --frequency-report
~~~

Both regional exact examples use the same three synthetic annual peaks of
0.8, 1.2 and 2.0 m3/s. The first estimates location and log-SD jointly.
The second fixes the SD of log flow at 0.5 and supplies a separate regional
prior on location alone. Changing the reference discharge from 2 to 1
shifts the log-flow mean by ln(2) and preserves the supplied covariance.
The caller declares which gauges supplied the training evidence and must
establish their independence from the local observations.
Both original and effective prior evidence, reference values, assumptions,
warnings and immutable input/settings snapshots remain in the numerical report
and embedded HTML. No regional model is fitted by the plot.

The GEV scale-only example fixes location in the source discharge unit and
EVT xi, and estimates log-scale. The LP3 example fixes the natural-log
flow mean relative to its declared reference and log-flow skew, and estimates
the log of the log-flow SD. Neither fixed coordinate is an estimated parameter.
For F=0.2 and 0.9, the estimated-scale regional and LP3 examples omit the
divergent upper posterior mean of quantiles. The fixed-scale regional and
GEV examples retain both means. Every defined
estimand and pointwise posterior limit is read from the existing canonical
rows, including signed mathematical results and any support warnings. Output
precision remains `not_assessed`; the plotted intervals are not integration
precision. The scale-only examples retain both tied source years.

Classified systematic (including censored or missing rows), incomplete
records, historical/grouped exposure, shared rating and other family/prior
combinations are not newly admitted. Existing separately admitted historical
lognormal plots are unaffected. For the inference basis and retained independent
references, see [regional prior](../work/issue-63-regional-prior.md) and
[scale-only families](../work/issue-63-scale-only.md).

## Gumbel and fixed-location, fixed-shape GP Bayesian examples

The additional schema `ffa-gumbel-gp-bayesian/1` admits plots for exact positive,
consecutive annual maxima and requested design quantiles. It preserves Gumbel's estimated
location/log-scale and GP's fixed location and EVT shape; the GP model is fitted to annual
maxima, not peaks over threshold (POT). All plotted numerical precision states must be
`not_assessed`. Gumbel raw signed quantiles and interval endpoints remain visible;
undefined log10 moments are not fabricated. This systematic schema excludes
probability-at-flow-only and classified records from plotting. Use the
[classified exposure schema](#classified-gumbel-and-fixed-gp-reports) for admitted
threshold and rank declarations. See the
[additional-family method](../wp06-additional-family-posterior.md) for the independent
inference references.

The following installed-wheel example derives separate exact-record settings from the
packaged classified inference examples without altering the original files. Its small
72-draw settings match the existing presentation-only report regression; they are
illustrative and not scientific precision or engineering acceptance criteria. The two
requested probabilities give four central estimands and two actual pointwise posterior
quantile endpoints each. The tied measured years remain distinct.

~~~python
import json
import subprocess
import sys
import tempfile
from importlib.resources import files
from pathlib import Path

root = Path(tempfile.mkdtemp(prefix="ffa-additional-", dir=Path.cwd()))
resources = files("ffa_methods").joinpath("resources", "examples")
ams = root / "annual.csv"
ams.write_bytes(b"Year,AMS\n2000,3.2\n2001,3.2\n2002,3.5\n")
for kind in ("gumbel", "gp"):
    settings = json.loads(resources.joinpath(f"bayesian-{kind}-settings.json").read_bytes())
    settings.update(source_format="year_ams_csv", source="synthetic exact annual maxima for presentation only")
    settings["sampling"].update(draw_count=72, minimum_effective_size=2, maximum_single_weight=0.7)
    settings["outputs"]["non_exceedance_probabilities"] = [0.2, 0.9]
    config = root / f"{kind}.json"
    config.write_text(json.dumps(settings), encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            "-m",
            "ffa_methods",
            "fit",
            "--ams",
            ams.name,
            "--settings",
            config.name,
            "--output",
            kind,
            "--frequency-report",
        ],
        cwd=root,
        check=True,
    )
print(root)
~~~

## Estimated-shape GP annual maxima

The schema `ffa-gp-bounded-shape-bayesian/1` admits exact-record plots for both
fixed-location and positive free-location estimated-shape GP models. This is a fit
to annual maxima, not a POT model. Location is either explicitly fixed in the
discharge unit or estimated on the natural-log coordinate; log-scale and bounded
physical EVT xi (xi = -ARR kappa) are estimated in both cases. No model is refitted
by the renderer. A classified source, incomplete year sequence, missing/zero
discharge or probability-at-flow-only request is refused before sampling.

Export the installed examples into a new directory, change into it, and run the
fixed-location example:

~~~console
ffa examples --output gp-examples
cd gp-examples
ffa fit --ams bayesian-gp-fixed-location-estimated-shape-ams.csv --settings bayesian-gp-fixed-location-estimated-shape-settings.json --output gp-fixed-plot --frequency-report
~~~

For the free-location exact example, keep the same four observations and the original
free-location prior, proposal, output and seed controls. Create a separate settings
file (do not overwrite the classified example):

~~~python
import json
from pathlib import Path

settings = json.loads(Path("bayesian-gp-free-location-estimated-shape-settings.json").read_bytes())
settings.update(
    source_format="year_ams_csv",
    source="synthetic exact annual maxima for free-location estimated-shape GP",
)
Path("gp-free-exact-settings.json").write_text(json.dumps(settings), encoding="utf-8")
~~~

~~~console
ffa fit --ams bayesian-gp-fixed-location-estimated-shape-ams.csv --settings gp-free-exact-settings.json --output gp-free-plot --frequency-report
~~~

The two tied observations (3.2 m3/s in 2000 and 2001) retain separate ranks.
Descending years 2003, 2002, 2000, 2001 have AEP fractions 1/7, 8/21, 13/21 and 6/7.
Each example requests F=0.9 and a pointwise central posterior quantile interval of
mass 0.9. The four defined design estimands and both limits come from canonical
numerical rows, with `not_assessed` precision. The fixed-location probability-at-flow
result at 2 m3/s (F=0, AEP=1, return period one year) remains in the numerical table;
it is not a fitted quantile marker. The fixed-location predictive variance and the
free-location predictive mean and variance diverge under the respective supplied
priors, while the interior design quantiles remain finite. The full HTML report
retains the original warnings. These are illustrative priors, not engineering defaults.

For a paired comparison, rerun each command without `--frequency-report` to a different
new output directory: all five existing numerical/source/settings files must be
identical. The original classified free-location example remains a supported numerical
fit, but requesting its frequency plot exits 2 and produces no output directory.
See the [installed GP settings and inference references](../wp08-bayesian-cli.md#bounded-estimated-shape-gp-annual-maxima-issue-62).

## Selected-H and completed parametric-bootstrap plots

The `ffa-gev-selected-h/1` workflow displays the actual selected fitted quantiles,
with the selected H and provisional calibration explicitly labelled. All five candidate
diagnostics remain in the numerical report. No curve is fabricated when no candidate passes.

For a completed declared parametric bootstrap of an admitted exact-record ordinary,
fixed-H or selected-H fit, each vertical sampling interval uses the actual lower and
upper `quantile_parametric_bootstrap_percentile_limit` values, their recorded confidence
mass and `parametric_percentile_type_7_successful_refits` construction. The interval
describes sampling/refitting variability conditional on successful refits, including
reselection for selected H. It is not a posterior credible interval, prediction
interval, simultaneous band or the numerical Monte Carlo bracket around an endpoint.
The full numerical report preserves the attempted/failed replicate ledger and endpoint
Monte Carlo diagnostics. Per-row Bayesian precision state is blank when not supplied by
the deterministic result contract. A plot does not independently certify precision.

The extended coordinate CSV preserves one-based canonical numerical result row
identity and actual typed interval metadata. The ordinary and fixed-H point-only
coordinate schema is unchanged. Refused bootstrap or no-selected-fit plotting requests
still fail closed; use the same settings without `--frequency-report` to retain the
point-fit or candidate report and applicable attempt ledger.

### Rerunnable synthetic examples

Using the existing synthetic 50-year Gumbel-like record from the selected-H CLI
validation, save and run the following script with the installed package:

~~~python
import json
import subprocess
import sys
import tempfile
from importlib.resources import files
from math import log
from pathlib import Path

root = Path(tempfile.mkdtemp(prefix="ffa-selected-bootstrap-", dir=Path.cwd()))
resources = files("ffa_methods").joinpath("resources", "examples")
ams = root / "annual.csv"
ams.write_text(
    "Year,AMS\n" + "\n".join(f"{1950 + i},{20 - log(-log((i - 0.35) / 50.3))}" for i in range(1, 51)),
    encoding="utf-8",
)
fixed = json.loads(resources.joinpath("fixed-gev-settings.json").read_bytes())
fixed.update(lh_shift=1, non_exceedance_probabilities=[0.9])
ordinary = json.loads(resources.joinpath("ordinary-settings.json").read_bytes())
ordinary["non_exceedance_probabilities"] = [0.9]
bootstrap = {
    "replications": 200,
    "seed": 42,
    "confidence": 0.8,
    "maximum_failure_fraction": 0.0,
    "endpoint_tolerance": 1.0,
}
selected = dict(fixed)
selected.pop("lh_shift")
selected.update(
    schema_version="ffa-gev-selected-h/1",
    estimator="gev_lh_selected_h",
    critical_z=1.96,
    calibration_seed=7,
)
cases = {
    "selected": selected,
    "fixed-bootstrap": {**fixed, "bootstrap": bootstrap},
    "ordinary-bootstrap": {**ordinary, "bootstrap": bootstrap},
    "selected-bootstrap": {
        **selected,
        "bootstrap": {
            "replications": 24,
            "seed": 42,
            "confidence": 0.5,
            "maximum_failure_fraction": 0.25,
            "endpoint_tolerance": 2.0,
        },
    },
}
for name, config in cases.items():
    path = root / f"{name}.json"
    path.write_text(json.dumps(config), encoding="utf-8")
    subprocess.run(
        [
            sys.executable,
            "-m",
            "ffa_methods",
            "fit",
            "--ams",
            ams.name,
            "--settings",
            path.name,
            "--output",
            name,
            "--frequency-report",
        ],
        cwd=root,
        check=True,
    )
print(root)
~~~

These synthetic budgets, tolerances and confidence levels are validation examples,
not adopted engineering settings. The selected-H calibration is provisional.
See the GEV method page and the separate bootstrap evidence for the numerical basis.

## Historical exposure and censored observations

ARR Book 3 section 2.6.2 directs the analyst to Stedinger, Vogel and Foufoula-Georgiou (1993).
We inspected section 18.6.3, equations 18.6.11 and 18.6.12, and cross-checked the construction in USGS Bulletin 17C,
Appendix 5. Hirsch and Stedinger (1987), Appendix C, gives the generalisation to several
thresholds described below. [Author-hosted chapter](https://sites.tufts.edu/richardvogel/files/2019/04/frequencyAnalysis.pdf)
and [USGS Bulletin 17C](https://pubs.usgs.gov/tm/04/b05/tm4b5.pdf).

For one known threshold, let `n` count all disjoint years under observation, including historical years
in which every exceedance would have been detected. Count all `r` measured exceedances once, from either
period. With `a=0.4`, define `C(i,k)=(i-a)/(k+1-2a)` and `p=r/n`. Descending above-threshold rank
`i` receives AEP `p*C(i,r)`. Among the `b` measured below-threshold systematic peaks, descending rank
`j` receives `p+(1-p)*C(j,b)`. The threshold's exceedance fraction has sampling uncertainty, especially
with few events. These empirical positions supply neither fitted quantiles nor quantile uncertainty intervals.

**Independent synthetic reference.** In six historical years, suppose one measured peak exceeds 10 and all
five other years are known non-exceedances. In four fully gauged years take peaks 13, 8, 6, 3. For a historical
peak of 15, the ten-year threshold exceedance fraction is 1/5. With within-group Cunnane ranks the AEPs for
15 and 13 are 3/55 and 8/55. For 8, 6 and 3 they are 7/20, 3/5 and 17/20. The five historical
non-exceedances contribute exposure without discharge markers. If every peak exceeds the threshold, the
upper expression reduces to ordinary Cunnane over all years. A record with no historical surveillance
and complete exact measurements uses the ordinary formula directly.

**Input boundary.** A bound on an individual left-censored year does not establish a surveillance
threshold for every other year. Issue #9 owns the installed representation of disjoint periods, threshold
coverage and counted memberships. The ordinary fit CSV has no such declaration; the separately versioned classified-exposure JSON explicitly supplies it. Never infer historical
exposure from the earliest reported flood or a gap. For an auditable single-threshold calculation, require
an exhaustive partition of years and measured, orderable exceedances. Keep upper bounds on left-censored years as exposure
evidence. Right bounds and intervals can leave magnitude and rank unresolved. Preserve those bounds
in the numerical report and refuse the threshold-based frequency plot; the separate complete-systematic
rank-envelope declaration below does not use this historical risk-set law. Ties within a measured stratum may retain the
documented ascending-year presentation order. An exact value equal to the perception threshold needs an
explicit detection convention. Multiple thresholds, missing years, counts without measured exceedance
magnitudes and intervals crossing a threshold require separate admission.

The internal single-threshold calculation accepts the existing ExposurePeriod, Observation and CensorGroup records. It retains each measured row and its stratum rank. Its exact-rational regression covers both explicit yearly non-exceedances and the equivalent fully accounted group. The installed classified-exposure workflow supplies these contracts through its versioned source JSON and a matching Bayesian fit. The exact-rational positions and original decimal discharges are recorded in exposure-positions.csv alongside the graph coordinates.

A fully declared common detection limit also permits the upper-stratum calculation for systematic data alone. For four monitored years with threshold 10, exact peaks 13 and 12, and two left-censored peaks bounded above by 10, the AEPs are 3/22 and 4/11. The calculation requires the period-wide detection declaration in addition to the yearly bounds.

For the bundled classified-exposure example, replay with
`ffa fit --ams classified-exposure.json --settings classified-exposure-settings.json --output exposure-report --frequency-report`.
The six monitored historical years and four fully gauged years in that example give the
five exact AEP fractions above. Unmeasured years have exposure but no markers. The separate
positions CSV retains source ID, stratum rank, original decimal discharge and numerator/denominator
of the plotting AEP. Numerical posterior rows are unchanged by plotting. Likelihood cases outside
the admitted single-threshold rule may be run without a plot. Native qualification and
output-specific precision remain separate.


### Estimated log-SD for the existing historical plot

Assignment K adds an explicit two-coordinate supplied Gaussian model to the same
classified exposure settings, by setting fixed_log_sd to null and providing the
ordered joint prior/proposal. Replay the existing source with
`classified-exposure-estimated-settings.json`. The empirical positions and
source snapshots are independent of the fitted scale. The upper raw posterior
mean quantile is divergent at F > 0.5 and is not drawn. The other calculated
curves and pointwise intervals retain their actual numerical row identities.
See [the model and independent reference](../work/installed-classified-exposure.md).

### Historical surveillance at several thresholds

The optional `historical_multiple_thresholds` plot accepts disjoint historical periods with
complete surveillance, a measured year and discharge for every historical exceedance, and
explicitly listed, fully gauged exact systematic years. Name every historical period and
counted historical group exactly once in `monitored_period_ids` and every gauged year in
`gauged_years`. The floor for each historical year comes from its original period or group.
A counted group can contribute years when every member was at or below its threshold.
The plot reads the same classified records as the numerical likelihood.

Read thresholds from highest to lowest. At threshold T, include gauged years and historical
years whose declared threshold is at or below T. Remove only the **eligible** years whose
peaks exceeded the preceding threshold. Among the D remaining years, k measured peaks
occupy the new band. If p is the preceding cumulative AEP, this band receives probability
mass (1-p)k/D. Add that mass to p for the next threshold. Within each band, put descending
rank i at p plus the band mass times (i-0.4)/(k+0.2). Gauged peaks below all thresholds
share the final remaining mass by the same ranking rule. An empty band with D positive
adds zero mass. D=0 leaves the conditional fraction undefined and the plot is refused.
Equality at any threshold is refused. Equal magnitudes within a band use ascending year
for presentation. This declaration requires measured, year-labelled exceedances and exact
gauged maxima. Use the separate [count rank declaration](#historical-counts-with-unknown-magnitudes)
for counts without measured magnitudes at the highest threshold.

The HTML shows the eligible years, higher floods removed, conditional denominator,
new exceedance years and exact threshold AEP. The CSV retains original source IDs,
decimal discharges, band boundaries and exact fractions. Empirical positions serve
as graphical comparisons. The statistical fit uses the source likelihood.

| Threshold | Eligible years | Higher floods among them | D | k | Threshold AEP |
| ---: | ---: | --- | ---: | ---: | ---: |
| 20 | 10 | None | 10 | 3 | 3/10 |
| 10 | 6 | 25 and 22 | 4 | 2 | 13/20 |

In the packaged example the 30-unit flood occurred during surveillance at 20 and its
year is outside the second risk set. The descending peaks 30, 25, 22, 15, 12 and 5
have AEPs 9/160, 3/20, 39/160, 87/220, 61/110 and 33/40. Four historical
non-exceedances contribute exposure without a marker. Run the example from the
installed resources with the following command.

```console
ffa fit --ams classified-multiple-thresholds.json --settings classified-multiple-thresholds-settings.json --output threshold-report --frequency-report
```

Both original USGS PDFs were inspected. Bulletin 17C Appendix 5, pp. 75–76,
equations 5–2 through 5–5 gives the recursion and defines the restriction on the
denominator. It lists Cunnane's 0.40 alongside its default Weibull choice of 0.
USGS SIR 2017–5038, Appendix 2, p. 68, figure 2–1, equations 2.1.2–2.1.5,
gives the same construction. The toolkit retains its existing Cunnane convention.
[Bulletin 17C](https://pubs.usgs.gov/tm/04/b05/tm4b5.pdf#page=91),
[USGS SIR 2017–5038](https://pubs.usgs.gov/sir/2017/5038/sir20175038.pdf#page=80).

Hirsch and Stedinger (1987), Appendix C, pp. 725–726, number thresholds from low to high
and evaluate their exceedance probabilities from high to low. On p. 726 the conditional
fraction is `A_j/(A_j+B_j)`. In this example, `A_j` counts measured peaks in the band and
`B_j` counts years known to be at or below its lower threshold. At 20 these counts are
(3, 7). At 10 the counts are (2, 2). The measured 5.00 and the historical non-exceedance in
1996 make up the two lower observations. The three non-exceedances recorded only against
20 supply no classification at 10. The paper represents fully gauged positive flows by a
zero observation threshold; the bottom band has counts (1, 0).

The final plotting formula on p. 726 starts at the non-exceedance probability of the lower
threshold and advances with **ascending** rank in the band. Taking its complement and
reversing the rank gives the **descending AEP** used here, including all six exact fractions
above. The paper writes its bands with an inclusive lower boundary. The toolkit continues
to refuse measured peaks equal to a threshold. [Hirsch and Stedinger (1987), Appendix C](https://doi.org/10.1029/WR023i004p00715).



## Historical GEV and LP3 frequency reports

The two ten-year historical examples above also support Bayesian GEV and Log-Pearson III
fits with estimated location and log-scale. These reports require an explicit historical
threshold declaration, a known year and measured magnitude for each flood above the
surveillance threshold, and complete accounting for the remaining years.

The empirical positions depend only on observed peaks and exposure. Changing the family
changes the fitted curves and limits while preserving the exact fractions in
`exposure-positions.csv`. The single-threshold example has five measured markers and
the multiple-threshold example has six. Historical non-exceedance counts contribute to
the risk sets without producing markers. An unknown year, a count-only exceedance or a
systematic censor-rank declaration cannot supply this historical plotting information.
Shared-rating fits use a different discharge frame and remain outside this report.

Export the example files with `ffa examples --output examples`, enter that directory
and use a new output directory for each run.

~~~console
ffa fit --ams classified-exposure.json --settings classified-history-gev-single.json --output gev-single --frequency-report
ffa fit --ams classified-exposure.json --settings classified-history-lp3-single.json --output lp3-single --frequency-report
ffa fit --ams classified-multiple-thresholds.json --settings classified-history-gev-multiple.json --output gev-multiple --frequency-report
ffa fit --ams classified-multiple-thresholds.json --settings classified-history-lp3-multiple.json --output lp3-multiple --frequency-report
~~~

These synthetic settings fix GEV EVT xi at 0.12 or LP3 log-flow skew at 0.2 and use
an explicit correlated Gaussian prior and matching proposal for each example. Each fit
uses 1,600 draws with seed 87. At F=0.9 (10% AEP) the LP3 posterior mean of design
quantiles diverges under the supplied Gaussian log-scale law. Its marker is omitted.
The finite posterior median, predictive quantile and pointwise posterior quantile
limits retain their own definitions. The 90% limits describe posterior uncertainty.
Numerical precision remains unassessed. No native agreement is implied.

## Classified Gumbel and fixed GP reports

Use `ffa-classified-exposure-gumbel-gp/1` with a source that explicitly declares
the observation design. These plots apply the same single- and multiple-threshold
rules described above to Gumbel and annual-maximum GP. Each measured flood above
a historical threshold must have a known year. Group counts of non-exceedances
help determine probability mass and never become invented annual measurements.
For the examples below, the highest measured peak keeps its AEP of 3/55 in
the single-threshold record or 9/160 in the multiple-threshold record under
either family. Inspect `exposure-positions.csv` for the remaining exact fractions.

After `ffa examples --output examples`, run these commands from inside `examples`.

```console
ffa fit --ams classified-exposure.json --settings classified-exposure-gumbel-settings.json --output single-gumbel --frequency-report
ffa fit --ams classified-exposure.json --settings classified-exposure-gp-settings.json --output single-gp --frequency-report
ffa fit --ams classified-multiple-thresholds.json --settings classified-history-gumbel-multiple.json --output multiple-gumbel --frequency-report
ffa fit --ams classified-multiple-thresholds.json --settings classified-history-gp-multiple.json --output multiple-gp --frequency-report
ffa fit --ams classified-informative-ranks.json --settings classified-informative-ranks-gumbel.json --output ranks-gumbel --frequency-report
ffa fit --ams classified-informative-ranks.json --settings classified-informative-ranks-gp.json --output ranks-gp --frequency-report
```

The last two reports show the systematic rank envelopes developed below. Both
use four informative years of six. For 2004, the Gumbel law extends below zero,
so the upper censor bound of 8 m³/s has a downward arrow. The GP example has
fixed lower endpoint m = 1 m³/s and fixed EVT shape 0.2. Its envelope extends
to m as a display limit. The source lower bound remains blank. No flow is
imputed at m, and neither threshold defines an event rate.

For GP plots, every informative exact discharge, supplied censor bound and
surveillance threshold must strictly exceed m. This leaves all lower-endpoint
orderings unchanged when the common display limit moves from zero to m.
An all-exceedance count at a threshold at or below m can enter a numerical
likelihood, but the plot refuses a threshold there. A negative EVT shape makes
the upper endpoint depend on scale, so the plot imposes no common upper cap.
The source endpoints and omissions remain available in `censor-rank-bounds.csv`.

These synthetic priors illustrate the method. The multiple-threshold Gumbel
example uses Gaussian means 9 and ln(7) for location and log-scale. Reusing
the single-threshold means 5 and ln(3) failed the weight checks for that record.
The examples retain 1,600 draws, seed 87 and the same acceptance criteria.
The pointwise 90% posterior limits describe model uncertainty. Integration
precision remains unassessed. A requested design quantile is required.
Shared rating, free GP location or shape, and combinations of a historical
threshold with a systematic censor envelope remain outside this plot workflow.

An unresolved fit cannot produce a plot. For example, with the six-year
`classified-censor-ranks.json` record, the single-threshold Gumbel prior and a
recomputed source hash, the tested F = 0.001 request encountered an unresolved
interior probability. This is a low-flow calculation (99.9% AEP). The F = 0.01
case returned a negative lower model limit, which is visible with a warning.
Neither outcome authorises replacing a tail probability or discharge by zero.

<a id="systematic-right--and-interval-censored-annual-maxima"></a>

## Systematic censor rank bounds

The explicit classified exposure source accepts `"plotting": {"method": "systematic_censor_rank_bounds"}`
for fixed- or estimated-log-SD lognormal inference, fixed-shape estimated-scale
GEV and LP3, Gumbel and fixed-location fixed-shape GP classified exposure fits.
Request at least one design quantile.
This is a presentation convention, not a new censoring estimator or an estimate of
the probability of any individual flood. The entire record must be consecutive and
fully accounted, with distinct years, at least one positive exact observation and
at least one left-, right- or interval-censored annual maximum. Supply only the
positive censor bounds on censored rows. Historical and grouped records require
a separate threshold declaration. Zero-threshold laws, shared rating and other
family/prior bindings remain outside this admission.

If the source includes missing or excluded years, use the following explicit choice.

```json
"plotting": {"method": "systematic_censor_rank_bounds", "rank_population": "informative_years"}
```

Declare every year, including omissions. The report retains every original row index,
classification and any excluded value. Missing and excluded rows receive no ranks,
AEPs or coordinates. They contribute neither a zero nor a threshold non-event.
The retained sample may contain only positive exact values when omissions are declared.
Here n counts the exact and censored years together. These positions describe the
retained sample. If exclusion depends on flood size, the retained sample may be
biased for the full period. This display makes no correction for such selection.

ARR Book 3 v4.2 section 2.6.2 and Cunnane (1978) motivate the existing complete-record
rank convention; Hirsch and Stedinger (1987), DOI 10.1029/WR023i004p00715, caution
against applying uncensored sample plotting estimators directly to a partially
observed historical record. The publisher abstracts of both papers were reviewed
for this increment; the earlier historical reference work remains separate.
The rule below is an independent **outer bound on possible complete-record
plotting positions**, not a Hirsch–Stedinger historical estimator, an ARR-prescribed
general censor plot, or a native Flike convention.

For each year i, write its closed discharge envelope [L_i,U_i]. A measurement
has L_i=U_i=Q_i. For a left-censor Q <= U_i, positive lognormal or LP3
support gives 0 < Q <= U_i. Its graphical closure uses L_i=0 while the source
lower bound remains absent. GEV and Gumbel use the original upper limit alone.
Their mathematical domains may include negative discharges. Any finite lower
endpoint depends on the distribution parameters and is not a source bound.
A right-censored row has no finite U_i. Closing the endpoints for
display is conservative and does not alter the existing likelihood's strict
lower and inclusive upper censor semantics. Descending discharge, then ascending
year, determines rank for any completion. Define the ordering key (Q,-year).
The smallest possible rank is 1 plus the count of other lower-endpoint keys strictly
greater than i's upper-endpoint key. The largest possible rank is n minus the count
of other upper-endpoint keys strictly smaller than i's lower-endpoint key.
These bounds follow by placing i at its upper or lower endpoint and every other
year at the opposite endpoint, respectively. For an unbounded right-censored
upper endpoint choose a sufficiently large value. For a GEV or Gumbel left-censor use a
lower ordering key below every finite reading. The infinity sentinels never
become measured flows. Because all finite input bounds and exact peaks are
positive, this choice leaves the rank limits identical to the positive-support
calculation. It changes the discharge extent only. Sorting endpoint keys permits binary-search counts
without estimating missing magnitudes. Exact decimal comparisons retain ties
and near ties before conversion to graph coordinates.

Map rank endpoints independently using AEP=(5r-2)/(5n+1), F=1-AEP.
The F interval reverses the AEP endpoint order. A measured year whose rank is
determined has its ordinary point; when its rank is uncertain use a horizontal
dashed segment at the measured discharge. Interval censoring uses a dashed
rectangle (or vertical segment for determined rank). The Cartesian product
of marginal rank and discharge bounds is an outer envelope, not a region in
which every combination is jointly attainable. Right censoring uses the lower-bound
segment and upward arrows; it has no estimated upper discharge or representative
midpoint. These shapes have no probability mass or confidence level. The fitted
distribution quantiles and pointwise posterior quantile intervals are separate
canonical numerical outputs, unchanged by displaying the source. No bootstrap,
predictive or numerical integration uncertainty is inferred from the envelopes.

### Independent worked cases

For exact 6 and 8 followed by a right-censor above 10, the only descending
order is the censored year, 8, 6; the respective AEP positions are 3/16, 1/2,
13/16. The censored rank is known but its discharge is not.

The six-year overlapping example below retains two tied exact readings
and two overlapping intervals. Exhaustively sort the 60 completions formed
from candidate discharges (6), (8), (8), (10,11,12,13), (7,8,10,11,12),
(8,10,11); ties use earlier year first. These independent finite witnesses
attain all endpoints of the closed-envelope bounds. They are not imputed observations.

| Year | Evidence (m3/s) | Descending rank bounds | AEP bounds |
| --- | --- | --- | --- |
| 2000 | 6 exact | 6–6 | 28/31–28/31 |
| 2001 | 8 exact | 2–4 | 8/31–18/31 |
| 2002 | 8 exact | 3–5 | 13/31–23/31 |
| 2003 | Q > 10 | 1–3 | 3/31–13/31 |
| 2004 | 7 < Q <= 12 | 1–5 | 3/31–23/31 |
| 2005 | 8 < Q <= 11 | 1–5 | 3/31–23/31 |

The final rank maximum in 2005 includes a closed-endpoint tie at 8,
which is a conservative envelope rather than a claim that the strict lower
endpoint is attainable in the inference model. Rank uncertainty is not flood
frequency uncertainty. The plot does not claim new native qualification.

Copy the two synthetic resources from the installed example inventory, or export them
with the existing `ffa examples` command. Run in a new directory:

~~~console
ffa fit --ams classified-censor-ranks.json --settings classified-censor-ranks-settings.json --output censor-report --frequency-report
~~~

The fixed-log-SD settings have log SD 0 (SD=1), a supplied Gaussian prior and
explicit proposal, seed 87, and unassessed precision. An estimated-scale replay
can use a separate copy of `classified-exposure-estimated-settings.json`,
with the source SHA-256 replaced by the actual censor-rank source hash and
draw_count set to 8000; retain the other prior/proposal and weight-gate controls.
These illustrative settings do not establish engineering precision.

The additional `censor-rank-bounds.csv` contains source ID, original decimal
observed value or separate censor bounds, exact rank/F/AEP fractions and both
horizontal and vertical SVG endpoint coordinates in the declared unit. A blank
upper discharge or SVG y endpoint means unbounded for a right-censor.
For a GEV or Gumbel left-censor both the lower bound and its SVG coordinate are blank.
Down arrows start at the stated upper limit. The arrow length is graphical
and supplies no further discharge information.
`frequency-coordinates.csv` retains its point-row format: only determined exact
observations and actual fitted/pointwise-limit rows appear there. The HTML
displays both tables' meanings and the complete numerical report.
Compare plain and plotted runs of the same source and settings: all canonical
numerical files and both source snapshots must be byte-identical.


### Worked example with declared omissions

Export the installed examples and run

~~~console
ffa fit --ams classified-informative-ranks.json --settings classified-informative-ranks-settings.json --output informative-report --frequency-report
~~~

Six consecutive years include a missing 2000 and an excluded 999 m³/s in 2002.
Neither enters the ranks or the axis range. Of the four informative years, the
2005 peak above 10 ranks first, followed by the 2003 measurement of 8. The
left-censored 2004 peak cannot outrank 2003, even at its upper limit of 8,
because the earlier year wins a tie. A 2004 peak of 5 would rank below the
2001 measurement of 6, while 7 would rank above it. These two possible
orders establish the bounds without imputing a value. For n=4 the denominator
5n+1 is 21. The AEP coordinates are 1/7 for 2005 and 8/21 for 2003. The other
two peaks each span 13/21 to 6/7. Only the 2003 point has both a measured
discharge and a known rank.


### Systematic GEV and LP3 examples

After exporting the examples, run these commands from the example directory.

~~~console
ffa fit --ams classified-informative-ranks.json --settings classified-informative-ranks-gev.json --output gev-ranks --frequency-report
ffa fit --ams classified-informative-ranks.json --settings classified-informative-ranks-lp3.json --output lp3-ranks --frequency-report
~~~

Both use the same six years above. In 2004, compare the downward arrows
from 8 m3/s on the GEV plot with the envelope extending to the zero display
limit on the LP3 plot. Both span AEP 13/21 to 6/7. The excluded measurement
of 999 m3/s stays in the audit CSV and does not affect the axis limits.
In 2005 both plots show an upward arrow from 10 m3/s. Only the 2003 exact
peak has a determined point rank.

The examples estimate location and log-scale using the supplied correlated
Gaussian priors and matching proposals, 1,600 draws and seed 87. GEV fixes
EVT xi at 0.12. LP3 fixes log-flow skew at 0.2 and uses reference discharge
10 m3/s. Its raw posterior mean design flow at F=0.9 diverges, so that
marker is absent while the other estimands remain. Negative mathematical
GEV quantiles, when present, retain their sign and a nonphysical warning.
The 90% posterior quantile limits describe parameter uncertainty. Numerical
precision remains unassessed. The report does not change the likelihood,
reconstruct missing years or classify these records as a historical survey.

## Fixed constraints and supplied regional information

For bounded-shape GEV or LP3 the same exact-record positions apply when
location, scale or both are fixed. The legend identifies the constraints.
For LP3 the fixed scale coordinate is the natural logarithm of the standard
deviation of natural log flow. Only reported values and limits enter the plot.

A disjoint regional prior changes the fitted distribution without adding years
to the local record. The regional exposure examples use the same monitored and
gauged years as the local threshold example. Declared historical positions or
systematic censor ranks remain mandatory. Shared-rating fits still lack a
common measured and true-flow plotting frame.

Run these commands from the exported examples directory.

```console
ffa fit --ams ordinary-ams.csv --settings bayesian-shape-only-gev.json --frequency-report --output fixed-both
ffa fit --ams ordinary-ams.csv --settings bayesian-fixed-location-shape-lp3.json --frequency-report --output fixed-location
ffa fit --ams classified-exposure.json --settings classified-exposure-regional-estimated-settings.json --frequency-report --output regional-history
```

## Historical counts with unknown magnitudes

To show rank uncertainty at a single historical threshold, add
`"method": "historical_count_rank_bounds"` to the single-threshold plotting
object. Keep the historical and gauged year lists and common threshold.
This opt-in extension requires both measured and count-only exceedances,
complete year accounting, positive exact gauged maxima and no boundary ties.
The ordinary declaration continues to reject unmeasured exceedances.

Use the same single-threshold equations above on every possible ordering.
Let N be all covered years, M the number of measured peaks above the threshold
(including gauged peaks), and U the number of additional exceedances known
only by count. The empirical threshold exceedance fraction is p = (M+U)/N.
A measured exceedance with descending measured rank r can have any integer
rank j from r to r+U. For each such j the position is p(j-0.4)/(M+U+0.2).
These marginal ranges share the same unknown events. Their endpoints cannot
in general be chosen independently. For the B measured gauged peaks below
the threshold use p + (1-p)(r-0.4)/(B+0.2) with ranks within that stratum.
Counted non-exceedances contribute to N only.

For a worked example, copy `classified-exposure.json` and change the historical
group to one year at or below and one above. Add the method to its plotting
object and update the source SHA-256 in a copy of `classified-exposure-settings.json`.
Run `ffa fit --ams counts.json --settings settings.json --frequency-report --output ranges`
using those filenames. The 10 years give p = 3/10. The two measured high
peaks have possible AEPs of 9/160 to 3/20 and 3/20 to 39/160. Horizontal
bars show these ranges. Read the exact fractions and SVG endpoints in
`historical-rank-bounds.csv`. Only determined observations appear as individual
markers in `frequency-coordinates.csv` and `exposure-positions.csv`.
No probability distribution over ranks is assumed.

### Count rank bounds at several historical thresholds

Use the same `historical_count_rank_bounds` method with the multiple-threshold
plotting fields `monitored_period_ids` and `gauged_years`. Each monitored period
or counted historical group must account for all of its years. Every count-only
exceedance must come from surveillance at the highest declared threshold. The
highest band must contain at least one measured peak. Gauged years must be exact,
positive and disjoint from historical exposure. Measured values at any threshold,
undated measurements, annual censoring, and shared rating remain outside this plot.

If the highest threshold is T, all N declared years are eligible there. The
M measured peaks above T and U count-only exceedances give the exact first
threshold AEP `(M+U)/N`. Each count-only exceedance is strictly above T and can
occupy any position in the highest band relative to the measured peaks. For a
measured rank r in that band, all ranks from r through r+U are attainable. Apply
the single-threshold rank formula above with the top band's mass and total count.
The resulting endpoints are marginal and share the same unknown events.

Below T, the counted years are outside the eligible set because their detection
threshold is higher than the threshold being evaluated. The lower conditional
denominators and band counts are determined by their own coverage and the dated
peaks. The initial AEP from the highest band carries into the usual recursion.
Counting a flood only above a lower threshold would leave its band unresolved
and could change higher band counts and lower denominators. The plot refuses
that case and any empty conditional risk set. For an admissible numerical fit
with lower-threshold counts, set `plotting` to `null` and omit `--frequency-report`.

To replay the count example, copy `classified-multiple-thresholds.json` to
`count-bands.json` and `classified-multiple-thresholds-settings.json` to
`count-bands-settings.json` in the exported examples directory. In `count-bands.json`,
set `count_at_or_below` to 2 and `count_above` to 1 for the `high` historical
period. Change only the plotting method to `historical_count_rank_bounds` and
retain both year and period lists. Compute the updated source digest and set
`source_sha256` in the settings copy before running the fit.

```console
python -c "from hashlib import sha256; from pathlib import Path; print(sha256(Path('count-bands.json').read_bytes()).hexdigest())"
ffa fit --ams count-bands.json --settings count-bands-settings.json --output count-bands-report --frequency-report
```

The top threshold AEP is 4/10. The 30, 25 and 22 m3/s peaks have ranges
2/35 to 16/105, 16/105 to 26/105 and 26/105 to 12/35, respectively. At 10
m3/s the denominator is still 4 and two measured floods occupy the intervening
band. The cumulative AEP is 7/10. The 15, 12 and 5 m3/s peaks have determined
AEPs 53/110, 34/55 and 17/20. The HTML risk table lists measured exceedance
years and anonymous counts in separate columns. `historical-rank-bounds.csv`
records the uncertain band's label, ranks, exact AEP endpoints and SVG coordinates.
The exact markers remain in `exposure-positions.csv` and `frequency-coordinates.csv`.
These empirical ranges reflect only the unknown ordering of the counted floods.
The likelihood and the fit's posterior limits use the original source evidence.
The threshold recursion follows [Bulletin 17C, Appendix 5](https://pubs.usgs.gov/tm/04/b05/tm4b5.pdf#page=91).
