# Optional external evidence

Start with [reference admission](external-reference-audit.md) to determine what may be used
and stored. This page covers running comparisons and interpreting their results.
The [evidence index](validation/README.md) separates synthetic comparators from
published benchmarks and native qualification.

Ordinary public tests run without external private files or credentials. Owner-authorized sanitized
scenarios are committed for parser and report-internal mathematical tests, with their limits recorded
in the fixture manifest. They are not native qualification evidence.

For private/native qualification, prepare a separate workspace outside checkout with `docs/`,
`qualification/` and `reference/legacy-candidates/` matching the public gate schemas. Supply a complete
method register, matrix, evidence ledger and candidate manifest there. From an installed development
environment run:

```powershell
python scripts/qualification_gate.py --root EXTERNAL_WORKSPACE --validate-only
python scripts/qualification_gate.py --root EXTERNAL_WORKSPACE --report EXTERNAL_WORKSPACE/readiness.md
```

The first checks ledger integrity; the second also requires all native release gates. A missing native
proof blocks qualification. Never commit the external workspace or its report. `local-evidence/`,
`private-evidence/` and `native-runs/` are ignored safeguards, not permission to publish their contents.
Use external paths by default. The public pending matrix deliberately cannot pass native qualification.

The read-only pyflood2022 comparators accept an external directory of pinned upstream files:

```powershell
python scripts/audit_pyflood2022.py EXTERNAL_INPUT_DIRECTORY
python -m scripts.validate_pyflood2022_fits EXTERNAL_INPUT_DIRECTORY
```

They verify source identities and compare independently specified mathematics. The manually dispatched
external audit downloads temporary inputs outside checkout, then removes them; raw archives, records
and datasets are not committed or uploaded. This optional comparison is separate from public routine CI
and does not establish Flike compatibility or redistribution rights.

## Independent fixed-parameter LP3 frequency curve

[Issue #13](https://github.com/Chain-Frost/ffa-toolkit/issues/13) also tracks a
standalone check of published design flows. Use the US Interagency Advisory
Committee on Water Data, [Bulletin 17B](https://pubs.usgs.gov/unnumbered/70275162/report.pdf),
September 1981 with March 1982 corrections, Appendix 12, Example 1, Steps 2–4,
printed pages 12-7 to 12-10. The cohort is **every row of Table 12-3** in
printed order. Exclude confidence limits and the expected-probability adjustment.
The example supplies fixed log-Pearson III parameters. This tests the distribution
kernel independently of any fitting method. It does not validate skew estimation,
annual data handling, a Bayesian posterior, native software or pyflood2022.

### Reproduction

Keep the source and transcription outside the checkout. Transcribe the nine
rows into headerless ASCII CSV. Use plain decimal notation, no spaces, leading
zeros before decimal points, minus signs for negatives and no plus signs.
Write P as an AEP fraction with three decimal places, K with five, log10 Q
with four and Q as integer cubic feet per second. End every line with LF or
CRLF. The SHA-256 after CRLF to LF normalization must be
`17355a4d1d96423ea4bdb3f82e5a60b93c0f5ea20db8e4f568d75516401ca92c`.
This pins the transcription, not the PDF. Independent transcription review
remains a separate check. From the checkout with Toolkit installed run

```console
python -m scripts.compare_bulletin17b EXTERNAL_TABLE.csv
```

The command emits row and execution error totals plus **mismatch counts** by
column. Exit 2 means input verification failed. Exit 1 means a primary mismatch
or execution error. Exit 0 requires every primary check to pass. The two
source-only diagnostics never override those checks. Routine tests use only
synthetic controls. No source data, outputs or executables are distributed.

### Comparison contract

Take the displayed Step 4 settings as fixed. The mean and SD of log10 flow
relative to 1 cfs are 3.3684 and 0.2456, with skew +0.7 after the source's
rounding. Supply the natural logarithm of that SD to Toolkit's base-10
coordinates. Evaluate Q using the inverse survival function at P, then
recover K as (log10 Q − mean) / SD.

- Allow half a printed unit for K, 0.000005. For log10 Q use 0.00005
  plus SD times the K allowance, denoted by d.
- The source rounds Q to three significant digits. With h equal to half
  a unit in its last significant place, compare to the interval from
  (Q − h) × 10^(-d) to (Q + h) × 10^d to allow for intermediate rounding.
  For the reverse check the survival probabilities at the upper and lower
  endpoints must bracket P. These are source resolution checks, not
  confidence limits or independent observations of flood risk.

### Read-only receipt

On Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3, the wheel built from
`e825a6608d989c0549a1e400fcccac3829e44960` gave the following results.

| Check | Within tolerance | Mismatches |
| --- | ---: | ---: |
| Frequency factor | 9 | 0 |
| Design discharge | 9 | 0 |
| AEP bracket | 9 | 0 |
| Log10 discharge | 5 | 4 |

No execution errors. The command returns **1**. To diagnose the discrepancy
without Toolkit, recompute log10 Q directly using the printed K values.
The displayed mean and SD reproduce the same four discrepancies
(`source_display_log`). Keeping additional digits from Step 2 using
80.84043 / 24 and sqrt(1.38750 / 23) reconciles all nine printed logarithms
(`source_sums_log`). These follow-up diagnostics suggest intermediate
rounding explains the difference. They do not establish the historical
calculation precision or change the primary criteria. No production defect
has been demonstrated. The separate [published posterior admission](work/issue13-published-posterior-admission.md)
remains unresolved.

## Published GEV fits from annual peaks

[Issue #13](https://github.com/Chain-Frost/ffa-toolkit/issues/13) now includes
four read-only fits to published series. On the Linux Python 3.11.18 wheel
built from `e371a847d15eb81e0ce88b2ce25c0827e0d059ef` with NumPy 2.4.6
and SciPy 1.16.3, all **44 independent mathematical checks** passed.
Only **6 of 18 printed values** matched literally. Keep the two comparisons
separate. Shape approximations explain the UK and Styx results. The
[Albert input sensitivity and posterior evidence screen](work/ffa-f3.md)
identify remaining source questions.

| Published source and direct fit | Printed cells within half a final unit | Independent checks passed |
| --- | ---: | ---: |
| Styx, H=0, 47 peaks | 3/6 | 11/11 |
| Albert, H=0, 50 peaks | 1/1 | 11/11 |
| Albert, H=4, same peaks | 2/5 | 11/11 |
| NRFA 55002, H=0, 40 peaks | 0/6 | 11/11 |

Each fit used a fresh installed `ffa fit` process, all observations as
equally weighted exact annual maxima in m³/s and synthetic year labels
solely to pass the series to the stationary estimator. There were no
execution errors, refusals, observations at endpoints or outside support.
No native builds, H selection, uncertainty limits, posterior results, or
redistribution rights are qualified by these results.

### Replay outside routine CI

Keep the two headerless ASCII files outside the checkout. Use comma
separators, no spaces, and a newline after every row. SHA-256 identities
cover the supplied input and comparison cells after CRLF to LF conversion.
These identities cover only the transcriptions. Use a clean environment
with the wheel installed. From the repository root run

```console
python -m scripts.compare_published_gev EXTERNAL_ARR.csv
python -m scripts.compare_published_gev --ukfe EXTERNAL_UKFE.csv
```

Both commands returned **1** for the literal discrepancies below. Exit 1
also covers independent mismatches, refusals, support flags and execution
errors. Exit 2 means the invocation or input identity failed. Only a
complete pass returns 0. Reports and prepared data are temporary. Public
tests use synthetic controls. No third-party scripts are needed.

For every series the comparator uses the existing independent
[WP04 reference](../scripts/wp04_operational_reference.py) to compute
three unbiased moments from signed rank weights, expand population order
statistics into expected maxima and solve the third-to-second ratio
with SciPy bisection on the bracket [−0.8, 0.8]. It derives location and
scale from the first two moments and evaluates the quantile formula
at AEP 10%, 2%, 1/75, 1% and 0.2%. This checks three moments, three
parameters and five point flows per fit. The numerical allowance of
0.00001 in each coordinate is 50 times smaller than the half-unit for
ARR's three-decimal estimates and corresponds to 0.01 litre
per second on discharge. Printed comparisons have their own half-unit
thresholds, including the finer precision of the UK shape.

### Australian Rainfall and Runoff

Use [ARR 2019 Book 3 v4.2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf),
§§2.6.4, 2.8.7, 2.8.9 and 2.8.10. Compare the raw third moment
and use ARR shape k = −EVT ξ. The H=4 comparison conditions
on the shift reported in Figure 3.2.52. Transcribe five rows preserving
printed digits and reading tables across each row, top to bottom.

1. All 47 Styx River annual peaks on printed pages 93–94, excluding page numbers.
2. Table 3.2.13, the three sample moments followed by location, scale and shape, each to three decimals.
3. All 50 Albert River annual peaks on page 88, retaining the tie and the out-of-order entry.
4. Page 97, the H=0 and H=4 shape estimates in that order, each to two decimals.
5. Table 3.2.14, the four integer LH point estimates in printed row order. Leave the separate censored Bayesian column out.

The normalized SHA-256 is
`d0124fbed468f79330c5098a954914e488cc6d8ba8a0828bdeb7bf88b647b7b6`.

**Styx.** The three moments agree, while all three printed parameters
differ. Exact ratio inversion gives k ≈ −0.215935. Varying the displayed
second and third moments by half a final unit in opposite directions
gives endpoint solutions −0.215942 and −0.215922. The quadratic formula
below gives about −0.216778 from the actual series. Neither explains the
printed shape. The cubic in ARR equation 3.2.73 and Table 3.2.5
does explain all three printed parameters. The comparator reports
this separately under `cubic_diagnostic_mismatches` without changing the
point estimator or the pass criteria.

**Albert.** Both shapes and the 10% LH flow agree. The 2% LH estimate
printed in the table falls below the 10% estimate and its own lower
limit. The 1% and 0.2% fits exceed the printed estimates by about 0.75
and 1.19 m³/s respectively. A separate input check counts 22 peaks at or
below the example's censor threshold, whereas the instructions count 23.
As a sensitivity check, for each of the first three H=4 sample moments
sum the absolute rank weights times half the last displayed unit of each
ordered peak. Refit at all eight corners of the resulting moment box.
The 1% and 0.2% results moved less than 0.04 m³/s each in these trials.
These trials diagnose sensitivity without bounding it. No observations or published
targets were repaired. The ARR cubic also misses the same three LH flows
on the pinned series. A [transposition sensitivity check](work/ffa-f3.md)
accounts for two of these differences but cannot establish original inputs.

### UK Flood Estimation

Acknowledgement: Data from the UK National River Flow Archive
(Peak Flow Dataset version 15). Observe [NRFA terms](https://nrfa.ceh.ac.uk/help/costs-terms-and-conditions).
Use Anthony Hammond's [UKFE 2.15.1](https://github.com/cran/UKFE/tree/48f2efcd67ae4ac91d8e354eab403fb6d467e650)
and its [FEH statistical analysis example](https://cran.r-project.org/web/packages/UKFE/vignettes/FEH-statistical-analysis.html).
Use the pinned `inst/doc/FEH-statistical-analysis.html` for the displayed
values if the web version changes. Prepare two rows.

1. Read only the static `data/AMPF.rda` (SHA-256
   `2a89e62c92aafe7457552a5859c59a456b3b1d58e6cfe9ec3fbb976faee1ca13`).
   Select the entire `AMPF` table where `id == 55002`, keeping `Flow`
   in original order. Use plain decimals without trailing fractional zeros.
   The 40 records cover consecutive October–September water years.
   This replay used pyreadr 0.5.9 in an isolated data preparation environment.
2. In order, enter the three displayed GEV parameters (location, scale,
   shape), 75-year direct estimate, 100-year direct estimate and return
   period of the sample maximum, using 3, 4, 7, 4, 4 and 5 decimals.
   Exclude the separately scaled QMED growth curve.

The normalized SHA-256 is
`719682be0bb4dd84a0caf5e3a2b5e862bd93a22741aa5b973f52b5e0c9e51a27`.

The CLI solves the population L-skew equation. Its 75- and 100-year
flows exceed the published results by about 0.166 and 0.195 m³/s
respectively (both below 0.03%). The inverse period uses the Toolkit
GEV survival probability at the largest observed flow and the reported
fit. For a separate diagnostic take z = 2/(3 + L3/L2) − ln(2)/ln(3)
and use the [Hosking approximation, USGS equation 18](https://pubs.usgs.gov/wri/wri98-4044/pdf/98-4044.pdf),
k = 7.8590z + 2.9554z². Recompute scale and location from the first
two moments and use the Toolkit GEV kernel with ξ = −k. This reproduces
**all six** printed results at their original resolution. It does not
alter the production estimator or turn any literal mismatch into a pass.
