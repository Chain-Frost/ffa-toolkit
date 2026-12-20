# Optional external evidence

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
