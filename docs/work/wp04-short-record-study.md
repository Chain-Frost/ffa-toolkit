# Selected-H reliability for 25-year records

## Prospective design

Refs [#2](https://github.com/Chain-Frost/ffa-toolkit/issues/2). This is a new
opt-in study of the accepted workflow at source `40ae349a993b03f27f70830f88b371f769f5faaf`.
It complements the [earlier study](../wp04-operational-evidence.md) without
pooling its observations or changing calibration or publication policy.
See the [selection specification](../wp04-optimized-h-specification.md)
and [bootstrap definition](../wp04-bootstrap-evidence.md).

- Two independent cells, 96 records each, 25 complete annual maxima.
  Generate from ARR GEV location 20 and scale 1 m³/s at k = 0 (control)
  and +0.3 (short-record positive-shape stress), respectively. Use
  `synthetic_record` in `scripts.wp04_operational_reference`, one Python
  MT19937 stream per cell seeded 2026122000 + cell (zero based).
  Consume in order, no replacements or adaptive enlargement. Use calendar
  years from 1951 and F = 0.9 (10% AEP).
- Pair two calibration bases 7 and 2026122100 on every record using the
  in-process CLI. The first base matches the earlier coverage pilot.
  Use unchanged 20 × 10,000 PCG64 records per candidate at base + H,
  fitted-domain and numerical checks, 2% variance half-width, cutoff 1.96
  and lowest passing H only after all five decisions resolve. Check each
  admitted report against the existing independent rank-weight, population
  ratio and decision checks at their existing tolerances. A fully evaluated
  no-pass is admitted for diagnostics but supplies no point fit.
- On exactly indices 0–15 of each cell include bootstrap settings for the
  first calibration base, irrespective of eligibility. This subset caps cost
  at 1,536 attempted refits. Use MT19937 seed 2026123000 + 100 × cell + index,
  48 replicates, 80% central type-7 interval, zero failures allowed and
  endpoint Monte Carlo tolerance 1 m³/s. Re-select H on every refit using
  the unchanged calibration streams. Keep every attempted row and reason.
  No bootstrap runs on unselected fits. Audit the production exit code, rows,
  failure gate and published endpoint precision. Keep all refusals and
  distinguish audit errors from mathematical refusals.
- Per cell and base report eligibility, refusal over all inputs and conditional
  on eligibility, individual H rejection and selected H (including none)
  conditional on admission. Report paired admission disagreement over all
  records and selection disagreement only on joint admissions. Use the
  [existing screens](../wp04-operational-qualification-protocol.md) for
  refusal (10%) and stability (zero observed disagreements with 95% upper
  bound at most 5%). With 96 observations the latter needs at least 73
  joint admissions. At 25% observed refusal the Wilson lower bound exceeds
  10%. These are descriptive screens, not a power guarantee.
- Separately report publication over all 16 planned cases and over selected
  fits. Compare inclusive interval endpoints with the independent generating
  quantile. Report coverage conditional on publication and covering publications
  over all 16, including refusals in the latter denominator. No interval
  means no coverage observation. Use marginal 95% Wilson intervals, undefined
  at zero denominator. Report bootstrap failures per originating record.
  Never pool correlated seeds, H indicators or draws from different fitted
  laws as independent observations. Even 16/16 has a lower bound below 81%,
  so this is an availability pilot, not nominal coverage qualification.
- Run sequentially with one numerical thread. Save original synthetic inputs,
  settings, outputs, timings and errors outside the checkout. The source CLI
  run is neither an installed benchmark nor native Flike qualification.

## Reproduction and audit

From an environment with the repository's development dependencies, set
`OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`,
`BLIS_NUM_THREADS` and `NUMEXPR_NUM_THREADS` to 1 before starting Python.
For a source run put the checkout's `src` directory first on `PYTHONPATH`.
Use a new directory outside the checkout. The second command rechecks a
complete directory without refitting bootstrap records.

```console
python -m scripts.wp04_short_records EXTERNAL_DIRECTORY
python -m scripts.wp04_short_records EXTERNAL_DIRECTORY --audit-only
```

The first command runs 384 sequential in-process CLI calls, including 32
bootstrap requests. Keep this simulation out of routine CI. The JSON summary
includes counts, marginal Wilson intervals, successful refit selections by H
and failure classifications by outer record. Original reports retain ordered
attempts. Empty coverage denominators have null estimates and limits.
The analysis regenerates each expected input, verifies settings and report
hashes, and checks the full interval status and ledger before checking the
point fit separately. An unknown CLI refusal or missing case invalidates the
audit. The independent point scorer checks reported calibration covariance
and precision, not a second Monte Carlo stream at the same fitted shape.

## Measured results

The design was committed locally before simulation and is recorded in
the [integration series](https://github.com/Chain-Frost/ffa-toolkit/commit/de14520a444ea73fbe7f049b30312898af218256). The first invocation used an output path containing a
parent traversal. All 384 calls stopped in CLI argument validation before
fitting. Resolving the path and using a fresh directory allowed the original
design to run unchanged. Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3
were used with one numerical thread on a shared machine.

### Domain checks

The fitted-shape gate alone refused 3/96 Gumbel samples (3.1%, marginal
95% Wilson interval 1.1–8.8%) and 28/96 positive-shape samples (29.2%,
21.0–38.9%). All violations were above +0.6. The second cell exceeds the
10% screening threshold before any calibration uncertainty enters the
decision. The generating shape is not a guarantee of fitted eligibility.

### Bootstrap availability and coverage

All 32 prespecified bootstrap requests are accounted for. Each row below
gives the count and marginal 95% Wilson limits in percent.

| Quantity | Gumbel | ARR k = +0.3 |
| --- | --- | --- |
| Publication over all records | 1/16 [1.1, 28.3] | 0/16 [0, 19.4] |
| Publication given a selected fit | 1/15 [1.2, 29.8] | 0/12 [0, 24.2] |
| Coverage given publication | 1/1 [20.7, 100] | 0/0 undefined |
| Covering publication over all records | 1/16 [1.1, 28.3] | 0/16 [0, 19.4] |

The single interval, Gumbel record index 8, was [21.487, 22.434] m³/s
and contained the generating quantile 22.250 m³/s. One observation cannot
establish 80% conditional coverage. For the positive-shape law there was
no published interval to compare with its generating quantile 21.636 m³/s.

One Gumbel and four positive-shape records failed outer domain checks.
All 26 remaining refusals occurred at the zero-failure gate, before
endpoint precision assessment. Failed refits per 48 attempts in index
order follow, with a dash for records without a selected fit.

- Gumbel had 4, 3, 3, –, 1, 10, 2, 5, 0, 7, 2, 5, 1, 13, 1, 3.
- Positive shape had –, 7, 12, 7, –, 10, 23, 28, 19, 14, 14, 9, 22, –, 29, –.

Across the 720 Gumbel attempts, 52 failed fitted-domain checks and 8 had
unresolved cutoff decisions. The 660 successes selected H = 0 through 4
in counts 637, 18, 5, 0, 0. Of 576 positive-shape attempts, 187 failed
domain checks and 7 had unresolved cutoffs. The 382 successes selected H
in counts 365, 14, 3, 0, 0. These totals reconcile ledgers across different
fitted laws. Use the per-record Wilson limits in the JSON for failure rates.
The results identify limited availability at this record length under the
declared policy. They do not justify relaxing the gates.
