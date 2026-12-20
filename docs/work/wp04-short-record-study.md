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
