# WP04 reliability execution details

Supplements the frozen protocol, without changing its cells, seeds, estimands or acceptance.
Stages A/B reference and fitter checks were already executed; the following decisions
apply only to the not-yet-executed remaining work.

- For Stage C, execute both explicit cutoffs and calibration streams on the first 100
  Stage A records per cell. Use the accepted installed audit helpers, retain all
  case directories, and perform independent score replays for indices 0,1,2.
- Stage D can run both installed B=48 and B=200 on the predeclared paired subset to
  verify the actual gate and exact ordered prefix. This uses at most 17,600 executed
  refits, of which 1,920 are intentional prefix replays (15,680 unique refits).
  Do not extend any subset following observed results. If using one B=200 run instead,
  retain successful quantile vectors and independently verify the B=48 gate against
  an actual installed representative control. Audit exact point and ledger prefixes.
- Profiling: Stage A first record n=20/60, k=-0.6, seed 2026123100/cutoff 1.96
  was measured on the reconstructed exact core; for the remaining installed
  B=24/48 profile use these same two new records, bootstrap seed 2026124200+n,
  confidence 0.8, zero failure tolerance, endpoint tolerance 1 m3/s. Profile B=24
  and B=48 separately, retain refusals, compare unprofiled and profiled report identity.
  These are workload timings only, not additions to Stage D coverage.
- Post-#83 point profiling identified `_simulate_pairs` as the dominant hot path.
  Explore in-place binary64 ufunc evaluation preserving operation order, PCG64
  uniform stream, sort, gap-weight multiplication, covariance and precision policy.
  Test the eight Stage B (n,k,H,seed) streams, 20 batches of 10,000, three alternating
  paired timing repeats per case after a warm-up. Compare every paired simulated
  ratio bit-for-bit and keep all timing samples. This is a development-only probe;
  any discrepancy disqualifies the candidate. A production change requires measured
  useful whole-workflow gain, cross-runtime confirmation and independent review.
  Do not change the algorithm, seed schedule, cutoff, failure or precision policy.
- These records and scripts are public original synthetic research; keep generated
  records and verbose run artifacts outside the repository, not in the distribution.
