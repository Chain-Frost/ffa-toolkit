# WP04 exact-stream bootstrap acceleration — prospective qualification

Base `163ca0604cb1473a5cda13c41b93cb4e52712ab4`. Research #105 head `943dd00797c80ce5ceea134a3a4012e799dedbce`.
Preserve stopped #99 at `1dd2b08eed80349ebd17eeb9eba170e0c9242210`.
No coverage restart, variance surface, new estimator, statistical policy or settings change.

Use an internal lazy per-workflow cache only for repeated selected-H bootstrap
refits. Keep the outer point selection and direct public internal calibration
path unchanged. Bind the cache to n and the five existing PCG64 seeds base+H;
retain the 20 original 10,000-record batches, binary64 reduced variates sorted
descending per record, immutable after construction. Bound resident cache data
to 5*20*10000*n*8 bytes (480,000,000 at n=60). No global cache, persistent
storage, changed RNG, or shape memoization. Fall back to direct simulation for
mismatched stream identity, allocation failure, or a potentially ambiguous
sorted transform (signed zero or nonmonotone order). Preserve the same moment
calculation and all original covariance and precision gates. Release the
cache when the workflow ends. One-refit workflows need no cache.

## Frozen validation

- Raw exact ratio bit patterns and complete calibration outcomes for n=20/H4
  and n=60/H0, seeds 2026125100 and 2026125120 respectively, shapes -0.8,
  -1e-12, 0, +1e-12, +0.6. Two historical variance refusal controls n=20,
  H=4,k=-0.8, seeds 2026122100/01. Compare full 200,000-draw budgets; preserve
  exact messages and no loss of draws. Test cache identity/bounds/read-only
  state, reuse and allocation-failure/direct-fallback paths. For inexpensive
  resource/fallback unit checks only, inject small arrays or reduced batch
  dimensions; never change a production scientific gate or reference.
- Paired full installed selected-H reports against an uncached path on the
  accepted regular n=50 synthetic example (calibration seed 7, bootstrap
  seed 42, F=.9, cutoff 1.96), B=4 (80%, zero failures, tolerance 1),
  B=24 (50%, max failure fraction .25, tolerance 2), B=48 (80%, zero
  failures, tolerance 1). Include point-only and no-pass (cutoff 1e-6)
  and an out-of-domain short record. Use exact identical input bytes and
  settings for each pair, compare all diagnostics, output values, failure
  messages, ordered attempts, exit status and full report bytes (same-runtime,
  only separately documented checkout/output path metadata may be excluded).
  Confirm ordered 4/24/48 attempt prefixes. Production covariance, variance
  brackets, z and endpoint tolerances are not relaxed. Existing smoke and
  all previous scientific tests remain unchanged.
- Measure three alternating fresh-process paired repetitions of B=24,
  plus one B=4/48 pair and point-only/no-pass/domain controls; one worker,
  five numerical library thread variables=1, pin exact source/wheel hashes,
  Python/NumPy/SciPy, OS/CPU and peak process RSS. Report median/range,
  cache construction versus warm refit timing where separately instrumented,
  and memory. Record every run, including failures. Practical review target:
  B=24 median speedup >=1.5x on measured platform and bounded memory
  consistent with design. An identical faster refusal is not interval success.
  No new acceptance guarantee for physical machine or all shapes.
- Python 3.11 primary quality/build/distribution/clean-wheel checks;
  coordinate Python 3.14 exact-stream and installed qualification before
  acceptance. Independent code/scientific review. No protected CI policy
  changes, release or merge. If runtime identity fails, do not adopt the
  sorted cache on that runtime without an independently verified correction.
