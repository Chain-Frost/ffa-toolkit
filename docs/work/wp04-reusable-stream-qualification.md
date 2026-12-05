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

## Frozen historical validation (1 December 2026)

The original cross-runtime plan below is retained as historical context, not a current test requirement.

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

## FFA3-G current acceptance (3 December 2026)

Synchronized against main `1d09ee1c74463064c0333fd5f21ebaa5035ee290` (FFA2 cleanup and #151).
The reviewed cache module and focused regression tests retain their original Git blobs.
Only the two original deterministic workflow wiring changes are reapplied to the current
report and discharge-advisory implementation. No shared smoke, report, registry or CI changes.

[Independent review](https://github.com/Chain-Frost/ffa-toolkit/pull/109#pullrequestreview-6130167776)
accepted bounded statistical equivalence at `b0dc8b4ea89826c6a5226f3807e65bf098db4c92`.
[Historical paired receipt](https://github.com/Chain-Frost/ffa-toolkit/pull/109#issuecomment-7296213878)
records Windows 3.14 B=24 median 53.665 to 25.414 seconds (2.116x median paired speedup),
peak RSS 121,212,928 to 517,636,096 bytes and identical reports, statuses and ordered attempts.
Ubuntu 3.11 evidence and the B=4/48 prefix/refusal controls remain historical only. Neither
establishes current Windows 3.11 acceptance or broader coverage. Never merge #110's
validation-only workflow or restart #99; #105 remains research.

The current Windows CPython 3.11-only policy supersedes the original platform requirements.
Compare clean installed wheels of the pinned uncached main above and the synchronized
candidate for the same regular n=50, B=24 workload, using three alternating fresh-process
pairs, identical input/settings bytes, one worker and five thread variables set to 1.
Preserve the historical controls and gates, but do not repeat the B=4/48 performance campaign.
Run focused stream identity/resource/fallback and installed point/no-pass/domain/selected-H/reporting
checks. Record each runtime, peak working set, exact revision/tree/wheel hashes, dependency versions,
CPU/OS/thread settings, exit and interval statuses, ordered attempts and substantive output differences.
Exclude only explicitly identified non-substantive path metadata, if any. Report construction and
warm timing only when separately measured. The 1.5x median paired speedup target and resident-cache
bound remain unchanged (400 MB data at n=50, 480 MB at n=60 before scratch).
If interval delivery fails, report the refusal rather than a successful speedup. If speed or memory
is unacceptable, record a disposition; do not relax the scientific criteria or expand the campaign.

Use the existing #109 Windows routine quality gate (all enabled cases; seed 87 comparators),
Ruff/format/strict Pyright, diff check, build/distribution and clean installed smoke within the
15-minute job limit. Retain exact historical review scope and obtain current-head review. Record
new results in #109/#2; no validation-only PR, native-equivalence claim, merge or publication.
Current performance and installed acceptance are pending; FFA3-A owns actual merge sequencing.
