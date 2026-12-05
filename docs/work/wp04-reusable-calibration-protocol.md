# WP04 reusable calibration — prospective research

Status: frozen before new execution; no change to production or statistical policy.
Base `163ca0604cb1473a5cda13c41b93cb4e52712ab4`. Refs #2, #1, #81, #99. Preserve #99 unchanged at the
owner-stopped evidence head `1dd2b08eed80349ebd17eeb9eba170e0c9242210`.
Do not resume its Stage D or canceled profiling. New work is a small calibration
method investigation, not another operational coverage study.

## A. Exact-stream reusable variates

Wang (1998) equations (3)–(4), the accepted fitted-GEV selection and direct
simulation specification in wp04-optimized-h-specification.md remain the target.
For the current clipped uniform U and r=log(-log(max(U,2^-53))), the ARR
quantile q(k,r)=-expm1(k*r)/k (q(0,r)=-r) is decreasing in r for every real k
(derivative -exp(k*r)). Therefore descending sorted r is invariant to fitted
shape for a fixed n, candidate seed, NumPy implementation and RNG/batch layout.
Cache that array once per candidate, not the peaks, ratios or fitted covariance.
Maintain the original PCG64 seed (base + H), 20 ordered batches of 10,000 records,
binary64 operations, rank weights and regression/precision calculation. Do
not share random streams across H or alter their coupling to bootstrap refits.

Test cases (n,H): (20,4), (40,2), (60,0), (60,4). Two streams per case with
seed 2026125100 + 10*case_index + stream_index. In each stream evaluate the fixed
shape sequence -0.8,-0.6,-0.3,-1e-12,0,1e-12,0.3,0.45,0.6 (72 paired
calibrations). Test once in alternating baseline/candidate order by shape index.
Compare *every* paired ratio bit-for-bit, including signed zero; compare
covariance components, bounds, half-width, admission and message using the
same calculation. Include cache construction separately in timings, as well as
cold amortization over the nine evaluations. Retain all failures. Run with
one BLAS thread, one worker; no repeated timing until the first probe is read.
A real-monotonicity proof does not prove floating-point ufunc monotonicity
or permutation invariance across SIMD paths. Verify nondecreasing transformed
peaks; if unsorted, use original baseline for the affected evaluation and
count fallback. Any observed bit discrepancy disqualifies exact production
adoption on the tested runtime. Cross-runtime and installed identity required
before proposing code changes.

Memory: one cached array of 200,000*n binary64 numbers costs 1.6*n MB;
all five at n=60 cost 480 MB (about 458 MiB), excluding scratch arrays.
No process-global cache, unbounded memoization, new dependency, seed change or
hidden persistent file. Evaluate scope-limited alternatives before implementation.

## B. Empirical finite-stream variance surface feasibility

Two cells only, (20,4), (60,4). Use the first Stage A seed for each as training
stream, and its second seed as independent audit stream. Training nodes k =
-0.8,-0.7,...,+0.6 (15 values; construct by integer division by 10).
Held-out midpoints k=-0.75,-0.65,...,+0.55 (14 values; integer odd numerator
divided by 20). All 200,000 draws per calibration with fixed stream and rank
convention; use Stage A's exact reusable route only if the corresponding
identity checks pass; otherwise use baseline. At every node and midpoint retain
raw pooled variance, batch variances, lower/upper, relative half-width and
production precision disposition, including refused nodes. No omission or
imputation of refusals.

Compare piecewise linear interpolation of log pooled variance and log lower/upper
bounds and shape-preserving cubic (SciPy PCHIP) of the same three logarithms
where all values are positive finite. Construct solely from nodes. At all
midpoints evaluate the exact training-stream calculation and a separate
audit-stream calculation. Report maximum absolute relative errors of V,L,U
individually; report precision status mismatches using reconstructed bracket
and same 2% criterion. The original bracket is symmetric, so use the maximum
of both distances if interpolated bounds are asymmetric. Compare independent
stream variation separately; this is calibration MC error, not interpolation
error. Do not tune the grid after seeing results. Research targets only:
<0.1% maximum same-stream point and bound error, zero precision mismatches.
Even meeting them cannot certify cutoff decisions or numerical accuracy
between tested points, or justify changing the seed-dependent production
report. Independently bounded interpolation/interval enclosure and its
interaction with the existing MC criterion are a separate mathematical task.
No publication of vendor coefficients or adoption of a surface.

## C. Policy and subsequent qualification

Derive the distinction between seed-specific finite-stream acceleration and
estimation of the underlying Wang projection variance. Study the practicality
of certifying shape-interval bounds on the sample ratio/covariance calculation,
not a blanket error assertion inferred from held-out nodes. Include the
additional uncertainty budget and the report semantics for z and variance.
No widening fitted envelope, altered cutoff, reduced draws, retries, positive
failure allowance or conditional-to-unconditional coverage claim. A new
statistical policy requires a separately reviewed derivation and owner approval.

Deliver compact results and reproducible research source, retain raw data
externally with provenance. Profile and report actual runtime and memory,
distinguishing shared-container research from installed acceptance.
Only Python 3.11 requested for #99 closeout; a new production change needs
applicable project quality/build/installed gates and independent review.
No merge, release or native qualification. Keep #2 open.
