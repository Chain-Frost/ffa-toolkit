# WP04 reusable LH calibration — research evidence and disposition

**Bounded feasibility complete; no production or policy change.** Base
`163ca0604cb1473a5cda13c41b93cb4e52712ab4`. Preserve the owner-stopped #99 at
`1dd2b08eed80349ebd17eeb9eba170e0c9242210`; do not resume Stage D or its profiles.
Protocol frozen at `2751e5293c061dc9ace3d625dea4922ce17af679` before execution.
Refs #2, #1, #81, #99.

## Source, execution and custody

The exact current production modules were recovered from the owner-supplied
Stage A/B archive (SHA-256 35d3ecc68b087ef040c539d0c8043be6a6d91c384616747f98cbcb943cac2b47);
each Git blob matches authenticated current-main reads:
gev_lh.py a5656c5e568fb66ee3f36136de2a20c508631f61,
gev_lh_calibration.py 7f133d8a8756eaa0d821bef448113fc5af9c5c69,
gev_lh_diagnostics.py baf20b4345fef604e7dbbe94b42ebe06124257cd.
Direct git ls-remote failed DNS. The isolated exact modules were imported under
Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, shared Linux x86-64 AMD EPYC 9V74,
five exposed logical CPUs, 4 GiB cgroup memory, one worker and all five thread
limits set to 1 before interpreter startup. No full package, Windows, dedicated
machine or installed-wheel speedup claim.

Both original prospective stages completed exit 0 in 12.18 and 11.86 seconds
(process setup and all research comparisons included). Original executed
probe.py SHA-256 1ccfd5c2737e54fd4e61fbaeca06c563392e5edba38cbba0687fc4c03df605f2.
The typed reproduction driver at `f7c735c9101f9e5567d2a8faa7a9e77422e41a5d`,
blob 326b04fecba6c46a8f081cfa558a8e6eb6ece82e, passed Python compilation and
a separate focused replay of the first stream (nine paired calibrations) and
first surface cell (43 direct evaluations); all numerical summaries, hashes,
flags and interpolation outputs exactly identical, excluding timings.
Pinned Ruff/format/strict Pyright, Python 3.11/3.14, full suite, build and installed
validation have not run for the new research increment. No production modules changed.

Reproduce in an exact source checkout with installed project and one numerical
library thread per process. Each run requires a new external directory:
```sh
python scripts/wp04_reusable_calibration_probe.py --stage a --output /external/reuse-a
python scripts/wp04_reusable_calibration_probe.py --stage b --output /external/reuse-b
```

External owner archive wp04-reusable-calibration-evidence.zip, 72,361 bytes,
SHA-256 27337eac3e7d0fac6a492a78b8315c77976f3ab3ffada0649e39315d83e50d9f.
Manifest SHA-256 b486f405d3398c7414d8564b2a7c3e8b30ecaf4b210e3946b2d301b094b25f65.
All 19 payload hashes and ZIP CRCs verified after writing. Contains original
and typed scripts, all individual calibration summaries (including batch
variances and ratio-array hashes), original timing logs, analytic resource
diagnostic and refusal-control receipt. Original ratio arrays compared in
memory; RNG identity, exact modules and hashes allow regeneration. No
publication-derived coefficients or restricted data included in public Git.

## A. Sorted reduced-variate reuse: same estimator, same stream

For each candidate seed and fixed n, compute the 20 x 10,000 x n array of
r=log(-log(max(U,2^-53))) once, in descending r order within each record.
The real quantile q(k,r) is decreasing in r since its r derivative is
-exp(k*r), including the k=0 limit. Transform the cached values at each
actual fitted shape; check transformed order and fall back to original if
not sorted. Preserve gap weights, matrix product, ratio and production
covariance kernel. This real identity alone does not certify the
implementation's floating-point permutation invariance.

| n | H | Seed | Cache seconds | Baseline 9 calls, s | Warm 9 calls, s | Warm speedup | Including cache |
|---:|---:|---:|---:|---:|---:|---:|---:|
|20|4|2026125100|0.0484|0.6962|0.2496|2.789|2.336|
|20|4|2026125101|0.0425|0.4484|0.2233|2.008|1.687|
|40|2|2026125110|0.0674|0.8072|0.3539|2.281|1.916|
|40|2|2026125111|0.0643|0.8205|0.3662|2.240|1.905|
|60|0|2026125120|0.1012|1.0997|0.4891|2.248|1.863|
|60|0|2026125121|0.0889|1.0882|0.4751|2.291|1.930|
|60|4|2026125130|0.0907|1.0967|0.4790|2.289|1.925|
|60|4|2026125131|0.0937|1.1126|0.5078|2.191|1.850|

All 72 pairs (28.8 million ratio values) matched bit-for-bit including
signed zeros. All batch/pooled covariance values, half-widths, lower/upper
bounds and admission dispositions matched exactly. No sorted-order fallback,
precision or rank refusal in this new sample; aggregate warm speedup 2.280x.
These are single alternating timings per shape, not repeat medians or
whole-bootstrap measurements. Peak process RSS 270,112 KiB including both
comparison arrays and interpreter.

As a targeted post-hoc refusal regression, the two known #99 Stage B
n=20,k=-0.8,H=4 seeds 2026122100/01 were checked against the actual public
calibration call. Both direct and cached ratio arrays were bitwise equal;
both retained the original production precision refusal messages (2.099%,
2.095%). This is a targeted identity check, not a repeated operational cohort.

Memory is the main integration cost: 32/64/96 decimal MB for one cached n=20/40/60
stream, up to 480 MB for all five H at n=60, plus scratch; seven workers
would multiply that cache footprint. Do not use global unbounded caching.
For production, investigate a workflow-owned, bounded, immutable lazy cache
keyed by n, seed and batch layout; measure scratch/RSS and compare an optional
batch-major grouped refit execution that keeps only one H stream resident.
Grouping must preserve all originating/refit RNG sequences, first-failure
order, every report diagnostic and attempt order. Never reuse one H's seed
for another. Confirm identical installed point and bootstrap reports,
including domain, no-pass, cutoff, variance and endpoint refusals across
both Python endpoints. If memory or identity is unsuitable, retain direct
fallback; no silent change to precision or reporting.

## B. Empirical surface feasibility: different numerical route

15 nodes (k=-0.8:0.1:0.6) and 14 held-out midpoints per cell, unchanged
direct kernel at all points, second independent stream at every midpoint.
No precision refusals at any node or midpoint in either stream. Results
below are maximum absolute relative percentages; all 28 midpoint precision
dispositions matched for both interpolation methods.

| n,H | Method | Pooled V | Lower | Upper |
|---|---|---:|---:|---:|
|20,4|log linear|0.027084|0.026328|0.027811|
|20,4|log PCHIP|0.004040|0.003774|0.004304|
|20,4|independent stream difference|0.578655|0.650724|0.508905|
|60,4|log linear|0.045646|0.047335|0.044008|
|60,4|log PCHIP|0.001873|0.002183|0.001569|
|60,4|independent stream difference|1.140786|1.260295|1.023524|

This meets the frozen empirical <0.1% target on these cells only, with
no precision-status mismatch. The largest half-width in either surface
cell was 1.707%, so this is NOT a test of accuracy near the 2% gate or
cutoff boundaries. Independent stream differences estimate Monte Carlo
variability, not interpolation error. Neither result certifies between-node
behaviour, all n/H, or arbitrary seeds. A 15-node run-specific surface
could amortize after roughly 15 repeated calibrations if construction,
error admission and fallback overhead were negligible; no measured
whole-workflow surface speedup or approved method is claimed.

## C. Candidate analytic enclosure for finite-stream moments

For sorted r values within one record, a positive adjacent quantile gap
is d_i(k)=integral from r_(i+1) to r_i of exp(k*t) dt; this also holds at
k=0. Let w_j,i be the accepted exact signed LH gap weights (order j=2,3,4).
The scale weights w_2,i are nonnegative; zero scale weights also have
zero higher weights. Exact integer/Fraction enumeration for every
n=20..60, H=0..4 and rank i verified these properties (410 zero weights)
and the uniform bounds |w_3,i/w_2,i|<=7/3, |w_4,i/w_2,i|<=14/3 where
w_2,i>0. These are mathematical bounds for exact weights, not assertions
of bitwise agreement of every rounded weight.

Write dmu(t)=w_2,i dt on each gap, with c_j(t)=w_j,i/w_2,i there. The ratios
are exponential-tilt expectations:

    tau_j(k) = integral c_j(t) exp(k*t) dmu / integral exp(k*t) dmu

For complex z=x+iy, rotate the denominator by exp(-iy*m), with m the
midpoint of the record's r support and range R. Its real part is at least
cos(|y|R/2) times the positive real denominator at x. Thus the ratio is
analytic in |y|<pi/R and bounded by C_j / cos(|y|R/2), C_3=7/3, C_4=14/3.
The products tau_3^2, tau_3*tau_4 and tau_4^2 are analytic as well (ordinary
products, not complex conjugates), and the bound applies to their finite
ensemble means. Construct interpolants to the five primitive means
for each original batch and the pooled stream, not directly to a possibly
ill-conditioned Schur quotient or the absolute-value half-width.

For a real shape interval of half-width a, use a Bernstein ellipse of
imaginary semiaxis b<pi/R, rho=b/a+sqrt(1+(b/a)^2). By the Chebyshev
interpolation bound (Trefethen, Approximation Theory and Approximation
Practice, Theorem 8.2; [author-maintained explanation](https://github.com/chebfun/ATAP/blob/development/chap12.m)),
degree m gives error at most 4*M*rho^(-m)/(rho-1) for an analytic
primitive bounded by M on the ellipse. A common conservative M is
(14/(3*cos(b*R/2)))^2 for the second moments. This is an analytic
real-arithmetic bound, not a certificate for the current floating point
library or a proof of an exact Monte Carlo confidence interval.

The PCG64 binary64 uniform support and clipping imply an ideal
r range no larger than about 40.341. For the actual eight finite streams
the largest per-record range was 16.558–18.600. Post-hoc resource
calculation with target absolute primitive interpolation error 1e-9
and a finite search of b values gives degree 308 for the ideal global
uniform range on [-0.8,0.6], versus 124–140 for the observed stream ranges.
These are approximate sufficient degree estimates from the displayed
bound, NOT certified degrees computed with directed rounding. The
analytic assumptions and node evaluations need independent review.
The result explains why 15 empirically accurate nodes cannot
automatically be given a deterministic whole-domain certificate.

A more economical candidate partitions the already-fixed simulation
records by their invariant r range, interpolates primitive moments of
the bulk subset and evaluates all tail-subset records directly at
each queried shape. Recombine the exact original counts and batches;
no record deletion or alternate RNG. For illustration, the cap R=10
would require degree about 75 for the bulk bound at the same primitive
target. In the two first surface streams, 669/200,000 (0.3345%, n=20)
and 2,472/200,000 (1.236%, n=60) exceed this cap. This diagnostic was
post hoc, not a frozen validation of a hybrid algorithm. Investigate
certified interval arithmetic and actual amortization before choosing
a partition, degree or precision target.

To finish a defensible enclosure, propagate outward intervals for
the primitive means through sample covariance (B/(B-1)), require a
strictly positive lower skew variance, propagate the Schur complement,
and check the relative rank guard. Reconstruct the batch-mean precision
term and pooled-vs-batch absolute difference with interval arithmetic;
do not interpolate a half-width and label it certified. Account for
node evaluation error, finite-precision interpolation evaluation,
input/weight rounding and the mapping from ideal real arithmetic to
the existing numerical route. Reject unresolved bounds or evaluate
the exact direct route. The observed minimum skew variance in the two
surface cells was about 0.02029 and 0.00399, and minimum V about
0.00374 and 0.000520; division conditioning matters. No interval
certificate, global precision claim or production approximation was
implemented. The existing batch-t interval is approximate MC error
under independent batches, not a simultaneous confidence band over
all shapes; numerical interpolation error must remain distinct and
be added conservatively to any new explicitly defined uncertainty.

A certified surface may support a separately approved, explicitly
identified calibration route or conservative decision screening.
Existing installed reports expose actual variance, bounds and z, not
just H, so using approximate values in that report is not an exact
performance-only substitution even if a cutoff decision is identical.
A surface estimating population V with different streams would
also change the seed/report semantics. Preserve direct route,
explicit settings, scientific traceability and failure behaviour.

## D. Bootstrap policy (owner decision required before a change)

The #99 completed n=20 outer cell had no published intervals. Seed-dependent
admission differences were only seven pairs in Stage C and the all-five
fitted-domain gate dominated. A faster calibration or higher precision
budget cannot make out-of-envelope records eligible.

With a fixed fitted law, fixed calibration stream and independent
replicates, the successful-refit distribution is a conditional law.
Given the number of successes, the successful quantile draws are iid
from that law (without replacing failures). Allowing a positive failure
fraction, already explicit in the current settings, targets that conditional
law; estimate publication, coverage given publication, and joint covering
publication separately. A failure allowance needs scientific justification,
not tuning to the completed zero-publication outcomes. An analyst's
explicit fixed-H bootstrap is a different existing procedure (holds H
fixed), not a substitute for unconditional selected-H uncertainty.

If a different policy defines a total, real-valued latent estimator for
all failures, but their values are unknown, its unconditional CDF lies
between (1-f)G and (1-f)G+f, where G is the successful-refit CDF and f
the failure probability. Inverting gives partial identification:
Q_G((p-f)/(1-f)) <= Q_total(p) <= Q_G(p/(1-f)), with unbounded sides
when adjusted probabilities are outside the interior (unless a separately
justified support bound exists). For both 80% interval tails to have
finite distribution-free brackets generally requires f<0.1; sampling
uncertainty in f and G must also be propagated. Without a defined
total estimator, even this is not an unconditional estimator distribution.
Do not assign failed refits arbitrary extreme quantiles, discard failures,
or redraw until success. This derivation is a research option only.
No statistical policy changed and no further coverage study started.

## Next disposition

Prioritize an independently reviewed, exact-stream cache candidate
with measured installed end-to-end speedup and bounded memory, then
a separately specified hybrid/interval surface only if its certificate
and resource costs are viable. Freeze new validation criteria before
any production modification. Confirm full reports and ordered attempts,
not just numerical H identity. Keep #99 stopped and unchanged.
Review and Python 3.11 quality/build/installed acceptance (coordinate
3.14 before integration) remain outstanding for any implementation;
no merge, release, native qualification, changed settings or closure.
