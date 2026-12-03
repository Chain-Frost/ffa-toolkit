# Issue 97 — exact Gaussian proposal admission (first increment)

Base `163ca0604cb1473a5cda13c41b93cb4e52712ab4`; refs #97, #91, #1.
The #100 empirical correction is being integrated through #103 separately.
This increment changes the explicit proposal constructor, its focused
regression tests and installed mathematical guidance only.

## Mathematical boundary

Exact finite binary64 inputs are dyadic rationals. Symmetric Schur elimination
computes each pivot d_i without rounding; the matrix is SPD iff all d_i > 0.
The positive conditional standard deviation sqrt(d_i) must not round to zero:
d_i must exceed (2**-1075)**2. Existing floating Cholesky, coordinate resolution
and normalizer checks remain unchanged. For admitted input the old factor,
logpdf, RNG calls, weights and output algorithms are unchanged. No new runtime
dependency, prior law, tolerance, schema or workflow change.

Reported false admissions independently follow from the exact determinant
2*d - 4: d=2 gives 0, d=nextafter(2,0) gives -2**-51. Regression embeds both
in dimensions 2–8, tests asymmetric stored entries, a resolved positive
near-singular pair and extreme mixed diagonal scales. Existing independent
Gaussian density, generated draws, curvature scaling and scientific comparator
checks remain required. Source caller inspection: importance_proposal constructs
and scales a symmetric matrix (1–8 coordinates); bayesian_workflow exposure and
rating settings construct ExplicitNormalProposal directly; additional_posterior
copies the supplied prior for gamma=1; shape_posterior uses diagonal Normal
innovation coordinates; family/lognormal curvature paths use the common builder.
Existing prior and reference exact checks do not replace proposal validation.

## Remaining acceptance

This is a focused correction to false SPD admission, not completion of #97.
Positive but poorly conditioned matrices need separate factor and log-density
forward-error/representability assessment and an independently justified
fallback or explicit refusal. For example d=nextafter(2,+inf) has exact
conditional variance 2**-51, but the rounded Cholesky remainder can be larger;
do not claim that passing the new gate certifies the factor. Examine the
higher-dimensional prior factorization and conditional solves in coordination
with owners; no unrelated prior changes in this increment. Validate all new
tests, retained source and installed workflows, unchanged ordinary seeded
receipts and applicable primary CI, then independent review and combined
qualification. Full repository tests have not yet been executed on this
candidate. Keep #97 open.

## Isolated independent check

The exact Schur helper was reproduced verbatim in a standalone Python process
and checked against independently evaluated Leibniz determinants of every
leading principal minor for 1,000 deterministic symmetric integer/dyadic
matrices in dimensions 1–5 (including exact Gram matrices). All 1,000
admission decisions agreed, 409 SPD; both reported binary64 counterexamples
refused. The resolved near-singular and mixed-scale diagonal normalization
calculations agreed exactly at the mean. This is a helper/reference check,
not execution of the installed package or repository suite; local Git HTTPS
failed DNS. The actual repository regression of the independent determinant
comparison is retained with the production constructor tests, to run through
authenticated hosted CI. No near-singular general density claim.

## Second increment — positive near-dependent covariance

Rebind the four R paths without overlap on #103 main
`c06a30f4b6f2d221df5be0e757faa880ff13328b`. The first gate's exact source `7cf0728d36afe779d85ae5a58c4b888395fdd48d`
passed 1,364 tests and all primary quality/build/installed checks
(run 46541759230), exact-head review clear.

For C=((2,2),(2,nextafter(2,+inf))) the exact second pivot is 2^-51;
the legacy binary64 calculation yields 2*2^-51, not the same
conditional law. This corrects the earlier coordinator comment's
factor-of-three typo. On 160 synthetic moderate Gram-plus-I matrices
(dimensions 1–8), a standalone Python 3.13.5 experiment compared the
candidate exact conditional quadratic and normalizer against a 100-digit
mpmath direct determinant/inverse calculation. Maximum absolute logpdf
difference 3.56e-15; all 160 retained the legacy route. The reported
near-dependent positive matrices route to exact geometry. This experiment
is independent arithmetic, not full production execution.

Derivation and routing screens are in the installed importance sampling
guide. The whitened Frobenius test bounds covariance error relative to the
specified law even for mixed scales; the marginal-scale amplification
test conservatively selects rational conditional solves for large
cancellation risk. Exact square-root midpoint checks and the relative
conditional scale guard control the fallback's SD representation.
Preserve earlier rounded Cholesky refusals. The fallback's one-rounding
draw arithmetic and exact quadratic differ deliberately from the inaccurate
legacy result; ordinary paths retain their factor, arithmetic and RNG
schedule. These are numerical implementation corrections, not new
scientific tolerances. Regression tests exercise the positive near-dependent
pair in dimensions 2–8, direct high-precision conditional draw references,
independent conditional density, conditional-resolution refusal, and exact
ordinary seeded identity. Full source, actual installed validation and
independent review of this successor remain pending. Higher-dimensional
prior factorization and broad density/tail certification remain separate
assessment; no native claim.

## Superseding library-first disposition (Assignment B, 2 December 2026)

The above records the historical candidate preserved by actual #106/#124
merges into held #131, not the accepted production algorithm. The separate
simplification child replaces the rational/Decimal routes with shared scaled
SciPy Gaussian geometry. Exact determinant/defining-law references remain in
tests, while valid but numerically ill-conditioned inputs are explicitly
refused. The original U1 reproducer remains a refusal regression; the
ordinary RNG stream is preserved, not historical bit-for-bit rounded draws.
See the current [Gaussian admission contract](../methods/importance-sampling-reference.md#explicit-gaussian-covariance-admission).
No scientific acceptance is claimed pending Windows validation and review.
