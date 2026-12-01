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
