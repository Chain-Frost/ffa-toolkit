# Issue #121 — joint Gaussian prior covariance

**Draft assessment / regression specification; not scientific acceptance.**
Base `b28f5b5b5e526e1cddce5ad7c7f885a36146259d`, original prior blob
`91f3925eb6a9c89290d9bf4f806c4480880f3a5a`. The independent Windows 3.11.9
[reproduction](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46637463768/job/142607633884)
of the singular and indefinite three-dimensional prior is retained. For
C = diag(1, block((2, 2), (2, d))), det(C) = 2d - 4 exactly. At d = 2
or nextafter(2, 0), it is zero or -2^-51; rounded Cholesky is not an SPD
certificate. Prior and proposal are separate defects (#121 and #97).

## Current reachability

- Main's `bayesian_workflow._prior` caps coordinates, means and matrix
  rows/columns at two and accepts only supplied mode in the model's exact
  free order. This excludes the reported 3D case from those settings.
  Main's lognormal and classified-exposure bindings require exact coordinate
  matches; the shared-rating binding delegates the annual model prior.
  Fixed-shape GEV/LP3 use one or two coordinates; estimated-scale GEV/LP3
  and Gumbel separately require exact symmetry. The lognormal constructor
  did not independently enforce exact symmetry; the parser could admit
  an asymmetric bivariate matrix at prior construction before other gates.
- Main's `BoundedShapePrior` declares a lower-triangular factor with
  positive diagonal, not an input covariance. Do not reinterpret that
  law or require a rounded product of its factor to be SPD.
- `importance_estimated_reference` consumes two prior coordinates and
  covariance, `importance_censor_reference` consumes one, and the
  importance precision/ratio/moment-domain paths use those same bounded
  source models. Acceptance here is not a certificate for all subsequent
  reference/precision calculations.
- Pending regional #90 at `e7834e9114ecfd63f57905a6eb646d267f5fe9ad`
  separately checks exact symmetry and translates the two-coordinate
  lognormal prior between references. #101 supplies one-coordinate
  scale-only GEV/LP3. #89, #85 and #88 extend exposure/rating bindings
  without inventing a full-dimensional prior. #92 at
  `92e7a2779e50cd38d70a7a5bf1c09dd9ee13807f` uses two source coordinates
  and separately checks symmetry for free-location GP. #102 at
  `685212049d88b4d9ecf11945ea24232adc91f17a` uses the distinct bounded
  triangular-factor shape law (including prospective three-coordinate GP).
  Future full-covariance free-shape/zero-threshold/regional models must
  obtain explicit law admission; this work does not admit those models.
- The existing proposal path may refuse a prior-derived proposal for
  additional sampling/representation reasons; this does not certify the
  prior constructor or justify a new prior law.

## Shared dependency needed before general production correction

Proposal #106 at `76316f043296702373a42ea70c3d38e35700228a` has historical
code review and 1,375-test gate. U's independent [scientific review](https://github.com/Chain-Frost/ffa-toolkit/pull/106#pullrequestreview-6134218582)
accepts the exact SPD/LDL and bounded stored-coordinate density geometry,
but withholds overall #106 acceptance because cross-coordinate storage
rounding can destroy a sampled conditional innovation (U1). The actual
[Windows 3.11.9 focused receipt](https://github.com/Chain-Frost/ffa-toolkit/pull/106#issuecomment-7315731103)
reports 116 exact principal-minor decisions, 60 valid and 56 invalid,
all correct, and moderate density errors up to 5.684341886080802e-14.
This is evidence for the shared geometry, not validation of this prior PR.
U [agrees](https://github.com/Chain-Frost/ffa-toolkit/issues/121#issuecomment-7315712744)
with neutral extraction subject to R/coordinator agreement.
[Coordination](https://github.com/Chain-Frost/ffa-toolkit/pull/106#issuecomment-7315615823)
requests an explicit shared-module dependency; ownership/stacking has not
yet been settled. Do not duplicate or modify R's geometry.

Mathematical contract: finite square matrix, exact stored-entry symmetry,
and strictly positive exact rational LDL-transpose pivots (Sylvester's
criterion). No triangle selection, jitter, clipping, covariance replacement,
or arbitrary statistical tolerance. The log density is
`-n*log(2*pi)/2 - log(det(C))/2 - r^T C^-1 r/2` for r = x - mean in the
stored source coordinates. Using LDL, solve the unit-lower system for
conditional innovations and accumulate the exact half-quadratic in rational
arithmetic where rounded solves are unresolved. Evaluate the log determinant
without forming a binary64 determinant or squaring an unrepresentable SD.
Keep existing valid correlated bivariate computation and ordinary arithmetic
where accuracy and representability are established. Retain exact
source-coordinate transformations and Jacobians.

Proposal-specific marginal/conditional ULP checks protect *draw generation*,
not density-only evaluation at stored values. Do not import them wholesale.
Coordinate admission/refusal of genuinely unrepresentable conditional scales
with U/R; a variance may underflow even when its SD and density are
representable. U's example with C=((2,2),(2,nextafter(2,+inf))),
means=(3*2^51,0), and stored values=(means[0],0.3535534011299859)
has a valid defining-law density despite being an unacceptable draw.
A prior-only regression checks this distinction. An inaccurate legacy factor is not evidence of an invalid
covariance. A prior may return -inf if the actual negative log density
overflows; an intermediate square, sum of squares or mean subtraction
overflow does not establish that. Do not introduce NaN or +inf density.

## Regression protocol (not yet executed)

The draft includes the exact-symmetry correction, unskipped defining-law
regressions and settings refusals. The general positive-pivot and density
tests intentionally expose outstanding defects until shared geometry is
approved and consumed. They must pass before this draft is ready. The
test-only oracle expands exact dyadic determinants by cofactors, independently
of LDL or Cholesky. It checks leading principal minors and uses
det([C r; r^T 0]) = -det(C) r^T C^-1 r; determinant/quadratic are exact,
then the defining log density is evaluated in 100-digit Decimal.
Cases include embedded/permuted 2–8D blocks, adjacent invalid/valid pivots,
one-ULP asymmetry, zero versus least subnormal, dense ordinary and mixed
scales, a positive pivot below least-subnormal variance, far-tail final
half-quadratic representability, and log/logit Jacobians, with additional exact power-of-two scaling and
coordinate permutation invariance controls. The prospective
comparison for these n<=8 cases is abs_tol=2e-12 (allows cancellation of
binary64 log-normalizer terms of order thousands) or rel_tol=2e-14 for
large-magnitude log densities. This is a regression check of the defining
law, not a universal density, posterior, or native tolerance.

Further acceptance: add independent deterministic positive/invalid
principal-minor cohorts and explicit conditional-SD nonrepresentability
boundary cases after U/R agreement. A neutral rational density evaluator
can in principle handle an unrepresentable conditional SD without ever
rounding it; distinguish this from proposal sampling refusal. Compare paired ordinary source and installed model results,
proposal seed schedule and ledgers against the same base; measure
construction separately from density calls on ordinary 1D/2D and 3D,
and exact fallback cost. Include affected deferred scientific references
separately from routine CI. Windows CPython 3.11 only; pinned static
checks, targeted tests, build and installed wheel, current exact 27
routine deferrals unchanged. No new exclusions; no testing, review,
merge, publication or native acceptance asserted by this draft.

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
