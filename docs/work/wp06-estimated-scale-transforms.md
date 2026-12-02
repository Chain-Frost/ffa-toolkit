# Estimated-scale lognormal transform enclosures — issue #5

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

**Acceptance update (29 November 2026):** #45 was accepted via [#53](https://github.com/Chain-Frost/ffa-toolkit/pull/53) at `703f0c7e9ca96db54bbbc0efbc2f6cb038bb5746` (internal transformed reference audit). Earlier candidate narrative and receipts remain historical evidence. Installed controls and broader inverse-output qualification remain #5 work.

This independent follow-up is stacked on PR #41 at
`8c56fa19aa84d674a4c0615790de2b37be8c7da6`.
It provides outward-rounded reference primitives and a candidate opt-in
internal audit; no new installed production precision admission. It does not modify the in-flight base validation,
the sampler, existing acceptance thresholds, or the installed schema.

## Bounded inverse Normal

Let p be the exact stored binary64 non-exceedance probability. For
p not equal to 1/2, let t=min(p,1-p). The complement is exactly
representable when p>=1/2 by Sterbenz's subtraction property; when
p<1/2 the minimum is p itself. Invert the decreasing standard
Normal SF at t on [0,64], first checking its certified upper value at
64 is at most t. At zero SF is 1/2. Each of two fixed 64-step binary
searches retains a certified endpoint: SF_lower(x)>=t implies x is
at or below the positive inverse, and SF_upper(x)<=t implies x is
at or above it. A point whose SF enclosure contains t may move a
search boundary but cannot replace a certified endpoint without
the appropriate inequality. The two searches therefore remain
valid even when evaluation uncertainty limits their convergence.
The dyadic midpoints fit exactly in the established 64-digit
Decimal context. Reflect both endpoints for p<1/2. Return exactly
zero for p=1/2.

This reuses the accepted finite Normal SF evaluator, including Mills
bounds above 8. It need not give a tight inverse for extreme tails.
Each inverse uses at most 129 point SF evaluations (including the
initial bracket); no stochastic or unbounded iteration is involved.
A future audit integration must explicitly account for this work.

## Separate design estimands

For reference discharge R>0, lognormal coordinates mu and eta=ln(sigma),
and z=Phi^-1(p), a conditional quantile is R exp(mu+z exp(eta)).
The quantile at the expected **source coordinates** is

    R exp(E[mu] + z exp(E[eta])).

It differs from the posterior mean of individual quantiles and from
a posterior predictive quantile. A rectangle containing the two
coordinate means is sufficient even for a correlated posterior:
evaluate the product z*exp(eta) and the remaining operations with
outward interval arithmetic. Multiply by R directly, without a
rounded ln(R) round trip. At p=1/2 the scale drops out exactly.
Refuse unresolved positive discharge bounds. The Decimal interval
need not be representable in binary64, so eventual conversion to a
reported stochastic window must be outward and fail closed.

The mean of the log10 design quantile instead is

    (ln(R) + E[mu] + z E[exp(eta)]) / ln(10).

In particular E[exp(eta)] is not exp(E[eta]). Use the separate
EXP_ETA reference request from #41. All these coordinate and
exponential coordinate means have finite posterior moments under
the specified untruncated Gaussian source-coordinate prior and
bounded tilted likelihood. This does not make the raw upper
design-flood mean finite. It also does not establish the log10
design standard deviation, which needs centered scale-dependent
first and second moments (including dependence between coordinates).

## Local evidence

The 18 stored inverse reference values were calculated locally using
mpmath 1.3.0 at 420 decimal digits with the exact binary64 p passed
to sqrt(2)*erfinv(2*p-1). They are rounded numerical cross-checks,
not the mathematical basis of the enclosure or an added project
dependency. The test cases include the smallest positive binary64
probability, adjacent probabilities around 1/2, and the largest
binary64 probability below one. Separate high-precision mpmath
checks at 3 reference discharges (1e-300, 1, 1e300) and 5 probability
levels enclosed 120 rectangle-corner evaluations for the two
distinct transforms. The committed 40-case pytest file passed on
local Python 3.13.5 in 2.17 s using the transcribed arithmetic
excerpt of censored_reference.py. The local source and test Git
blob hashes were checked against the committed file bytes. This
is not an execution of the full repository or Windows endpoints.

## Integration acceptance

The internal audit candidate below implements the planned two-mean
reference containment, joint rectangle propagation and log-space
scalar mean checks. Independent review and the actual repository
sampler tests are still required. No new installed settings field,
production default, native qualification, merge or release is authorized.


## Opt-in audit implementation

The #41 opt-in control now selects the transformed routes as well as
the existing scalar outputs. For a quantile at expected source
coordinates, reserve both MEAN_MU and MEAN_ETA enclosures. Each
independent audit retains two scalar checks (location followed by
log-SD) and must contain each full reference enclosure in its
corresponding integration interval. Transform that entire rectangle,
with exact binary64 endpoint conversion into Decimal followed by
outward binary64 discharge conversion. The transformed interval and
replicate estimate must lie in the primary discharge window.
No assumption of independent posterior coordinates is made.

For a log10 design mean, reserve MEAN_MU and EXP_ETA, then transform
the complete references into one log-mean enclosure. The sample
evaluates the log-space integrand directly and audits that scalar.
Scale-dependent underflow or overflow is refused rather than turned
into a zero contribution. The upper raw design mean stays undefined;
log10 SD and general predictive/posterior inverse endpoints remain
unadmitted.

The preflight retains the prior counts for all existing outputs. The
opt-in expected-coordinate quantile reserves eight evaluations per
draw and 260 fixed evaluations per stream (at most two certified
inverse Normal/transform calls), and four one-sided bounds per
audit stream. The log mean reserves four evaluations per draw,
130 fixed evaluations per stream, and two one-sided bounds per
audit stream. Deduplicate deterministic cell requests, not
stochastic error allocations. Cell and term limits are unchanged.

The candidate integration regression uses the original small
single-left-censor model, 40 draws on seeds 51/52/53, and a
predeclared extent-six 2304-cell deterministic partition, with
explicit tolerances for this synthetic check. It requires both
negative and positive design-score transformations and both log
means, whole reference containment, independent joint scalar checks,
and budget refusal below the reserved 5220 scalar evaluations.
It has not yet been executed against the repository. The independent
conditional integration used v=Var(mu), s=exp(eta). A single left-censor
at R gives tilted normalizer 1/2 for each eta, E[mu] =
-2 v E[1/sqrt(2*pi*(v+s^2))], E[eta]=0 and
E[exp(eta)]=exp(Var(eta)/2). SciPy quadrature over +/-12 standard eta
deviations gave E[mu]=-0.000780320557008706 and
E[exp(eta)]=1.0019550335910028. The transformed cross-checks are:

| p | Quantile at expected coordinates | Mean log10 design quantile |
| ---: | ---: | ---: |
| 0.2 | 0.8613499823593638 | -0.06553493801885917 |
| 0.9 | 7.198829371758733 | 0.858349994499808 |

The independent binary64 rectangle computation with extent six
enclosed both coordinate means in approximately
[-0.00479523,0.00322003] and [-0.00801252,0.00800995].
Separate Python Random fixed-seed simulations resolved the coordinate
enclosures in both audit streams. The propagated reference log-mean
enclosures were approximately [-0.07262382,-0.05858158] and
[0.84866381,0.86822660], contained in the independently calculated
scalar replicate intervals. These are numerical checks, not a
replacement for repository execution or a new production tolerance.
Installed reporting still refuses this internal route.
