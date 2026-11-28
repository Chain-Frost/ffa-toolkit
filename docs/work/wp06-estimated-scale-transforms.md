# Estimated-scale lognormal transform enclosures — issue #5

This independent follow-up is stacked on PR #41 at
`8c56fa19aa84d674a4c0615790de2b37be8c7da6`.
It provides outward-rounded reference primitives, not new production
precision admission. It does not modify the in-flight base validation,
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

## Integration acceptance still required

An expected-parameter audit must require two independent scalar
reference enclosures to fit their corresponding stochastic
coordinate-mean intervals, propagate the complete simultaneous
rectangle, and require the whole transformed interval and all
replicate estimates inside the predeclared primary window. Allocate
four one-sided bounds for these two means in each audit stream,
rather than reusing the old one-scalar allocation. The log10 mean
can use a direct log-space scalar integrand with its independently
enclosed mean; it must preserve output identity and reject
unrepresentable contributions. Explicitly budget deterministic
inverse calls and preserve the existing sample/replicate budget.
No new pass, settings field, production default, native
qualification, merge or release is authorized by this component.
