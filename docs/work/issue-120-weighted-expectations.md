# Issue #120 — bounded raw-quantile mean product recovery

Refs #120, #96, #111, #5, #7. Base `b28f5b5b5e526e1cddce5ad7c7f885a36146259d`.
This is the first focused shared-output correction, not completion of #120.

The independent Windows review [46637463768](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46637463768/job/142607633884)
reproduced an actual raw-quantile mean of zero for two equal weights and
two least positive binary64 conditional medians in Q's corrected source
`d095482ba42721715fd8bc6b7f7b379afac2c8c9`.
The exact dot product of the stored weights and stored discharges is one
least-subnormal unit. Individual multiplication rounds both half-unit
products to zero (ties-to-even). Summing those zeros cannot recover the
representable total.

The first increment preserves the existing estimand and ordinary rounded
product sum. Inspect each rounded product; if both inputs are nonzero
and the product magnitude is at most 2**-1022, evaluate the entire dot
product from exact dyadic input rationals, then round once. Including
the least normal boundary detects real subnormal products rounded up.
The exact branch includes all terms, including signed cancellation and
zero weights, without changing normalization. Binary64 finite inputs
are dyadic rationals, so this fallback introduces no approximation before
the final conversion. It does not certify the legacy ordinary route.
Keep validation of all component quantiles, prior undefined-mean reasons
and the exact empirical mass and mixture-inversion rules unchanged.
No new dependency.

Regression cases isolate the output component using synthetic point-mass
kernels, without pending Q's coordinate implementation: half-minimum ties,
two equal minimum or triple-minimum values, asymmetric tiny values,
zero weights, signed cancellation, smallest-normal predecessor and exact
ordinary-path identity; undefined mean remains omitted. Targets are
derived from integer multiples of 2**-1074 with exact half weights,
not copied production results. No new scientific tolerance.

Remaining S assignment: trace probability and inverse predicates, signed
parameter/log moment and covariance reductions, and precision-audit
underflow/refusal semantics; do not blindly replace all fsum operations.
Demonstrate actual installed tight-prior case once #111 accepted, quantify
ordinary overhead and any wider affected-route dependencies. Preserve
existing scientific gates, including the currently explicit precision
refusal on lost weighted products; coordinate any proposed admission
change with M and independent reviewers. This increment does not certify
universal correctly rounded dot products or hydrological moment existence.
Run applicable Windows CPython 3.11 tests under current #117/#116 policy;
retain deferred cases and separate affected qualification. No merge,
publication or native claim. At commit creation repository tests not run.

## Continuation: direct reductions and centered moments (candidate)

The supplied normalized floats define expectation as sum(w_i x_i), without
renormalization. The accepted empirical inverse instead compares cumulative
mass with the exact fraction of the total stored mass (#100); these are
different contracts. Extend the existing tiny-product recovery to direct
expected F and AEP, parameter means and log10 quantile means. A component
that already returned zero cannot be reconstructed from that float. A zero
stored weight stays zero regardless of whether it came from support or
normalization underflow; the latter remains a precision-admission concern.

Centered covariance is sum(w_i (x_i-m_x)(y_i-m_y)), with m the reported
binary64 weighted mean. For the common path preserve left-to-right products
and fsum. A conservative exponent box permits fast admission; outside it
inspect the actual intermediate and final terms for the subnormal boundary
or nonfinite arithmetic. If affected, compute the full centered matrix from
original stored inputs and rounded centers as exact dyadic rationals. An
unrepresentable final covariance remains a failure. The fallback correlation
is computed from the exact Cauchy-Schwarz ratio rather than divided rounded
small SDs. SD is rounded from the exact variance, independently of its
reported binary64 covariance entry. For log10 SD preserve the square-first
ordinary path and use the same centered identity when either a square or
weighted square is tiny. For approximate mean MCSE preserve the ordinary
scaled Euclidean norm; when a weighted residual is tiny or its subtraction
nonfinite, recover sqrt(sum((w_i (x_i-m))**2)) from the exact inputs.

To round a nonnegative rational square root, find the floor binary exponent
of the radicand using integer bit lengths and an exact comparison. Half
that exponent (floor) gives the root binade. Scale its squared value to
integer significand units, using the 2**-1074 quantum below the normal
range. Integer square root of floor(n/d) is the lower integer root;
compare 4*n to (2*k+1)**2*d and apply ties-to-even. The final ldexp is exact
for representable significand/exponent pairs. This is independent of the
rounded variance and does not require a Decimal precision guess.

Analytic regressions include direct exponential tail at the least positive
float (two half weights), signed/zero-weight mean, mixed scale covariance
where a half-unit product is rescued by 2**500, variance rounded to zero
but nonzero SD/correlation, log SD, L2 norm of two half-unit contributions,
subnormal midpoint square roots, and exact ordinary legacy expressions.
Neither the ordinary path nor normal signed cancellation is certified as a
correctly rounded dot product. Exact fallback is potentially expensive on
large pathological clouds; measure typical installed workloads separately.

### Audit disposition and open work

- Normalization, ESS and entropy use stored weights. ESS has at least one
  sizeable normalized weight for feasible particle counts; lost tiny squared
  weights cannot alone make its positive denominator vanish. Tail ESS scales
  by the largest positive tail weight. Preserve these diagnostic algorithms
  and the exact empirical cumulative rule.
- Predictive mixture predicate currently reduces the rounded component
  products then compares the rounded tail with F (or direct 1-F). Example:
  two equal weights and two component CDFs equal to 2**-1074 yield zero
  instead of 2**-1074, so the lowest discharge reaching the latter level can
  be shifted. For ordinary boundary equality, exact comparison with the
  target is a separate policy from rounding the exact weighted sum once;
  changing only the rare path to exact comparison could also change the
  predicate at a switch. Coordinate #5 and GP #104/#93/#107/#112 before any
  predicate change. Current candidate leaves the predicate byte-identical.
- Direct AEP recovered as positive subnormal can have an unrepresentable
  reciprocal; the existing inf representation is numerical, not proof of
  structural infinity. True final underflow and zero stored component tails
  cannot establish structural support from this interface alone. No changes
  to period quantile selection or existing zero-survival-weight identity.
- importance_precision._weighted_mean explicitly refuses a lost positive
  weight or nonzero integrand rounded to zero; _scalar_check also refuses
  lost centered contributions. _square and positive/finite gates protect
  admitted reference and inverse routes. Preserve all existing refusals.
  A new conservative identity guard refuses the previously nonzero tiny
  product case only when the rounded legacy sum differs from the corrected
  stored-input expectation; exactly agreeing replay still uses the old
  estimate. This guard cannot admit a formerly refused estimate. Centered
  audit residuals, square/refusal rules and independent enclosures are
  unchanged; broader qualification of subnormal audit moments remains open.
  Recovering a primary estimate does not qualify the stochastic audit.
- importance_sampling proposal factorization, draw generation and logpdf
  are not weighted posterior estimands; leave the proposal and seeds intact.
- #111 remains unmerged at inspection, successor 6f5fd659. Installed tight-
  prior reproduction on the accepted dependency remains outstanding. Record
  actual source/check-out identities and paired ordinary report timings;
  use Windows CPython 3.11 only with existing 27 #116 deferrals and no new
  routine exclusions. Independent numerical/code review and affected-route
  qualification remain pending; no merge or publication authorization.
