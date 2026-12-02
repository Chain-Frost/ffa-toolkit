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

## Verified bounded increment and focused predictive child

Frozen #122 source b6f4c7ca388f45f68ea257a4d9c3ac5af15fbd2c, tree
8afbb5d14ceca3afaa3624fafa5c0b9e48410c1b. Routine merge checkout
a422b3b2fd21bd8c835571dc5937fdfa5a554a05 has the identical tree.
[Windows CPython 3.11 routine](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46679024136/job/142754873211):
1,348 passed, 27 original deferrals, one inherited warning, pytest 440.12 s;
static/build/distribution/installed smoke all passed within 15 minutes.
[Exact-head review](https://github.com/Chain-Frost/ffa-toolkit/pull/122#issuecomment-7316068367) clear.
Validation-only #125, checkout 39a556cae623ca04ae7a617a84cd70d22e848edb,
tree 548e55161907c03b301348ccdee769f4f56fe5af, differed only by its workflow.
[Extended checks](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46679564089/job/142756827594)
24/24 passed in 413.22 s, including 17 independent comparator cases, 34 streams,
514 passed comparisons, zero support mismatches and four recorded numerical
zero weights on support within the retained criteria. Three independent-reference-only
deferred cases were not affected by the bounded change and were not rerun.
[Installed paired study](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46679564089/job/142756828249)
80 focused tests passed, 27 report bundles identical within each workload.
Three same-runner alternating repetitions on Windows 3.11.9, four logical CPUs:

| Workload | main median (s) | first raw correction (s) | bounded S candidate (s) |
| --- | ---: | ---: | ---: |
| Fixed scale, audit | 3.1660 | 3.1313 | 3.1530 |
| Estimated scale | 4.1453 | 4.1340 | 4.2091 |
| Fixed scale, 20k draws | 17.4592 | 17.2902 | 17.3893 |

The new child changes only the shared predictive reduction and its focused
tests/docs. Earlier empirical inverse, ordinary weighted product order,
reference routes, precision gates, seeds, and normalized stored weights are
retained. It uses the identical recovery criterion as direct expected F/AEP,
then applies the original comparison to the rounded binary64 expectation.
Do not compare an exact dyadic sum directly against the target: at an atom
or rounding midpoint that defines a different inverse. Example with u=2^-1074:
identical unit-scale exponential components, equal half weights, F=u. At
q=u both stored CDFs equal u; two rounded half-unit products give zero in
the old predicate. At F=4u, the old predicate can cross at q=3u instead of
4u. Both defects are fixed by the existing bounded recovery, while for scales
1 and 2 at q=2u the exact sum 1.5u rounds to 2u and legitimately reaches the
binary64 target 2u. For direct upper tail F=nextafter(1,0), two half weights
on component survivals 2^-52 and u at an atom give an exact sum strictly
above 2^-53 but correctly round to 2^-53, reaching the existing target.
This freezes the evaluated-tail policy rather than silently introducing an
exact-inequality rule. All invalid component checks remain before reduction.

GP integration owner notified on #5 before the child. The current GP stack
uses the shared predictive inverse and extends the audit weighted mean with
an explicit structural-zero gate; compose both that gate and the S replay
identity safeguard when the source PRs are actually integrated. No change
to GP precision admission, independent reference or temporary CI budget.
For #111, test a validation-only combined source before acceptance; the
accepted-dependency replay remains a separate final gate. Independent
scientific disposition and exact-child qualification pending. No merge,
release or native compatibility claim.

### Monotone probability reduction refinement

The first one-line predictive child reused the entire-dot fallback from
signed/raw expectations. That pointwise rule is unsuitable for a monotone
inverse: a tiny term appearing can change the rounding of unrelated normal
products even when their component probabilities have not moved. This is a
real exact-input defect, not a tolerance preference. Three equal stored
weights 1/3, component CDFs (1/2, 1/4+5*2^-54, 0) give legacy sum
1/4+2*2^-54. Increase only the third probability from zero to u=2^-1074.
The full exact dot rounds to 1/4+2^-54, a one-spacing decrease at an atom.
The same issue can occur in the opposite orientation for survival. The
raw/parameter/log signed whole-dot recovery remains valid for its own
expectation contract; no need to change it.

For direct expected F/AEP and the predictive tail, define each contribution
as the ordinary rounded product if it exceeds the smallest normal, otherwise
its exact stored dyadic product. All terms are nonnegative. With fixed
nonnegative weights, each contribution is nondecreasing in the supplied
component probability: exact and rounded multiplication are monotone, and
at the switch from an at-most-smallest-normal rounded product to the next
normal product the exact prior value is at most the midpoint, strictly less
than that next normal product. The zero-weight or zero-probability term is
exactly zero. Thus the exact sum and its nearest-binary64 rounding preserve
the componentwise order. On the ordinary path the existing fsum of rounded
products is unchanged. On the rare path only tiny terms are recovered;
other rounded products are accumulated as exact dyadics. This is a bounded
monotone repair of premature tiny product loss, not a globally correctly
rounded mathematical dot product. Direct output and inverse use the same
function, keeping the binary64 comparison and target, no exact-inequality
change, renormalization or component saturation repair. The fixed comparison
is meaningful for stored monotone component tails; it cannot repair upstream
kernel nonmonotonicity or a component that has already rounded to zero.

A second analytic case uses (1/2, 1/4+2*2^-54, 0) with equal thirds. The
rounded normal products sum exactly to the midpoint above 1/4, so the
old sum ties down to 1/4. A positive tiny recovered term moves it above
the midpoint and correctly rounds up; it must not be discarded merely
because the requested target is normal. Tests exercise both monotone atom
crossing and this midpoint as well as the earlier subnormal and upper-tail
controls. The precision replay guard continues to refuse every previously
refused case and also refuses disagreement with this probability-specific
reduction for integrands in [0,1]. No new precision admission or change to
structural-zero, signed expectation, empirical inverse or covariance rules.

## Library-first supersession (#137)

The exact-product recovery, rational covariance, rational square-root helper and ordered-float
predictive search described above are retained as historical investigation, not the active output
algorithm. See [quantile estimands](../methods/quantile-estimands.md) for the current NumPy/SciPy
implementation and practical accuracy limits. The sampler has returned to its pre-#120 scaled
Euclidean norm, with the existing small-scale MCSE regression. Exact least-subnormal rounding
is not a production acceptance target. The original #122/#127 evidence remains in their source
history and the validation-only records.
