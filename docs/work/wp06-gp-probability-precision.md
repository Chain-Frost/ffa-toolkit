# WP06 — Fixed-location/fixed-shape GP probability precision (Refs #5)

**Historical research/qualification record — 2 December 2026.** The unreleased GP-specific certificate routes described below were withdrawn under the [library-first numerical policy](library-first-numerics.md); the original code, tests and scientific receipts are preserved in the actual #93/#107/#112 merges at `0ed5aa05f4f6e9f5d040c3c07a098d8dbdb8f60d`. Do not treat the earlier settings/ledgers or audit requirements as installed admissions.

## Scope and frozen baseline

Main `163ca0604cb1473a5cda13c41b93cb4e52712ab4`; H's #82/#83 integrated.
Retain the accepted systematic lognormal routes and #79 independent comparators.
First admission is explicitly classified systematic annual maxima with supplied
Gaussian prior in eta=ln(beta), fixed a>=0 and EVT xi>-1 (same nonsingular
shape admission as the existing GP posterior), proposal exactly the prior.
No POT rate, regional prior, historical/grouped exposure, rating error,
free location/shape, adaptive stopping or native qualification.

### Likelihood envelope

For a positive exact distance d=x-a and z=d/exp(eta), the interior
survival is S=(1+xi*z)^(-1/xi), or exp(-z) at xi=0. It is zero at or
above the moving upper endpoint when xi<0. The density is
f=S^(1+xi)/exp(eta), hence d*f=z*S^(1+xi).
The derivative of this last expression has sign 1-z on interior support:
the log derivative is (1-z)/(z*(1+xi*z)). The maximizer z=1 lies strictly
inside the admitted shape domain; its value is at most one because
S<=1 and 1+xi>0. This includes ties, repeated exact factors, and the
zero-shape limit. Multiply the likelihood by the fixed product of all
positive exact distances, without changing the posterior. Each scaled exact
factor and censor probability lies in [0,1]. The dimensionless likelihood
W lies in [0,1], including exterior zero mass, and its prior expectation
Z_W is strictly positive by the admitted propriety proof. With the prior
proposal the normalized ratio is W/Z_W <= 1/Z_W. No density Jacobian
is omitted in the actual log-scale coordinate. The ratio ceiling is
computed from a deterministic lower bound for Z_W, not sampled evidence.

For bounded probabilities or indicators, every finite positive product
moment of the ratio and integrand exists. For an interior design
probability p, q_p=a+c_p*exp(eta), with c_p>0 finite; polynomial moments
of q_p and eta, and all polynomial moments of ln(q_p), are finite under
the Gaussian envelope. The same holds for product moments with W/Z_W.
These facts are not numerical admissions. Positive-shape predictive
raw moments of order h are divergent for h*xi>=1; that is not a
divergence of posterior design-quantile moments. Per-parameter return
periods can be infinite on a positive-measure zero-survival region for
negative shape and q>a; this requires explicit classification and is
not the reciprocal of expected survival.

### Independent deterministic references

Interpret stored binary64 inputs exactly. Partition the standard Normal
prior axis on [-extent,extent] into dyadic cells. Enclose each cell mass
by its width times the range of the standard Normal density. Evaluate
the scale range via directed exp. Bound exact factors by the expression
above and intersect with [0,1]; use direct survival bounds and their
differences for censor intervals, intersected with [0,1]. A negative
shape cell crossing the upper support endpoint includes zero and the
upper interior bound. No production GP kernel or sampler is used.
Sum nonnegative terms with directed arithmetic, adding [0,2*SF(extent)]
to every bounded numerator and normalizer for the full omitted region.
Divide by the positive normalizer enclosure and intersect with [0,1].
For q<=a the conditional probabilities are structurally exact.

Reserve the declared number of cells and
cells*(1+2*number_of_classified_rows+number_of_requested_probabilities)
cell terms before the partition. A term is a high-level cell density,
observation/probability or accumulation evaluation, not a wall-time limit.
Reuse a single model partition for the selected probability requests.
Unresolved positive normalizer or ratio ceiling must refuse.

### Primary/audit and inverse criteria

First candidate scalar estimands are direct expected SF and CDF at fixed
positive discharge, not a return-period or expected-parameter quantile.
The intended fixed-budget schedule reserves the installed report draws,
one primary replay and >=2 independent audit streams, and all requested
evaluations; same seed produces the report's primary estimate. Reuse the
existing centered weighted-residual MCSE, side-count/ESS requirements,
one-sided Bonferroni allocation, full deterministic reference containment
in the primary tolerance window and every audit integration interval,
and full integration interval containment in the primary window. Genuine
zero-likelihood draws are retained and contribute zero; finite log-weight
loss must refuse. Analytic structural zero/one is distinct from
numerical collapse. The normal-critical-value criterion remains conditional
and asymptotic, not an exact finite-sample confidence guarantee.

For subsequent predictive inverses, reserve two endpoint reference
probabilities for each primary tolerance window [L,U]. Use direct CDF
for p<=.5 and direct SF otherwise; require strict orientation
F(L)<p<F(U) (or S(L)>1-p>S(U)), full endpoint reference enclosures in
every independent replicate interval, four one-sided allocations per
inverse per audit, and inward-rounded discharge windows. For posterior
design quantile limits the integrand is an indicator, not the flood CDF:
q_p<=x iff eta<=ln((x-a)/c_p) when x>a; q_p>x is its strict complement.
A return-period limit at q>a uses the corresponding direct survival
inequality; ties and zero survival retain their exact support semantics.
Expected-parameter quantiles transform E[eta], whereas raw design means
transform E[exp(eta)]; these need distinct unbounded-integrand tail
enclosures. Reciprocal expected AEP needs a strictly positive entire
probability interval before reciprocal transformation. Do not use a
sampled positive tail to admit an undefined or poorly resolved output.

### Priority / remaining matrix

1. Fixed-location/fixed-shape GP expected probabilities, then predictive
   inverses, design/return-period indicators and moment transforms.
2. Gumbel bounded probabilities and signed design summaries; real log10
   design moments undefined under the untruncated location prior.
3. Fixed-shape GEV and LP3 with individually proved support/scale
   envelopes; retain known LP3 divergent raw moments.
4. Historical/grouped exposure with complete multiplicities and
   shared-rating models with whole-vector scenario marginalisation.
5. Bounded/free shape/location configurations only after #62/#63
   model-specific propriety and product-moment proofs.
6. Enclosure tightening and separately verified adaptive stopping.

This is a candidate mathematical/reference implementation, not an
acceptance receipt. Require independent high-precision reference and
actual-sampler regressions, resource refusal, rare tails and moving
support, installed report identity, endpoint quality and independent
review before admitting a runtime route.

## Independent reference-only execution (before production tests)

Independent Python 3.13.5 / mpmath 1.3.0, 65 decimal digits, evaluated
the defining law with exact stored binary64 constants, split at each
negative-shape support crossing, on [-12,12] and [-16,16] standardized
Normal axes. The following rounded interior values were frozen for
the regression; these are numerical crosschecks, not enclosure proofs.

| EVT xi | prior variance | q | scaled normalizer | expected AEP |
|---:|---:|---:|---:|---:|
| .2 | .0256 | 4 | .006524679580217587283781437621924971 | .275250597300552412652929474885514396 |
| 0 | .0256 | 4 | .008424286718514224861996648639343764 | .231486318064732452084511070302179576 |
| -.2 | .0256 | 4 | .011098459334719264011571892337758568 | .180378766352501996472187851043917481 |
| -.5 | .8 squared | 4 | .009316333135196238889059379006596802 | .204012282644171532140183199737212769 |
| -.5 | .8 squared | 20 | same | .00005053930987199895284559712288869034677 |
| .2 | .0256 | 100000 | .006524679580217587283781437621924971 | 1.442633290401730834183205911600980179e-20 |

Largest absolute refinement difference 4.05e-37 for the rare positive
case, 3.31e-35 across ordinary cases, and 3.77e-48 across moving-support
cases. Independent float64 nominal-proposal arithmetic, not the product
sampler, gives moving-support estimates .20539262242257, .20062790140227,
.20923600369236 for 1600 draws and seeds 87/51/123. Genuine zero-weight
counts 348/341/358. Frozen actual installed regression uses the existing
draw/weight controls, alpha=.05, probability tolerance .03, two
selected outputs, minimum side count 20 and side ESS 10, 8192 cells,
139264 cell terms, 6400 total draws including report and 86400 reserved
scalar evaluations. Require every state conditional_pass, exact report
primary identity, full reference/replicate containment, and retained
budget/collapse refusals. Never relax these criteria to obtain a pass.

Installed candidate: `fixed_budget_reference/1`,
`gp_fixed_location_shape_probability`, report reference schema
`ffa-precision-reference/7`. Request identities are selected expected
annual CDF and direct AEP only. Gumbel and existing precision defaults
unchanged. The installed report reserves its original primary separately
from the actual audit primary replay; every audit uses the existing
supplied-prior sampler. Source provenance and exact primary report
identity are retained. No acceptance yet; complete focused actual
execution, review and endpoint qualification.

### Deterministic complementary enclosure intersection

The first focused run (46519998133) passed 15/17 tests; the frozen installed moving-support audit remained indeterminate and the old invalid-mode refusal-message regression failed. Where both expected CDF and direct AEP at the same discharge are independently enclosed, intersect each interval with the directed complement of the other original interval. The expectations sum exactly to one; intersection retains the true value, uses no extra cell integrands, does not alter stochastic coverage, and cannot replace direct rare-tail evaluation. Single-output intervals are unchanged. No seeds, tolerances, reference budget, acceptance thresholds or expected pass states are changed. The next hosted run must demonstrate full containment.

### Focused actual-sampler receipt

Run [46520629249](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46520629249), job 142208103627, checked production candidate `ad9fc0c77cc07e9a4e80b1f60d62d75e2ba5731c` plus the validation-only workflow on #95. Ubuntu CPython 3.11.18: 17 passed in 23.91 s (moving-support installed-workflow test 13.02 s); Ruff lint and strict Pyright passed. Both frozen probabilities passed all audit streams, with exact primary report identity, without altering criteria. The workflow failed its formatting check only; the five reported formatting diffs are applied verbatim in the next production commit. Clean wheel/CLI, final tree quality, Python 3.14 endpoint, broader regression and independent reviewer acceptance remain separate checks. #95 is validation-only and must never merge.
