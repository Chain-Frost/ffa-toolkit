# Issue #13 — additional-family inverse and moment comparator

Refs #13, #1. Test-only increment based on accepted main
b17c0ef1e17305e72c5b355fad7c1c4984ee8367. The Gumbel/GP binding and its
original tests are already accepted there; their blobs are unchanged in
#70. Preserve #61/#71/#74/#75/#77 and the integration candidate.
No new model, dependency, production change, or native qualification.

## Frozen cases and output identities

Use the four existing WP06 additional-family synthetic cases:
`tests/test_wp06_additional_posterior.py` and
[additional-family law](../wp06-additional-family-posterior.md).
Two tied exact Q=3.2, left <=3.8, right >2.8, interval (2.7,4.1],
missing and excluded zero; all declared systematic years. No invented
exposure. Fixed probability query Q=4. All quantities in m3/s or years.

Gumbel estimates (mu,eta=ln scale), means (3,0), SDs (.25,.16),
correlation .45. GP estimates only eta~N(ln(2),.16^2), fixed location
a=1 and EVT shape xi=.2,0,-.2. GP is annual maxima, not POT. Each
Gaussian density is in its exact free coordinates; no extra Jacobian
in those coordinates. Proposal equals prior (gamma=1), both seeds
51/87, 1,600 draws each, ESS>=300, max weight .03. No retries,
case substitution or adaptive stopping. Use actual
execute_additional_posterior, quantile_outputs and probability_outputs.

For design F=.99, posterior mass .8, compare likelihood evidence,
free-coordinate means and complete centered covariance, direct expected
F/AEP, quantile at expected free coordinates, mean of conditional
quantiles, posterior median and .1/.9 limits, predictive inverse, and
1/E[AEP] plus .1/.9 posterior return-period limits at Q=4. GP log10
design mean/SD also compared. Real Gumbel log10 design moments are
undefined (positive population mass of nonpositive design values);
do not substitute a finite sample log moment. GP design quantiles
are positive and their ordinary moments are finite under the Gaussian
log-scale prior. For negative GP the true period law has a possible
atom at infinity when the finite upper endpoint is <=4; the selected
interior period limits must be finite, with no mean-period estimate or
replacement for infinity. Support and numerical-zero diagnostics remain
distinct. These are numerical regression criteria, not precision
admission or hydrological uncertainty.

## Independent references and predeclared criteria

For Gumbel let eta=.16v, mu=3+.25(.45v+sqrt(1-.45^2)u) for independent
standard Normals. For GP eta=ln(2)+.16u. Use direct raw density, CDF and
SF, and raw conditional quantile formulas:
- Gumbel F=exp(-exp(-(q-mu)/beta)), f=F exp(-(q-mu)/beta)/beta;
  Q_p=mu-beta ln(-ln p).
- GP z=(q-a)/beta; interior S=(1+xi*z)^(-1/xi), f=S^(1+xi)/beta;
  Q_p=a+beta expm1(-xi ln(1-p))/xi (exponential limit at zero).
  Outside support use genuine zero density and exact CDF/SF.
  Likelihood is two exact densities, left CDF, right SF and interval
  mass (use stable tail subtraction). Exact 3.2 support implies
  positive censor mass in these records.

Numerical reference: two Gauss-Legendre integrations in independent
prior coordinates (96 nodes/axis extent14, 128 extent16). Split GP
integration at every negative-shape support transition for the
fixed observation and query boundaries, and any new predictive
query. Split Gumbel conditional location and GP log-scale axis
exactly at each posterior design/period indicator threshold rather
than use discontinuous tensor indicators. Q_p<=q corresponds to
mu<=q-beta*k_p for Gumbel or eta<=ln((q-a)/k_p) for GP (q>a).
At finite t>1 the period CDF T<=t corresponds to Q_(1-1/t)>=4,
and direct SF to Q_(1-1/t)<4, so integrate the appropriate side
directly. Inverse roots use Brent xtol 1e-10 and brackets q[-20,200]
(GP [1,200]), t[1+1e-8,1e5]. Predictive F=.99 uses direct SF.
Cross-check original WP06 independent midpoint scalar evidence,
means and expected AEP; do not replace the inverse oracle with
sampled estimates. Independently execute reference-only calculations
and freeze both reference refinements before invoking the Toolkit
sampler.

The standard density is bounded by one, so L<=exp(-2 eta).
All admitted h and squared influence integrands are bounded by a
conservative envelope 1e6 exp(3 sum |innovation|) (centers <1000;
conditional quantiles are affine in exp(eta), and log quantile
growth at most linear in eta). The omitted Gaussian region bound
8e6 exp(9) SF(radius-3) is conservative for one or two axes.
Require normalized bound /Z^2 <5e-8. Require each reference refinement
difference <=3e-7*(1+abs(ref)), influence agreement within 1% relative.
If reference is underresolved, record and refine before sampling,
preserving model, outputs and all criteria.

Scalar h influence V=E_prior[L^2*(h-E_pi h)^2]/Z^2; evidence
Var_prior(L). Sample tolerance 6 sqrt(V/1600)+3e-7*(1+abs(reference)).
Compare covariance and log variance recentered at reference means.
For inverse outputs evaluate independently integrated population
CDF/SF at the actual sampled inverse against prescribed level,
with analogous probability tolerance using influence at the true
inverse; refuse indeterminate precision if tolerance spans a
probability boundary. At-expected-parameter quantile and reciprocal
expected AEP must match independent plug-in at actual sampled
means/probabilities, with tolerance 3e-7*(1+abs(plug-in)); the
underlying mean checks separately bound the inputs. Preserve each
seed, admitted and undefined output, mismatch, support/refusal,
available partial receipt and versions. No relaxations.

Use focused hosted Python 3.11 quality/test then 3.14 exact-head
qualification; review separate from CI. Coordinator owns combined
full quality/build/installed/platform gates. Keep validation-only
branches out of integration; no merge/release authorization.

## Actual reference-only receipt

The specification was frozen at e3aca1f37e4136fc78d4b69b4941b609f140cb38.
The initial reference run
[46399087574](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46399087574)
passed all three GP reference cases but failed Gumbel design-inverse
refinement (largest inverse change 0.001595). It also exposed two
private test-helper typing diagnostics and a formatter diagnostic.
No Toolkit sampler was executed. Before sampling, subdivided the
Gumbel outer scale-innovation axis into fixed two-unit panels,
retaining the original 96/128 node orders per panel and conditional
location integration, extents, all four cases and all criteria.
GP support and indicator subdivisions were unchanged.

[Corrected reference-only run 46399364973](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46399364973/job/141781500492)
verified source 324d3476027f71251549d4752cc275e3286a667c,
tree 8e71ea58b988760f44e83d5f79c18dca4dfcd784; pinned Ruff,
format and strict Pyright passed. All four reference cases passed,
including the original midpoint scalar crosscheck. CPython 3.11.18,
NumPy 2.4.6, SciPy 1.16.3.

| Case | Raw normalizer | Max absolute refinement difference | Max relative influence difference |
| --- | ---: | ---: | ---: |
| Gumbel | .026274211047392124 | 9.682e-14 | 3.079e-14 |
| GP positive | .0013480742934333773 | 2.452e-13 | 8.369e-13 |
| GP zero | .001740555107131027 | 1.493e-13 | 5.010e-13 |
| GP negative | .0022930701104791713 | 1.191e-13 | 2.750e-13 |

Largest coarse normalized omitted-tail bound 6.816e-12.
The complete 65 reference quantities and both refinements are frozen in
tests/issue13_additional_reference_v1.json (commit
a63b08eb3a3c1aec0bd0c8aa5a1c9e8171896682), before actual sampler
execution. Reference refinements and independent scalar agreement
are numerical screens, not certified quadrature intervals.

Reproduce:

```console
python -m pytest -q tests/test_issue13_additional_family.py
```

Retain ISSUE13_ADDITIONAL_RECEIPT records. Combined full-tree
acceptance remains separate; validation-only branches must not merge.

## Routine test runtime reassessment (2 December 2026)

After the bounded-shape test simplification, apply the same distinction to the
four Gumbel/GP comparators. The prior all-test Windows run 46799819786 spent
15.02 s in the Gumbel case and 8.48 s in the negative-shape GP case. The
original independent targets, both refinements and influence coefficients were
already generated before sampling. Routine regression uses those unchanged
frozen values and one live refined grid (radius 16, order 128); evidence and
its influence must agree with the frozen values. Independent population CDF/SF
at actual sampled design, predictive and period inverses still use the same
refined quadrature and support subdivisions. All four cases, both seeds,
draw counts, scalar and inverse comparisons, undefined moments and support
criteria are unchanged. The original WP06 scalar crosscheck remains in
explicit reference requalification and its ordinary tests are untouched.

Use `python -m pytest -q tests/test_issue13_additional_family.py --durations=4`
for regression. Use `python -m tests.test_issue13_additional_family` to
reconstruct both refinements and reverify the frozen fixture when the oracle,
case or relevant numerical library changes, or when investigating a discrepancy.
Neither command rewrites reference values. Receipts distinguish immutable targets
from live inverse comparisons and record reference setup and sampling/comparison
elapsed seconds. Execute ordinary CI on the owning implementation PR; no
validation-only PR or separate automatic workflow is needed.
