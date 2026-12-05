# Issue #13 — matched posterior comparator, frozen increment 1

Refs #13, #1. Workstream F. Baseline b17c0ef1e17305e72c5b355fad7c1c4984ee8367.
This is a synthetic independent mathematical comparison, not a reconstruction of
Lerat and Vaze's fitting runs or native Flike. Keep all case IDs, both fixed streams
and all nonpasses; no selection after seeing samples. No archive rows, third-party
implementation, additional dependency or production changes.

## Inventory and scope

- The existing pyflood2022 source audit, deterministic fit matrix and archived
  identity audit are retained. Prior bounds, jackknife settings, censor percentile
  interpolation/ties, exact fitted-run/publication correspondence and reuse rights
  remain unresolved.
- tests/test_wp06_lognormal_posterior.py and test_wp06_importance_precision.py
  already verify conjugate exact fixed-SD and classified/censored lognormal routes.
  test_estimated_scale_reference.py and the WP06 work notes give independent
  correlated-Gaussian/tilted references; tests/test_estimated_scale_transforms.py
  and test_estimated_scale_log_moments.py cover selected transformations/moments.
- test_wp06_family_posterior.py tests fixed-shape GEV/LP3 density, support and
  selected scalar expectations; test_wp06_shape_reference.py uses 3D independent
  quadrature for bounded estimated shape; test_wp06_additional_posterior.py covers
  Gumbel and GP, including scalar means and support. These are existing component
  references, not fresh results for this matrix. The new increment extends the
  one-dimensional comparisons to all the distinct design outputs, with a common
  independent normalization, influence calculation and retained per-stream receipt.
- Later increments: estimated-scale/shape joint inverse outputs and tail/moment
  admission, Gumbel, grouped exposure (#9), shared rating (#10), installed adapter
  replay (#5/#8) and admitted external cohorts. Do not describe these as tested by
  this increment. Agent C owns production precision; A/B/D own bindings and reports;
  G owns private/native evidence.

## Frozen model matrix

Q is in m3/s, calendar-year systematic maxima, no exposure groups or threshold
mixture. LN/LP3 use reference r=2 and Y=ln(Q/2). Raw GEV/GP use no reference.
The following included records are declared in either raw flow or log flow Y,
as indicated. Except exact-only LN, each has four years 2000–2003:
exact 0.2, left <=0.8, right >-0.2, interval (-0.3,1.1] in the listed
coordinate system. Raw-flow cases add 3 to all these values, giving exact 3.2,
left <=3.8, right >2.8, interval (2.7,4.1]. Include year 2004 missing and 2005
excluded (zero), neither contributing a likelihood. Exact-only LN has two
exact log flows -0.4, 0.5 in 2000–2001; no other rows.

| ID | Model / fixed parameters | Free source coordinate prior (mean, SD) | Support with positive likelihood |
| --- | --- | --- | --- |
| ln-exact | LN log-SD=0 | mu (0, 0.5) | R |
| ln-censored | LN log-SD=0 | mu (0, 0.5) | R |
| gev-positive | GEV EVT xi=+0.5, log-scale=0 | location (3, 0.75) | location <5.2 |
| gev-negative | GEV EVT xi=-0.5, log-scale=0 | location (3, 0.75) | location >1.2 |
| lp3-positive | LP3 skew=+1, log-SD=0 | mu (0, 0.75) | mu <2.2 |
| lp3-negative | LP3 skew=-1, log-SD=0 | mu (0, 0.75) | mu >-1.8 |
| gp-negative | GP fixed location 1, EVT xi=-0.5 | eta=ln(scale) (ln(1.5), 0.4) | eta >ln(1.1) |

The Gaussian priors are normalized on R in the exact listed source
coordinate, not flat in raw scale, discharge, or physical SD; parameter
Jacobian is one in these coordinates. GP scale is exp(eta), so a
density in scale would be prior(ln(scale))/scale. No artificial parameter
truncation. Proposal is the exact same Gaussian prior with independent
draws, not curvature or a substituted posterior. Fixed budgets: 3,200
draws per stream, seeds 51 and 87, minimum ESS 300, maximum weight 0.03.
Any weight failure is a refusal, not a pass or reason to rerun with a new seed.

## Independent laws and likelihood

LN Y~N(mu,1): raw density phi(Y-mu)/Q. LP3 Y=mu+g*(G-4)/2,
G~Gamma(4,1), g=+/-1. Reflected CDF/SF for negative skew; raw density
2*gamma_pdf(4,x)/Q for x=4+2*(Y-mu)/g>0, zero otherwise.
GEV: t=1+xi*(Q-location), A=t^(-1/xi), F=exp(-A),
S=-expm1(-A), f=A*F/t inside support; use zero density and the appropriate
CDF/SF limit outside. GP: t=1-0.5*(Q-1)/exp(eta), F=1-t^2,
S=t^2, f=t/exp(eta) inside support, with support limits outside.
Exact rows multiply raw density, left F, right S and interval
F(upper)-F(lower) (equivalently S(lower)-S(upper)); missing/excluded
contribute one. This is a likelihood for explicitly classified observations,
not a procedure for selecting a percentile threshold.

Design F=0.99; credible mass 0.8 (posterior probabilities 0.1 and 0.9).
Fixed discharge x=2*exp(1) for log laws or 4 for raw laws. All conditional
quantile functions are strictly increasing in the single free coordinate.
Use Normal quantile, Gamma quantile/reflection, GEV inverse and GP inverse
from the defining laws. Expected-parameter design, posterior mean/median
design, lower/upper posterior design limits, expected F and direct AEP,
predictive design, parameter mean/variance, and admitted mean/SD of
log10(design) are distinct. In gev-positive, arbitrarily low locations
retain positive posterior density, so log10(design) is not a real random
variable almost surely. Explicitly withhold those moments; this is not
an automatic production-domain classifier test. Other log moments and
all raw mean quantiles exist in this bounded matrix. For the exact LN
case use the analytic posterior N(m,v), v=1/(4+2), m=(0.5-0.4)*v,
and predictive log-flow N(m,1+v) as independent crosschecks. The
raw design mean is 2*exp(m+Phi^-1(0.99)+v/2), log10 mean/SD follow
the affine Normal transform.

## Predeclared accuracy criteria

Write z=(theta-prior_mean)/prior_SD; W(z)=likelihood, Z=E_phi W.
The prior-proposal identity gives the independent normalized density
phi(z) W/Z. Adaptive scalar quadrature with Gaussian weight, explicit
breakpoints at observation support boundaries and indicator thresholds,
radii 14 and 16, absolute/relative quadrature error targets 2e-11 and
2e-12 respectively. The two independently refined numerical results
must agree within 5e-8*(1+abs(reference)); estimated integration error
must be within that budget after normalization; influence coefficients
must agree within 1e-6*(1+abs(coefficient)). These are numerical
crosschecks, not certified quadrature intervals. W<=1 for these particular
observations: fixed-scale density maxima are <1 at their exact flows,
GP scale is >1.1 whenever W>0, censor factors <=1.
For the relevant integrands including centered squares and influence
numerators, a conservative envelope 1e6*exp(4*abs(z)) dominates beyond
14 in these cases (linear locations, exp(0.75*z) or slower quantiles,
logarithmic moments on positive support). Its omitted standard-Normal
integral is <=2e6*exp(8)*SF(radius-4); divide by the appropriate power
of Z for normalized references. Require that bound <5e-8 for the
normalizer/normalized expectations and variance coefficients. No
truncated posterior is substituted. Reference comparisons and integration
error estimates must be recorded before sampling.

For each scalar H the independent SNIS influence coefficient is
V=E_phi[W^2*(H-E_pi H)^2]/Z^2. Each stream must satisfy
abs(sample-reference)<=6*sqrt(V/3200)+reference numerical budget.
These are fixed asymptotic numerical regression screens, not guaranteed
confidence intervals or engineering uncertainty limits. Variance and log
SD compare centered-square expectation by adding the squared difference
between sampled and reference means to the sampled variance.
Expected-parameter design uses the interval obtained by applying the
independent increasing quantile function to the parameter mean ± its
scalar tolerance; verify its plug-in identity independently at the
sampled mean as well.

For posterior quantile median and credible endpoints, use the independent
indicator H=1(q_F(theta)<=q_ref). For predictive inverse use H=S(q_ref|theta)
and the target survival 0.01. Calculate the reference inverse, its
influence variance at that inverse, and use probability-space bounds:
the independent probability at the actual sampled inverse must be
within the corresponding 6-SE plus numerical budget of the target.
If the probability tolerance extends outside (0,1), mark indeterminate,
not pass. Also retain inverse references and actual discharge quantities;
posterior interval width is not the Monte Carlo error. Use the
predeclared support thresholds to check every generated draw: impossible
likelihood must be -infinity, not silently discarded. Numerical zero
weights on positive mathematical support are recorded separately.
Record reference values, refinement differences, quadrature errors,
coefficient/tolerance, actual outputs, deviations, ESS, maximum weight,
support rejections, and any refusals/errors for both streams; record
Python, NumPy, SciPy, package and commit identity. Use full precision
machine-readable values; aggregate synthetic receipts only.

Source basis: ARR Book 3 Chapter 2 sections 2.5 and 2.6.3.6–7;
Kuczera (1999), doi:10.1029/1999WR900012; ratio-estimator influence
formula derived in docs/wp06-output-precision.md (Owen ch.9).
See docs/methods/quantile-estimands.md and
docs/methods/importance-sampling-reference.md. No native settings
inferred; no universal engineering tolerance or qualification claim.

## Reproduction and reference-only receipt

From an editable checkout with the pinned development dependencies:

```console
git rev-parse HEAD
python -m pytest -q tests/test_issue13_posterior_comparator.py
python -m ruff check .
python -m ruff format --check .
python -m pyright
python -m pytest
python -m build
python scripts/verify_distribution.py dist
python scripts/smoke_installed.py dist
git diff --check
```

The seven parametrized tests invoke the real independent importance sampler
with the declared production likelihood bindings and the actual Bayesian output
functions. The independent oracle is never used to supply particles or
production weights. Each emits an ISSUE13_RECEIPT JSON object with complete
reference and per-seed outcomes, even on a case failure. Retain the exact
checkout SHA (GitHub Actions exposes the merge-test SHA), software versions,
and output lines. The test file and reference data are outside distributions.

The immutable tests/issue13_reference_v1.json was produced separately **before
Toolkit execution**, using Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0. Independent
vector Gauss-Legendre quadrature used 128 nodes per segment over [-14,14] and
256 over [-16,16], splitting the same mathematical support and indicator
boundaries, with Brent inversions. For each segment [a,b], map nodes by
(a+b)/2+(b-a)*node/2 and multiply weights by (b-a)/2 times the standard
Normal density, W (or W squared for the influence numerator) and integrand.
Normalize only after summing all segments. The maximum absolute change
across the seven cases and all reference quantities was 2.96e-12; the
maximum change in an influence coefficient was 2.28e-12. The largest
radius-14 omitted-tail bound divided by Z squared was 6.83e-10 (GP).
These are independent reference-only results, not actual sampled-posterior
passes. The independent adaptive calculation can be explicitly re-run to check every
retained reference and coefficient without invoking the sampler. No comparison tolerance,
case or seed was altered in response to these values.

Initial implementation is a bounded incremental #13 candidate, not full
external validation or native acceptance. Do not mark #13 complete:
estimated-scale/shape, divergent raw-moment cases, historical/grouped and
rating-error comparisons and external fitting provenance remain outstanding.

## Routine test runtime reassessment (2 December 2026)

The seven one-coordinate comparator tests no longer reconstruct all scalar and
inverse targets using two adaptive quadratures before each sampler run. The
verified independent Legendre fixture is immutable. Use its reference values
and influence coefficients, retain the independent analytic conjugate checks,
validate the live refined normalizer against the frozen reference, and retain
all normalized quadrature-error and omitted-tail checks for the population
CDF/SF evaluated at each actual sampled inverse. No new acceptance tolerance,
reference value, case, seed, draw-count or support change. The frozen plugin
reference and live plugin identity remain separately checked. The test receipt
identifies the frozen reference provenance and live error indicators and
measures reference setup and sampling/comparison elapsed seconds.

Use `python -m pytest -q tests/test_issue13_posterior_comparator.py --durations=7`
for routine regression. Use `python -m tests.test_issue13_posterior_comparator`
to requalify the original adaptive coarse/refined integration against the
independent frozen Legendre fixture when the oracle, case or relevant numerical
library changes, or to investigate a discrepancy. It retains all existing
reference reconstruction and comparison criteria and never rewrites the
fixture or invokes the production sampler. Record any such deliberate
requalification on its owning implementation PR, not a separate PR.
