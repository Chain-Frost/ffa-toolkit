# Issue #13 — frozen installed exposure/rating posterior comparison

Refs #13, #1. Workstream F. Separate test-only increment based on the verified
combined candidate #70, 8ab8d2eb6fa76eb37b954c5b23f895387a12c08b. Do not
delay #70 or #71 integration, modify their accepted heads, or change production
model/precision/report code. No restricted data, new dependency or native claim.

## Frozen input laws and settings

Use these two existing original synthetic installed examples (Git blob IDs):
- classified-exposure.json 955d0266db8324198210153da2a4dd09e3fdf0f1,
  classified-exposure-settings.json 6544636c178f49acc55525f3030b3bc58dc61e20.
- bayesian-shared-rating-ams.csv a3cea6983544866c8e48172a503ffbe72192217d,
  bayesian-shared-rating-settings.json 8f1de8b331c3724a5b474b808b490747f7c1ee17.

Run each actual CLI path with the exact input bytes and source hash, changing only
the existing settings' outputs to design F=.9, posterior interval mass .8 and
the existing fixed discharge, and the random seed to 51 or 87. Preserve the
original Gaussian prior/proposal, budgets and weight gates. Canonical derivative
settings JSON uses sorted keys and compact separators, UTF-8, no NaN.
Keep all four streams and report exact derivative hashes. No adaptive sampling
or change to tolerances after inspecting results.

Exposure: R=10 m3/s, sigma=1, mu~N(0,1), prior proposal; N=1600, ESS>=100,
max weight .01. Four exact systematic flows (13,8,6,3), historical labelled
15, two counted nonexceedances and three other historical nonexceedances,
all at threshold 10. Ten disjoint monitored years. With independent annual
maxima, raw likelihood is product of phi(log(q/R)-mu)/q for all five exact
flows, multiplied by Phi(-mu)^5; both count multiplicities equal one.
Gaps outside declared years add no exposure. Fixed probability query q=10.

Rating: R=1, sigma=exp(-.5108256237659907)=.6 (stored log-scale),
mu~N(.1,.64), prior proposal; N=4000, ESS>=1000, max weight .002.
Three measured flows (1.2214027581601699,2.225540928492468,
.9048374180359595), years 2001/02 in epoch A, 2003 in B.
Measurement is measured Q=true Q*exp(e_epoch). Joint scenario 1: weight .35,
(e_A,e_B)=(-.35,.1); scenario 2: weight .65, (.45,-.3). Marginal likelihood
is the sum over the TWO JOINT scenarios of the product of all three raw
densities phi((log(q/R)-e-mu)/sigma)/(sigma*q). Do not multiply per-record
scenario marginals. Prediction is for TRUE future discharge, with no rating
measurement error. Fixed probability query q=2. Both models use untruncated
Gaussian priors in named mu=mean log(Q/R), parameter Jacobian one.

## Reference and sampled criteria

Use original prior standardized coordinate z. Divide likelihood by the
mu-independent product of exact-density normalization/Jacobian constants;
remaining L(z) is in [0,1]. This does not change the posterior or SNIS
influence coefficients. Independent integration via adaptive scalar Normal-
weighted quadrature at extent 14/16, epsabs 2e-11 / 2e-12, epsrel same;
split at every indicator threshold. Cross-check frozen independently
calculated Legendre references (128/256 nodes per smooth segment).
Rating additionally permits exact conjugate Gaussian mixture: each fixed
scenario multiplies the prior by three Normal likelihoods, with common
posterior variance 1/(1/.64+3/.6^2) and scenario-specific posterior means;
the scenario's posterior weight is proportional to its prior scenario
weight times integrated likelihood (NOT its original .35/.65). Predictive
log-flow is the mixture of these location Normals convolved with N(0,.6^2).
Cross-check means/variance, design summaries and probability/predictive
inverses from this mixture. No production likelihood or output code in oracle.

Design Q_p=R exp(mu+sigma Phi^-1(.9)). Compare parameter mean/variance,
expected-coordinate Q, posterior mean Q, median and .1/.9 design limits,
predictive inverse, log10 design mean/SD, expected F and direct AEP at fixed q,
return period 1/E[AEP], and .1/.9 posterior limits of 1/S(q|mu).
Return-period random variable decreases with mu: CDF at T>1 equals posterior
SF at log(q/R)+sigma Phi^-1(1/T). Do not estimate a mean return period.
All compared scalars are finite for these models. For fixed-scale lognormal
log-design mean/variance follow affine transform of mu; compare actual report
values, not oracle transformations substituted for production values.

Conservative scalar/indicator influence envelope on omitted Gaussian tails
1e6 exp(4 abs(z)), as in #61, applies to these bounded likelihood factors,
coordinate moments and lower-order exponentials (reference centers <1000).
Bound omitted normalizer/numerator errors by 2e6 exp(8) SF(radius-4), divide
by appropriate Z power (require /Z^2 <5e-8). Refinement/reference agreement
5e-8*(1+abs(value)); coefficient agreement 1e-6*(1+abs(coefficient)).
For scalar h use V=E_prior[L^2*(h-E_pi h)^2]/Z^2 and tolerance
6 sqrt(V/N)+5e-8*(1+abs(reference)); centered variance uses sample variance
plus squared sample-minus-reference mean. Inverse comparisons evaluate
the independent population probability at the actual reported inverse,
using the influence coefficient at the population inverse for its
probability tolerance; indeterminate if tolerance reaches probability
boundary. Expected-parameter design and reciprocal expected AEP must
match independent plug-in identity at sampled mean/AEP and full transformed
scalar tolerance interval. These are synthetic numerical regression screens,
not engineering uncertainty bounds or precision admission.

Validate the report's units, meaning, non-exceedance/AEP identity, fixed
discharge, posterior mass, lower/upper and moment-kind labels, true-discharge
rating setting, unassessed precision, input/settings SHA-256, exact byte
snapshots and unqualified native status. All 13 canonical result rows and
parameter mean/SD must be checked per stream; no favourable-case filtering.
Record full actual and reference values, influence coefficients, error/
tolerance and all failures, Python/NumPy/SciPy versions and checkout.
Use focused hosted 3.11 then 3.14 checks, no duplicate combined full suite.
No production merge or publication authorization.

## Independent reference-only receipt and reproduction

Before any Toolkit sampler execution, the independent Legendre reference
calculation (Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0) was checked at 128/256
nodes per smooth segment. An initial unsplit calculation did not resolve
influence coefficients to the frozen criterion (maximum differences
0.05718 for exposure and 4.73e-6 for rating). Before sampling, subdivided
the standard Normal integration box at even integer coordinates (panels
at most two units wide) and at any indicator threshold, retaining both
orders, extents and all numerical criteria. Refined maximum differences:
5.55e-13 exposure, 4.67e-14 rating. Maximum normalized omitted-tail bound
1.31e-10. No change to model, seeds, output targets or acceptance criteria.
The resulting immutable values and coefficients are retained in
tests/issue13_installed_reference_v1.json (commit
5e021e5154571e5e924276ae0bb4cb4392748d22). This is a reference-only receipt,
not a production comparison pass. The separately implemented adaptive
scalar oracle checks those values and the conjugate rating mixture before
invoking the actual CLI. Reproduce from an editable installed checkout:

```console
python -m pytest -q tests/test_issue13_installed_exposure_rating.py
```

Retain ISSUE13_INSTALLED_RECEIPT records and exact checkout identity. This
additional comparison does not replace #70's clean-wheel qualification or
#61/#71; only new focused tests are run at the separate endpoints.
