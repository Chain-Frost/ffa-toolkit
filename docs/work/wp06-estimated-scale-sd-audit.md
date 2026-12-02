# Opt-in centered log10 design SD precision audit

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

**Acceptance update (29 November 2026):** #54 was accepted via [#55](https://github.com/Chain-Frost/ffa-toolkit/pull/55) at `b17c0ef1e17305e72c5b355fad7c1c4984ee8367` (bounded conditional centered log10 SD audit). Earlier candidate narrative and receipts remain historical evidence. Installed controls and broader inverse-output qualification remain #5 work.

Refs #5. This candidate is stacked on #49's integrated reference
head `22a97a37bda81a6a27df87a0a13628623aea9822`, based on the accepted
precision group #53. It does not change #49's reference implementation,
the existing fixed-scale or reflected routes, or installed controls.

## Fixed center and estimand

For each requested p, use the finite natural-log ratio centering
constant c chosen before all stochastic streams. Choose the prior
location plus the binary64 Normal score times the exponential of
the prior log-scale mean. At p=1/2 use the prior location directly.
If the preferred center is not representable, use the finite prior
location. This is only an arithmetic offset: all finite c give the
same population variance. It is not an estimated posterior moment,
a truncated model or a modification of the supplied prior.

The deterministic reference identity records the exact stored c,
p and each centered integrand, H=mu+Phi^-1(p)exp(eta)-c and H squared.
The score is certified using #45 and the reference grid/tails use #49.
The full Gaussian likelihood tilt supplies a finite posterior fourth
moment of H. With a finite normalized target/proposal ratio bound,
E_g[(pi/g)^2 H^4] <= exp(cap) E_pi[H^4], so the scalar SNIS second
moments for both H and H squared are finite. This is a sufficient
asymptotic condition, not a finite-sample error guarantee.

Every stream evaluates both centered integrands at the actual draws.
The sample SD uses a stable weighted variance about its own weighted
mean of H, divided by ln(10); it does not subtract large raw second
moments. The reference and two stochastic scalar checks use the
same fixed c, in natural-log units. Their identity is retained in
the bound reference record. No extra primary-dependent grid or
new adaptive stopping occurs. The reference discharge cancels
from SD, unlike the mean of log10 design discharge.

## Acceptance

The primary absolute-tolerance window is in log10 discharge units.
It must contain the entire independently enclosed SD reference.
Each audit stream checks the full centered first and second
moment reference intervals against its two scalar integration
intervals, using the existing centered contribution resolution.
The second-moment stochastic interval is intersected with the
known nonnegative support; a nonpositive upper endpoint refuses
that transformation. Propagate the full simultaneous interval
rectangle by the directed #49 variance and log-base transform,
then round the resulting finite binary64 SD endpoints outward.
Zero remains a valid lower endpoint. The entire transformed
interval and replicate estimate must fit inside the primary
window. Straddling reference enclosures remain indeterminate;
disjoint evidence or a failed window is not a pass. Retain partial
scalar diagnostics on exceptions, and every scheduled stream.
Unresolved reference, nonfinite or lost contributions and zero
sample variance cannot produce a conditional pass. Preserve
divergent upper raw design-discharge means as undefined.

The opt-in route reserves 12 scalar evaluations per draw (two
centered moments plus stable empirical variance and audit work),
8 fixed evaluations per stream (center/score and transforms,
including the initial center preparation), and four one-sided
bounds per audit stream for the two moments. The deterministic
cell budget separately reserves the certified Normal inverse and
tail terms for each reference. Existing output reservations and
the conservative subnormal alpha allocation are unchanged.

## Independent regression calculation

Reuse the single-left-censor model with reference discharge 2,
independent Gaussian priors mu~N(0,1/1024), eta~N(0,1/256),
proposal equal to prior. Fixed synthetic test plan: seeds
51/52/53, 40 draws each, alpha=0.001, existing side-resolution
controls, p=0.2,0.5,0.9 and absolute tolerance 0.08 log10 units.
Reference extent 6, dyadic level 2, 2304 cells and 19,413 cell
terms. Preflight reserves 4,392 scalar evaluations and 24
one-sided bounds. The synthetic tolerance is a regression criterion,
not a recommendation for engineering use.

An independent conditional integral uses the fact that the
posterior eta marginal is unchanged by this single left censor:
normalizer 1/2 at every eta. If v=Var(mu) and s=exp(eta),
E[mu|eta,censor]=-2v/sqrt(2*pi*(v+s^2)) and
E[mu^2|eta,censor]=v. With c=z, obtain
A=E[mu]+z(E[s]-1) and
B=v+2z E[mu(s-1)]+z^2 E[(s-1)^2].
Independent SciPy integration over +/-12 eta standard deviations
and tensor Gauss-Hermite quadrature at orders 64,96,128 agreed
within 4.1e-16 absolute across all nine outputs:

| p | E[H] | E[H^2] | SD(log10 Q) |
| ---: | ---: | ---: | ---: |
| 0.2 | -0.0024257183395449645 | 0.0037598732977766106 | 0.026609138869401954 |
| 0.5 | -0.000780320557008706 | 0.0009765625 | 0.013567470827984521 |
| 0.9 | 0.0017251558022332114 | 0.007439965209341962 | 0.037452678472623686 |

Separate local binary64 cell-range integration gave second
moment intervals approximately [0.0028350,0.0053147],
[0.00079573,0.00120094] and [0.0057010,0.0105001].
Independent CPython Random Gaussian streams with the specified
seed/draw counts gave seed 53 upper second-moment integration
endpoints 0.00483863, 0.00117016 and 0.0204990 respectively.
Thus the first two references straddle seed 53's integration
interval, while the third lies inside it. All transformed
SD reference and replicate intervals fit the primary windows.
The regression requires the first two outputs to remain
indeterminate and the third to conditionally pass. A finite
reference and apparently adequate draws do not suffice by
themselves. The actual production sampler regression and all
repository checks remain pending; this independent calculation
did not execute repository code.

## Qualification and limits

This draft extends only the internal opt-in audit. Complete
Python 3.11 and 3.14 qualification, actual reference/replicate
regression execution, pinned quality/build/installed checks,
and independent mathematical/software review are still
required on the integrated tree. No universal SD precision
tolerance or native compatibility is claimed. Practical
tighter enclosures, finite lower raw design means, general
inverse endpoints, adaptive stopping and installed controls
remain outstanding. Keep #5 open. No merge or release.
