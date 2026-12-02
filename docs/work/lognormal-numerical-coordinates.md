# Scalar lognormal numerical coordinates

**Historical numerical investigation.** The directed enclosures and extreme-range controls below
describe earlier implementations; the #104 library-first repair supersedes their general use.
Preserve original reproductions, sources and practical accuracy regressions. See the
[current numerical policy](library-first-numerics.md) and #96 for accepted disposition.

Assignment Q reproduced [#96](https://github.com/Chain-Frost/ffa-toolkit/issues/96) on
`163ca0604cb1473a5cda13c41b93cb4e52712ab4`. Final paired Ubuntu 3.11.15 wheels use
`c06a30f4b6f2d221df5be0e757faa880ff13328b` after [#103](https://github.com/Chain-Frost/ffa-toolkit/pull/103)
so both arms include the exact empirical mass comparison from #100. NumPy 2.4.6 and SciPy 1.16.3
were identical. All data in these runs are synthetic.

## Coordinates and independent checks

For each exact binary64 Q, R, mu and eta, use z = (ln(Q/R) − mu)/exp(eta).
The two Normal probabilities are erfc(∓z/√2)/2. The log density on discharge is
−z²/2 − ln(2π)/2 − eta − ln(Q). The inverse at F is R exp(mu + exp(eta) √2 erf⁻¹(2F−1)).
The supplied SF argument uses the negated score. Compute the median directly at zero score.
These definitions follow the [NIST lognormal law](https://www.itl.nist.gov/div898/handbook/eda/section3/eda3669.htm)
and [ARR Book 3, chapter 2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf).

Before modifying the kernel, freeze both tails, their logarithms and density from mpmath 1.4.1
at 440 decimal digits with exact float inputs. For the six test vectors require eight binary64
spacings in the Normal tails and log tails, one spacing for the representable subnormal tails and
two in log density. Those checks distinguish Normal special-function error from coordinate loss.
Require exact rounded median keys for six reference/mean pairs. Eleven of these twelve tests
failed on the original implementation. These thresholds apply to these regression vectors.

| Inputs | Quantity | Baseline | Independent target |
| --- | --- | ---: | ---: |
| R=100, Q=successor(R), mu=0, eta=ln(1e−16) | F | 0.5 | 0.9223540434499200 |
| R=1e100, Q=successor(R), same parameters | S | 0.5 | 0.02602808856609874 |
| R=1, Q=2, mu=binary64 ln(2), same eta | F | 0.5 | 0.5916939757887646 |
| R=1, Q=1, mu=least subnormal, eta=−745.05 | F | 0.15865525393145707 | 0.032862173331794635 |
| R=1, Q=1, mu=38, eta=0 | F | 0 | 2.88542835e−316 |
| R=1e100, mu=0 | Median | R + 57 spacings | R |
| R=1, mu=−745.05 | Median | 0 | least positive binary64 |

Directed Decimal subtraction/division enclose the complete forward coordinate from the logarithms
and exp(eta). The binary64 value is accepted when both bounds round identically. This avoids a
ratio overflow for R equal to the least subnormal and Q=1e308. A near-unity log1p alone fails the
Q=2 example because rounding ln(2) before subtracting mu destroys its residual. Correct rounding
of the [Decimal transcendental functions](https://docs.python.org/3/library/decimal.html)
allows neighbouring decimals to bound their exact values. Cache sizes and refinement depth are
finite. They affect neither the integrated likelihood nor the work reservations.

For the inverse, first refine SciPy's Normal score by Newton iteration against the integrated
Gaussian power series. Term k+1 divided by term k equals
−x²(2k+1)/(2(k+1)(2k+3)). Once terms decrease, the first omitted absolute term bounds the
alternating-series truncation error. The independent arithmetic-geometric mean supplies π at
working precision. The extra decimal digits cover both growth of intermediate terms and
subtraction from one half in the smaller tail. This score is numerically checked, not an interval
certificate. Directed fusion of scale, supplied score and location then bounds R exp(t) before
rounding. At t outside ±1500 every finite positive binary64 R gives the same discharge saturation
in its respective direction. The interior calculation includes subnormals. See
[NIST DLMF 7.6.1](https://dlmf.nist.gov/7.6.E1) and [Brent's original AGM paper](https://maths-people.anu.edu.au/~brent/pub/pub028.html).

A 750-digit inverse-erf comparison of 40 probabilities included both neighbours of one half,
the predecessor of one and the least positive binary64. Maximum relative score discrepancy was
1.20e−359. With Python Random seed 9601, 1,200 forward coordinates and 300 mixed-scale inverse
cases matched exact discharge/coordinate keys. Flows and references spanned binary exponents
−1010 to 1010. Every third flow was adjacent to its reference, two thirds of means were rounded
from the reference log-ratio, and eta ranged from −745 to 709. For the inverse, alternate
cancellation of the score term with mu and independently chosen locations. Convert the independent
multiprecision result through at least 155 decimal digits for the final float, as a direct
mpmath-to-float conversion double-rounded one subnormal coordinate. Comparison with exact dyadic
neighbours put the candidate 0.457 spacings from the real value and the double-rounded value
0.543 spacings away. This finite experiment does not prove correctly rounded Normal probabilities
or inverse scores over all inputs.

## Installed reachability and precision

Use the bundled fixed settings with precision `not_assessed`, annual observations R and its
successor, prior mean zero, variance 1e−32, fixed eta=ln(1e−16), proposal coordinate scale
1e−12 and gamma 2.05. Request F=0.5/0.75 and the successor discharge. Keep the original
seed 51, 1,800 draws, weight gates and curator-supplied settings otherwise. Both installed
wheels refuse the variant with proposal coordinate scale 1e−16 before evaluation.

| Installed output | Baseline | Candidate |
| --- | ---: | ---: |
| Expected AEP at successor of 100 | 0.5043008981803637 | 0.20747158040546002 |
| Expected AEP at successor of 1e100 | 0.5043008981803637 | 0.1317634270847462 |
| Posterior-predictive median at R=1e100 | 1.0000000000000253e100 | 1.0000000000000002e100 |
| Median at expected parameters with R=1, tight prior near −745.05 | 0 | 5e−324 |

The tight-prior row uses two observed flows of 5e−324, known eta zero, prior/start −745.05,
prior variance 1e−10 and proposal scale 1e−5. Two log-moment rows now resolve since all conditional
median discharges are positive. The generic weighted mean still rounds each product w*q to zero
for this example, an independent reduction issue. The empirical median and limits are 5e−324.

Independent conjugate completion of the square at R=100 gives posterior mean
4.736951571734012e−17, variance 3.333333333333318e−33 and predictive AEP 0.20597579921906758.
The finite seed-51 estimate above represents the sampled probability. Three equal-weight mixture
inverse regressions compare the first binary64 crossing against independent 120-digit direct
tail evaluations at R=1e100, mu=0 and the two scales eta=ln(1e−16)/ln(1e−12). F=0.25, 0.75
and 0.9 select discharges one spacing below, two above and 4,333 above R, respectively. Existing
all-draw validation includes an invalid zero-weight component.

For byte-identical inputs from the six bundled synthetic fits, compare the same quantity
identities, precision states and numeric rows. The maximum of |new−old|/max(1,|old|) was
9.27e−16 (fixed), 2.06e−11 (estimated), 7.45e−12 (censored), 2.78e−16 (shared rating),
2.82e−15 (classified exposure) and 4.13e−16 (estimated precision). The first three fits
reconstruct curvature from scalar likelihood differences, so fitted draws can move even with
identical random streams. The fixed precision ledger retained conditional pass, seeds 51/52/53
and 21,600 evaluations; the estimated precision example retained overall undefined, the same
three seeds and 5,514 evaluations. Every precision row retained its disposition.

Three alternating installed-wheel pairs on this WSL2 workstation gave median wall times of
1.812 / 1.379 s for the fixed example, 2.193 / 4.444 s for estimated scale and 2.515 / 2.547 s
for the estimated precision example (base / candidate). The estimated-scale slowdown is material.
The candidate performed 720,225 centered-coordinate evaluations in a separately profiled run;
the directed operations dominate this cost. These are workflow-specific timings under concurrent
local workstation use. Wider batching remains deferred.

## Consumers and limits

Annual exact and censored likelihoods, historical exposure and the conditional rating likelihood
delegate density and log tails to the same lognormal kernel. Missing and excluded years have no
new contributions. Rating uses the original joint scenario sum outside the conditional epoch
products, and predictions remain on the true-flow frame. The separate measured-to-true wrapper
rounds Q exp(−offset) *before* the underlying kernel. At Q=R=100, mu=0, eta=ln(1e−16), offset
5e−17, that preprocessing erases a half-SD shift. This requires coordination with the rating
workstream. The supplied-prior and recorded-Jacobian rules keep their existing interpretation.

The independent fixed-scale exact-record reference now forms log(Q/R), posterior moments and
predictive discharges from the original inputs at higher precision. Saturated-probability,
representability, ratio and work gates remain applicable. Estimated-scale and fixed-censor
directed reference integrators, their reservations, reflection tests and return-period indicators
already enclose the original inputs. The precision sample transforms also retain the original
reference during centering. In the estimated-scale SD audit, subtract the fixed center from the
location before adding the scale contribution. For two equal-weight particles with location
and center both 100, eta equal to −270 and −271, and F=0.75, this preserves residuals of
3.71078e−118 and 1.36512e−118. Forming each design value before subtracting 100 rounded both
residuals to zero at 96 decimal digits. The two-particle SD regression uses independent
200-digit values for the residuals and their absolute difference divided by 2 ln(10).
GP and LP3 support certificates and empirical quantile selection
have separate mathematical contracts. There is no array implementation or new scientific
or native admission from this work.

## Unchanged-reference identity correction

The independent review of PR #111 at `d095482ba42721715fd8bc6b7f7b379afac2c8c9`
confirmed that converting a source mean of `0x1.8000000000002p+0` with base 4 and unchanged
reference 7 could return `0x1.8000000000003p+0`. The natural-coordinate round-trip was
unnecessary for the identity transform. After validating the requested reference, return the
original immutable coordinates when the reference is unchanged. Changed-reference arithmetic,
validation and existing parameter and precision contracts are unchanged. Regression cases
cover exact identity at natural, base-10 and base-4 coordinates and rejection of invalid
references. See the [independent review receipt](https://github.com/Chain-Frost/ffa-toolkit/pull/111#issuecomment-7309897790).

## Library-first disposition (Assignment C, #134)

The owner direction in [#104](https://github.com/Chain-Frost/ffa-toolkit/pull/104) and
[Assignment C](https://github.com/Chain-Frost/ffa-toolkit/issues/96#issuecomment-7330363373)
supersedes the historic universal exact-rounding objective above. This section records the
deliberate change to the unreleased #111 candidate; the original independent values, inputs,
derivations and earlier acceptance record remain immutable in the parent history.
Do not weaken the accepted main mathematical criteria, including any LP3 tolerance.
No new statistical method or replacement arbitrary-precision algorithm is introduced.

[Windows diagnostic 46781603160](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46781603160)
evaluated the original frozen references against the unchanged #134 source
`42171dc8f31b1ecf37117f32a5459b0c2c651baa`, Python 3.11.9 / SciPy 1.16.3.
Both adjacent-reference regressions meet the original eight-spacing tail and two-spacing
density requirements; the subnormal probability case is exact. Restore the original
two-spacing density assertion for all four admitted direct-tail vectors. For the
unrealistic ratio of 1e308 to 5e-324, separate logarithms are necessary to avoid ratio
overflow. Their magnitude is around 700, with binary64 spacing about 1.14e-13. The
observed maximum absolute probability difference is 4.7e-14, maximum absolute log-tail
difference 1.80e-13, density difference one spacing. Only that extreme ratio case uses
a practical 4e-13 absolute tail/log-tail tolerance rather than the historic eight-spacing
requirement. No ordinary tail tolerance is relaxed. The three pathological inputs (central
cancellation at log(2), subnormal SD, huge scaled inverse score) refuse rather than
silently return a wrong law value; their independent answers remain in the tests/history.

All six original medians are preserved: five are bit-identical and the remaining
R=1e300, mu=-1000 value differs by one spacing. Retain exact reference identity and
subnormal discharge assertions; for finite normal discharge evaluated using extreme
exponential scaling, allow four spacings for the four-product rounding chain.
The independent ordinary repeated-evaluation targets are retained; the largest observed
relative error is below 1e-14 (49 spacings for the small tail at flow 0.125).
Compare to the frozen Normal targets at 2e-14 relative error, and require exact repeated
evaluation within the same runtime. This is not a new model accuracy tolerance or a
correct-rounding guarantee. Reintroducing an arbitrary-precision engine to force
bit identity is explicitly outside Assignment C.

[Routine Windows validation 46779254735](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46779254735)
passed 1,350 tests (27 existing #116 deferrals), lint, formatting, strict typing, build,
distribution and clean installed smoke. [Paired installed run 46780443610](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46780443610)
used exact #111 base `6f5fd65966c74d6c5459832ebe66643d0af8282b` and #134 source
`42171dc8f31b1ecf37117f32a5459b0c2c651baa`, NumPy 2.4.6, SciPy 1.16.3 and
Windows Python 3.11.9, single numerical thread. It passed all 18 fit pairs
(three alternating pairs for each ordinary case, one pair for each adverse case).
All output metadata, source/settings bytes and within-arm repeatability matched.
Maximum ordinary absolute difference divided by max(1, abs(base)) was 5.48e-11.
Expected AEP at the adjacent discharges remained 0.20747158040546004 and
0.1317634270847462, and the subnormal expected-parameter median remained 5e-324.

| Case | Draws | Median #111 seconds | Median #134 seconds |
| --- | ---: | ---: | ---: |
| Fixed LN (including existing audit) | 1800 | 2.146 | 1.523 |
| Estimated LN | 4000 | 6.677 | 2.571 |
| Censored LN | 4000 | 3.144 | 1.650 |
| Negative-skew LP3 | 256 | 3.106 | 3.200 |
| Positive-skew LP3 | 256 | 5.481 | 5.539 |

[Complete comparison receipt](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46780443610/artifacts/15557510965).
No benchmark on the user's own workstation or native Flike equivalence is claimed.
The benchmark candidate and the subsequent review-response test/documentation revision
have the same production source. Legacy-only Decimal Normal score removal remains
an integration dependency of Assignment A, not part of the ordinary kernel.

## Held-stack integration

Retire the transitional arbitrary-precision Normal score helper together with its withdrawn reference callers; retain the ordinary float64 kernels. The retained conjugate diagnostic now uses the same stable log-ratio and discharge scaling, while preserving its existing binary64 ledger field names and shared weighted-replay arithmetic. The independent adjacent-discharge analytic mean, variance and probability targets are unchanged; apply a relative 5e-15 comparison to the previously unreleased high-precision audit regression, not an exact-rounding requirement. The original source evidence is preserved in #111/#134. Retain all original mixed-scale inverse targets and condition the same SciPy Brent solver on a unit bracket for tightly concentrated positive flows, rather than allowing a relative physical-discharge tolerance to span the whole bracket. Combined Windows acceptance is required. No obsolete certificate routes or deleted certificate tests are restored.
