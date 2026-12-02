# Scalar lognormal numerical coordinates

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

## Library-first production disposition

The historical calculations above document the original #111 implementation and independent
reproductions. Under the owner policy in #5, replace the arbitrary-precision ordinary coordinate
and inverse paths with the existing stable log-ratio helper, binary64 arithmetic and SciPy Normal
scores. Keep the close-discharge and unchanged-reference regressions. Refuse unresolved centered
or inverse contributions and subnormal scales rather than promise all binary64 inputs. Use
practical relative accuracy on wide-range transforms and a well-conditioned independent
mixed-scale predictive case, not a universal exact adjacent-binary64 inverse requirement.
Original exact test vectors remain in the preserved #111 history. Pre-existing independent
posterior tests and their criteria are unchanged. Legacy internal audit-only high-precision
functions remain pending the separate reference-engine retirement; no expanded certificate or
new qualification claim. Windows 3.11 validation remains required.
