# Numerical correctness and scaling after the Bayesian optimisation

**Historical assessment of the pre-#104 implementation.** The findings and measurements below are
retained evidence. The accepted library-first repair supersedes the proposed bespoke certificate,
exact-weight and adjacent-float search work; do not treat its proposed optimisations as current
requirements. Retain demonstrated material defects, independent regressions and their separate
acceptance decisions. See [current numerical policy](library-first-numerics.md) and #104.

Assignment P, 1 December 2026. Base `163ca0604cb1473a5cda13c41b93cb4e52712ab4`,
tree `8e959fed77ad67ea5905cf8e5b2de7f6ac169759`. The completed #81 receipt remains
the comparison for the earlier implementation. Measurements below use the merged implementation
as their baseline. [Accepted #83 receipt](https://github.com/Chain-Frost/ffa-toolkit/pull/83#issuecomment-7292511158)
and [Assignment P tracker](https://github.com/Chain-Frost/ffa-toolkit/issues/91).

## Findings in priority order

| Priority | Reproducible finding | Disposition |
| --- | --- | --- |
| 1 | The lognormal CDF at the successor of R=100 with source mean zero and log-SD parameter ln(1e-16) is 0.5. Independent 120-digit evaluation gives 0.92235404344992. At R=1e100 the median exceeds R by 57 spacings, and the SF at the successor is 0.5 versus 0.02602808856609874. At R=1, mu=-745.05, the median rounds to the least positive binary64 but the inverse returns zero. | Scalar forward/inverse and likelihood-coordinate review before batching across the admitted domain. [#96](https://github.com/Chain-Frost/ffa-toolkit/issues/96) |
| 2 | The negative-shape GP accepts q=10−33 ulp(10), location 0, log scale 0, xi=-0.1. Its SF is 4.1127824196e-143 versus 4.3563141095e-143 from the analytic survival at the exact binary64 inputs. Relative error is −5.59%. A second case at xi=-0.9 gives +0.42% near SF=1.73e-16. | The support decision passes, while rounding of the small interior residual propagates through the tail exponent. Preserve the refusal and investigate the residual before widening GP precision. [#98](https://github.com/Chain-Frost/ffa-toolkit/issues/98) |
| 3 | The explicit Normal proposal accepts the matrix with rows (2,2), (2,d) both at d=2 and at its binary64 predecessor. The exact determinants are zero and −2^-51. The latter yields a finite log density of 15.837376 at the origin. | Trace constructor reachability and all dimensions. A supplied bivariate prior and the precision reference already have independent determinant checks. Installed curvature controls may reject inputs earlier. [#97](https://github.com/Chain-Frost/ffa-toolkit/issues/97) |
| 4 | For ordered outcomes (0,1,2), weights (1,1,2^-54), the baseline median is 0. Half the exact total is 1+2^-55, so the answer is 1. Scaling the least subnormal weight by 1e308 also discards an endpoint. | Corrected in this branch. Use integer multiples of a common dyadic unit and the ceiling of the exact fractional target. Keep validated zero weights out of the mass and retain infinite return periods. |
| 5 | Each call to the combined quantile output used to build all kernels and evaluate all PPFs twice. The two calls use the same draws, coordinates and probability. | Reuse the already-validated kernels, including zero-weight draws, and their finite conditional quantiles. The same search evaluates direct SF when requested, sums in particle order with fsum, repairs both brackets and finishes on adjacent binary64 keys. |
| 6 | Additional grid subdivisions dominate deterministic preparation. Scalar lognormal scans and repeated PPF dispatch dominate parts of large precision-disabled fits. | Retain the directed reference implementation. The bounded array experiment below merits further work after #96. |

Items 1–3 predate #83. Their examples establish component behaviour and do not quantify errors in
ordinary engineering fits. No reviewed change establishes native defaults or Flike compatibility.

## What the precision protects

ARR ranks sampled design quantiles and accumulates their weights. Its description of choosing the
nearest cumulative probability leaves the Toolkit's documented left inverse a distinct project
convention. Exact mass comparisons implement that convention even arbitrarily close to a jump.
Expected AEP instead averages the conditional survival. Parameter uncertainty changes the quantile
distribution, and hydrological variability changes future flows. Monte Carlo uncertainty measures
finite sampling of those targets. Deterministic integration width and floating-point rounding add
separate numerical effects. None dictates an 80-decimal-digit output. [ARR Book 3, chapter 2,
sections 2.5 and 2.6.3.6–7](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf).

| Path | Requirement and assessment |
| --- | --- |
| Mixture inverse | The first representable discharge satisfying the evaluated mixture predicate is a software resolution contract. Finite ordered keys bound interior bisection by 64 evaluations, even with atoms or very different scales. The guarantee needs monotone, reliable component probabilities. Additional search digits cannot correct #96 or #98. An interpolated initial guess would still need the same bracket and predecessor verification. |
| Checked GEV/GP coordinates | Subtract the exact binary64 locations and compare an interval for (q−mu)/exp(eta) with the exactly represented rational boundary. Binary64 exp, displacement and shape products can lose the distinction between a finite-support exclusion and a poorly resolved interior point. Fraction is a convenient exact propagation backend. The choice of 80 digits is a fallback design parameter, without a proof that every real coordinate is resolvable at 80 digits. Unresolved results must retain their refusal. |
| Checked LP3 | Two independently rounded logs can lose their difference before division by a very small SD. Exact identities q=R and ln(1)=0 are valuable. Use 24 digits as a first certificate, exact rational interval propagation, and the original 80-digit fallback. Both endpoints must certify the same finite nonzero binary64 coordinate and the same support. The 32-spacing guard addresses proximity after this decision. |
| Exact rationals elsewhere | The sign of ad−b² at nearly singular input can decide whether a density exists. Exact arithmetic or a proven equivalent sign predicate is warranted there. Integer dyadic masses suffice for the empirical inverse. Neither calculation needs arbitrary precision transcendental evaluation throughout a sampling loop. |
| Directed integration | The existing reference uses 64-digit floor/ceiling arithmetic, explicit adjacent enclosures for nearest-rounded transforms, interval multiplication/division and Normal tail bounds. These bound entire cells and omitted tails, then propagate through normalization. Rounded midpoints, ordinary vector CDFs, or lower-precision coordinate screening cannot establish the same containment. |
| 32-spacing guard | A one-spacing coordinate error at 32 spacings is about 3% of the residual. Even a correctly classified interior coordinate does not imply a small relative SF error. If s=1+xi*z, then d log(S)/ds=−1/(xi*s) for GP. Keep the existing guard and evaluate the conditioning of the requested quantity. Increasing the cutoff without deriving a bound would introduce a new policy. |

**Nested Decimal enclosures.** Finite positive binary64 discharges have logarithms between roughly
−745 and 710. Scales admitted by the kernel's binary64 constructor have finite strictly positive
rounded exponentials. Their real values, including subnormal binary64 scales, are far inside the
Decimal exponent range. Decimal receives the float exactly. Let c be the nearest 24-digit result
and l, h its immediate neighbours. The real result lies between the midpoints of [l,c] and [c,h].
Both midpoints are exactly representable with 80 digits. Nearest rounding to the fine grid is
monotone, so the fine rounded result stays between those midpoints. There are fine neighbours on
each side of each midpoint well inside [l,h], including at decade changes where the two coarse
spacings differ. Exp(0) and ln(1) use exact identities. This proof is restricted to the admitted
exponent range. Positive scale interval division and directed subtraction preserve inclusion as
the sign of the numerator changes. Monotone binary64 rounding then certifies a common nonzero
coordinate, or exterior containment certifies support. Straddling a support edge, possible signed
zero, overflow and rounding ambiguity take the original reference path. [Python Decimal operations](https://docs.python.org/3.14/library/decimal.html).

The baseline passed 792 log and 792 exp enclosure checks against 400-digit calculations, combining
binary extremes, power-of-ten neighbours and seeded inputs. Exact Fraction endpoints were nested
in each case. Separate checks exercised both oriented support boundaries, signed underflow and
conversion overflow. The independent reviewer tested 16,200 small-grid inputs including midpoint
ties and compared directed Normal SF enclosures with 140-digit erfc at 14 points. These checks
support the proof and do not certify every downstream distribution call. GP, GEV and LP3 spot
comparisons used direct analytic GP/GEV survival and a signed incomplete-gamma transform for LP3,
including both signs and the exact zero limits. GEV and GP also used xi=1e-15. The estimated LP3
binding explicitly excludes 0<|skew|<1.6e-5.

Compensated sums/products or an error-free difference can improve intermediate algebra. They
cannot recover bits already lost in separately rounded logs or supply a libm error guarantee.
Double-double needs explicit transform errors and exponent-range handling, particularly at underflow.
Binary128, when actually available, still needs support and rounding certificates.
On this Windows build NumPy reports 52 explicit mantissa bits for longdouble. A portable alternate
screen needs a documented transform error bound, outward rounding through every operation, and fallback
whenever the enclosure spans a support or rounding boundary. The measured cost supports keeping
binary64 for outputs and the existing selective high precision. [NumPy extended precision](https://numpy.org/doc/stable/user/basics.types.html)
and [Goldberg on floating-point error](https://docs.oracle.com/cd/E19957-01/806-3568/ncg_goldberg.html).

## Installed scaling and reproducibility

Windows 10 x64, Ryzen 7 7700X, CPython 3.14.6, NumPy 2.4.6, SciPy 1.17.0, one OMP/OpenBLAS/MKL
thread. Each fit ran the installed wheel's CLI main from outside the checkout, with its import
location checked, in a fresh process and output directory. Time covers fit through report writing
and excludes interpreter startup. Peak MiB is process-lifetime Windows peak working set. The
workstation also ran other jobs. The first table is a single observation per configuration.

| Primary particles | Quantiles / thresholds | Wall s | CPU s | Peak MiB | Sampling s | Combined quantile s | Mixture scans s | Write s |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,600 | 1 / 1 | 0.49 | 0.44 | 114 | 0.19 | 0.23 | 0.11 | 0.040 |
| 1,600 | 3 / 3 | 0.90 | 0.89 | 103 | 0.17 | 0.69 | 0.29 | 0.008 |
| 3,200 | 3 / 3 | 1.83 | 1.80 | 104 | 0.34 | 1.38 | 0.57 | 0.019 |
| 10,000 | 3 / 3 | 6.32 | 6.02 | 110 | 1.13 | 4.99 | 1.97 | 0.008 |
| 100,000 | 3 / 3 | 55.20 | 54.66 | 182 | 12.27 | 41.06 | 16.61 | 0.016 |

To reproduce, install each revision's wheel in a separate environment with the versions above.
Copy the bundled `bayesian-fixed-settings.json`, set only the draw count, set precision to
`{"mode":"not_assessed"}`, and for the 3/3 rows use F=(0.5,0.9,0.99), discharges=(2,5,10).
Use the supplied synthetic `bayesian-fixed-ams.csv`. Retain seed 51 and all other controls.
Serialize with Python `json.dumps(settings, sort_keys=True)` and call
`ffa fit --ams INPUT --settings SETTINGS --output FRESH_DIRECTORY`. Stage timings wrap the
named production functions. Scans are inside the quantile timer, and likelihood is inside proposal
construction and sampling. These columns must not be added.

Three further alternating baseline/candidate pairs at 3,200 particles gave wall medians
2.040 / 1.701 s (ranges 2.035–2.055 / 1.558–2.024), CPU medians 2.000 / 1.625 s and
maximum peak working sets 104.7 / 108.7 MiB. Quantile output medians fell from 1.551 to 1.130 s.
At the candidate median-wall repetition, 3,213 likelihood calls consumed 0.408 s, sampling 0.439 s,
178 mixture scans 0.607 s, three fixed-discharge outputs 0.115 s and report writing 0.008 s.
Integer-mass comparison adds some work to the fixed-discharge outputs. Reuse removes an entire
set of scalar component PPFs per requested quantile. The reference-enabled 40-particle pairs
returned medians 2.656 / 2.830 s, with overlapping ranges. Reference preparation dominates there.
All five emitted files had identical SHA-256 hashes across the six runs of each workload.
At 100,000 particles the candidate took 55.49 s wall, 54.47 s CPU and 185.5 MiB peak, also
with five identical files. This single observation used the additional per-likelihood timer
absent in the first scaling table and does not establish an end-to-end speedup at that size.

**Vector experiment.** Seed Python Random with 8170. Draw mu from N(4.5,0.12²) and eta from
N(−0.5,0.05²) alternately, R=1. Evaluate both tails at 50, 100 and 150. Build arrays from the
same scalar transformed parameters and broadcast ndtr(±z) over particles. Three repetitions at
each size matched every scalar component bit. At 100,000 particles median times were 0.464 /
0.040 s including array preparation in the vector time. At 3,200 particles they were 0.0128 /
0.00118 s. A separate 3,200-particle PPF probe used ndtri at F=0.01, 0.5, 0.99 and the predecessor
of 1, then scalar exp on the array of transformed quantiles. All 12,800 results matched the
production PPFs on this machine. These component timings omit mixture validation and summation,
and the PPF timing excludes preparation of the parameter arrays. The loss of accuracy in #96
also reproduces with the existing scalar algebra in an array.

An eventual bounded lognormal array path should share transformations per fit and process one
threshold at a time or chunk large grids. Keep direct SF, validation of zero-weight components,
ordered fsum and the same inverse predicate. Precompute observation transformations only after
checking units, reference, censor bounds, missingness and any scenario-dependent rating shift.
Preserve the joint scenario sum outside the product of conditional epoch likelihoods. An
independent 100-digit example combined two tied exact observations, an interval censor, missing
and excluded years, a historical group with counts 2/1 and two joint rating offsets. Its log
likelihood was −5.3374199115464009123 versus −5.3374199115464 from the production component.

GEV/Gumbel vector evaluation needs the admitted standardization, shape convention, tail continuation
and refusals. LP3 also needs signed gamma tails and the certified coordinate. GP needs the interior
residual fix. A single broadcast SciPy law would bypass those checks. Reusing one posterior-moment
calculation across several outputs is possible, but bypassing the existing finite-covariance
validation with a means-only shortcut would change refusal behaviour. Bracket interpolation,
a process pool, Numba and Cython offer less immediate benefit than eliminating duplicate work
and batching proven kernels. Compiled extensions would add cross-version wheel and numerical
backend qualification. Multiprocessing also duplicates arrays and complicates ordered reductions.
The measured 100,000-particle case fits in a single process.

## Directed references and regression cost

The historical experiment used the now-withdrawn [data and settings](../../tests/fixtures/withdrawn-reference/README.md),
primary/audit schedule 40/40/40 and
original six requested precision quantities. For a scaling experiment only, vary dyadic level
L from 1 to 3, extent 6, maximum cells (12 × 2^L)², maximum terms 40000 × 4^max(0,L−2).
These resource ceilings fund different predeclared grids. Every scientific tolerance, error
allocation and request remains as supplied. At 576 / 2,304 / 9,216 cells, total installed
wall time was 0.821 / 2.227 / 7.476 s, reference preparation 0.486 / 1.829 / 7.129 s, CPU
0.797 / 2.172 / 7.391 s, peak working set 102 / 102 / 102 MiB. At level 3, increasing primary
reported outputs to three of each kind with the same precision requests gave 7.462 s.

For an independently constructed reference check, use the example's centered independent
Gaussian prior variances v=2^-10 for mu and 2^-8 for eta, one left censor at R=2 and no exact
observations. Symmetry makes the normalizer 1/2. Conditional on eta, two independent standard
Normal residuals sharing mu yield a bivariate Gaussian quadrant with correlation
rho=v/(v+exp(2 eta)). The posterior expected F at R is therefore
1/2 + E_eta[asin(rho)]/pi. Integrating on a standard Normal axis to ±16 at 80 digits gave
0.50031297469149927328. The omitted contribution is bounded by half the Gaussian tail mass.
All six CDF intervals contained this value and all normalizer intervals contained 1/2.
The paired SF enclosures also contained its complement.

| Cells | One CDF s | Four requests s (CDF, SF, mean mu, mean eta) | Reserved terms, one / four | CDF interval |
| ---: | ---: | ---: | ---: | --- |
| 576 | 0.525 | 0.636 | 2,426 / 4,754 | [0.49376076, 0.50688240] |
| 2,304 | 2.306 | 2.571 | 9,386 / 18,626 | [0.49703737, 0.50359286] |
| 9,216 | 8.600 | 10.314 | 37,130 / 74,018 | [0.49867497, 0.50195205] |

Table endpoints are displayed to eight decimal places. Full Decimal intervals were used for
containment. The estimated-scale integrator already shares each cell likelihood across requests,
hoists observation transforms, reuses Normal axis panels and clears the SF cache after each outer
row. A level increment quadruples cells. At level 3, adding three requests costs about 20%.
Repeated endpoint grids, per-cell invariant threshold logs and outer-axis affine terms remain
candidates for M. Hoist only expressions with identical directed operations and preserve declared
term reservations and endpoint selection timing. Ordered streaming avoids storing the entire
two-dimensional partition. Changing integration rules, sharing sampled endpoints across streams or
parallel reduction needs a separate derivation and interval-containment review. [Coordination with #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5#issuecomment-7292894890).

For development, the focused weighted-output file exercises the new boundary and component
contracts. Scientific qualification still runs the serial full suite with independent reference
reconstruction and both sampling streams. Installed-wheel verification exercises the actual
entry point, resources and reports outside checkout. The accepted two-process comparator
experiment improved elapsed time 1.85× at increased memory and similar total CPU. Its results
do not justify altering required CI or substituting frozen results for independent integration.
Native settings-matched Flike comparison remains with the separate evidence owner.

Independent review matched 2,000 seeded empirical inverses to a Fraction oracle grouping ties,
and 800 binary64 predictive inverses to analytic discrete mixtures across lower and upper tails.
Each 16-component combined output constructed the expected 17 kernels, including the expected-
parameter kernel. Branch qualification and exact-head integration status are recorded on #91
and its linked PR.
