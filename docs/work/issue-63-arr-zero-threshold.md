# T1 ARR zero-threshold validation

Refs [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63),
[#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8), [#161](https://github.com/Chain-Frost/ffa-toolkit/pull/161).
The [scientific specification](issue-63-threshold-flat-prior-spec.md) is the
reviewed parent; retain its full mathematical and native-evidence boundaries.

## Scope

Independent fixed-log-SD LN / fixed-log-SD, fixed-skew LP3 posterior at q0=0.
Use the supplied Gaussian prior in the named location and (if estimated)
threshold-logit coordinates, or a fixed interior threshold probability.
The target prepares the exact positive cohort with the existing likelihood
component and accounts for the explicitly classified threshold years separately.
Do not apply this binding to native flags or ordinary continuous-censor terms.
Missing/excluded rows remain in the immutable series. The shared base kernel,
importance sampler and weighted output engine remain unchanged. The
nonzero near-normal LP3 band remains refused as in the existing fixed-family
binding. No default density, native qualification,
positive-threshold fit, general censoring, grouped exposure, rating, or
estimated scale/shape is implied.

## Independent reference receipt

Re-executed the specification section 3 using Linux CPython 3.13.5,
NumPy 2.3.5 and SciPy 1.17.0. For the declared synthetic y=(-1,0,1)
and two threshold years, independent Normal/Gamma likelihoods and
logit quadrature reproduce all three expected AEPs and design curves.

Additional independent sampling check uses 1,600 independent Normal
draws with means (0,-0.25), covariance diag(0.8,1), the existing
declared CPython Random(seed).gauss convention, and independent SciPy
Normal/Gamma densities, log_expit, normalized weights, and Brent root
of the averaged survivor. It does not call Toolkit production code.
Seed 51 and 87 respectively:

| Family | ESS (51 / 87) | E[mu] | Expected AEP at 1 | Predictive 10% AEP | Expected-parameter 10% AEP |
| --- | --- | --- | --- | --- | --- |
| LN | 988.8 / 1006.1 | .02158 / .00589 | .282393 / .277821 | 2.82984 / 2.79142 | 2.57520 / 2.52977 |
| LP3 g=+1 | 825.5 / 828.3 | -.02404 / -.03987 | .244717 / .240415 | 2.45910 / 2.41916 | 2.31321 / 2.26713 |
| LP3 g=-1 | 838.1 / 839.4 | .05277 / .04521 | .317763 / .313746 | 2.75055 / 2.73193 | 2.61491 / 2.58802 |

The new regression uses seed 87 and the independent quadrature values,
not sampled output as expected values. Absolute acceptance tolerances:
0.08 for location and logit means, 0.03 for expected threshold
probability, 0.04 for expected AEP, 0.3 m3/s for both 10% design curves.
These cover the observed independent-simulation deviations at the
declared budget; they do not constitute a precision certificate or
native acceptance. Weight gates ESS>=500 and largest weight<=0.01
are health checks only. Deterministic atom/support/unit identities use
independently calculated references and 1e-12 absolute comparisons
unless an exact boundary is required. Preserve the analytical refusal
of unconditional log design moments even when the atom is not represented
in finite posterior draws. Validate the exact production commit under
the current hosted Python 3.11 gate and record actual results on the PR.

## Installed candidate and independent fixed-probability reference

The versioned CLI schema uses the same numerical target. It preserves
source and settings bytes, reports declared/informative/threshold/positive/
missing/excluded years and distinct threshold probability summaries, and
refuses frequency plots. The example inventory includes both fitted LN and
fixed-p0 LP3 with the same synthetic annual source. Independent fixed LP3
(g=+1, p0=0.25) quadrature: E[mu]=-0.040456849301122824, expected AEP at
1 m3/s=0.3258042445256427, predictive 10% AEP=3.153059745364372 m3/s,
expected-parameter 10% AEP=2.901175899674888 m3/s. Seed 87 reference
simulation: ESS 989.55, largest weight 0.0013597, E[mu]=-0.0432263,
expected AEP at 1 m3/s=0.3250994. Smoke comparisons use the independent
quadrature and the same predeclared absolute tolerances as above.

Clean-wheel checks cover the example fits, exact threshold boundary,
probability/design references, undefined log moments, source snapshots,
report replay and unsupported plots. These are committed checks, not a
claim of their execution or acceptance. The PR records exact-head CI
and independent review status. Coordinate shared-file integration with #1;
keep native defaults and broader requirements open.
