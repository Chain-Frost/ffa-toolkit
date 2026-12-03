# WP06 — GP moving-endpoint tail accuracy (Refs #98, #5, #62)

**Historical endpoint correction record.** Keep the demonstrated endpoint/tail defect and
independent reference evidence. The earlier Decimal/rational implementation details below are
not a requirement to extend bespoke precision machinery after #104; see the
[current numerical policy](library-first-numerics.md) and #98 for the accepted correction and
material accuracy requirements. GP certificate routes are separately withdrawn.

## Scope and numerical defect

Main `163ca0604cb1473a5cda13c41b93cb4e52712ab4`. The current fixed-location
GP annual-maximum posterior, not the ordinary GP distribution, is the
affected path. Preserve the accepted performance work, its 80-digit
scale enclosure, exact shape convention and all original refusal gates.
Coordinate with #92/#102 model owners and #93 precision; no new estimator,
prior, observation, native compatibility or precision admission.

For the original coordinate z=(q-a)/exp(eta), the support test used
a rational interval but then discarded it in evaluating survival.
The formula -z*log1p(xi*z)/(xi*z) is stable near zero shape, but when
xi<0 and xi*z is near -1, rounding z and its shape product can amplify
the relative error of the positive endpoint residual
r=1+xi*z. A correct support classification does not control this error.

If the product is rounded with absolute error epsilon and the exact
residual is r>epsilon, the mean-value theorem gives
abs(log(r+delta)-log(r)) <= epsilon/(r-epsilon) for abs(delta)<=epsilon.
The log survival error is amplified further by 1/abs(xi).
A fixed distance in z-spacings therefore does not ensure a uniform
relative survival tolerance. Increasing that distance empirically
would merely conceal part of the error.

## Correction and bounded arithmetic

Keep the original rounded-coordinate resolution gate and exact
32-spacing moving-endpoint refusal unchanged. Prove exterior support
from the full coordinate interval; refuse a straddling interval.
The original coordinate enclosure [z_l,z_u] is retained for the
likelihood/probability calculation. When xi<0 and the rounded shape
product is at most -1/2, the exact positive residual lies in

    [r_l,r_u]=[1+xi*z_u,1+xi*z_l].

The subtraction is rational, not a binary64 cancellation.
Directed conversion of the endpoints to 80-digit Decimal bounds
followed by correctly rounded ln and its adjacent Decimal values
encloses the exact real logarithm. Since -1/xi>0, rational multiplication
encloses log survival without a second rounded shape product. Propagate
the same enclosure through (1+xi)*logSF-eta for the density, using
exact stored binary64 shape and log-scale as rationals. Accept only a
common finite rounded binary64 result at both enclosure endpoints.
If the interval cannot establish a common value, refuse rather than
return a misclassified zero or silently widen a tolerance.

The split at -1/2 separates the cancellation-prone path from the
well-conditioned log1p ratio calculation. On the non-cancelling
negative-shape side, the residual is at least approximately 1/2;
the residual's absolute-to-relative amplification is at most
approximately two rather than unbounded. Positive/zero shape and
the existing near-zero shape limit retain the original path.
The new path proves the rounded *log* survival and density for its
admitted inputs; it is not a universal libm or probability-rounding
certificate. Conversion of rounded log survival to direct SF still
uses the existing exp and nonzero-underflow refusal. If the log
rounding error is d, its relative effect before final exp rounding
is bounded by exp(abs(d))-1; for a common rounded normal log value
abs(d)<=half its rounding-bin width (use half the larger adjacent
spacing at bin boundaries). Subnormal direct probabilities can be
poorly relatively resolved; an absolute precision audit cannot
claim a relative guarantee. The CDF continues to use the stable
log1p/expm1 complement of log survival. Existing inverse forward
checks and interval-censor likelihood differencing remain in force.

The protected coordinate hook now returns the original interval or
an exact support sentinel. The #92 free-location subclass must
override that hook with its *unrounded* location/scale enclosure,
rather than override the rounded standardization result or substitute
its rounded physical location. #102 must inherit the corrected
kernel. No changes to either source PR are made here. GEV and LP3
downstream cancellation need separate assessment.

## Frozen independent arithmetic

Python 3.13.5, mpmath 1.3.0, 180 decimal digits; all inputs are exact
binary64 values. Independent evaluation used
`z=(q-a)/exp(eta)`, `ls=-log1p(xi*z)/xi`, `ld=(1+xi)*ls-eta`,
`sf=exp(ls)`. No production kernels used. The following cases and
criteria were frozen in #98 comment 7295460196 before production edit.

| a | eta | xi | q (binary64 hex) | Expected direct SF | Old relative SF error |
| ---: | ---: | ---: | --- | ---: | ---: |
| 0 | 0 | -0.1 | 0x1.3ffffffffffdfp+3 | 4.3563141094845475666191520063273166841e-143 | -5.5903152% |
| 0 | 0 | -0.9 | 0x1.1c71c71c71c51p+0 | 1.7316911442644388597586079149784637190e-16 | +0.42016795% |
| 1.25 | 0x1.d5240f0e0e078p-1 | -0.2 | 0x1.b7fffffffffc0p+3 | 6.1749292850353185161304818429914428186e-71 | -4.7545463% |
| 0 | 0 | -0.01 | 0x1.8ffffffffffd8p+6 | 2.035559301159686081171630316481737783e-1425 | underflows |

Shapes respectively encode as `-0x1.999999999999ap-4`,
`-0x1.ccccccccccccdp-1`, `-0x1.999999999999ap-3`,
`-0x1.47ae147ae147bp-7`. The first three log-survival references are
-327.7980419860622230663463194139147027097425,
-36.29226301683891174408363075614747337090023 and
-161.6630441719449179695922071983235558663201. The underflow case has
finite log survival -3280.472986894517662429240959851090335472928.
Exact/censor replay uses xi=-0.1, a=eta=0, lower bound
0x1.3ffffffffffbfp+3 and upper bound 0x1.3ffffffffffdfp+3.
One exact at upper, left censor at upper, right censor at lower and
interval censor [lower,upper] have joint independent log likelihood
-936.9639029753437957188902951509632826335883.

Require exact rounded reference log values on the corrected path,
relative error <=2e-13 for representable direct tails and left log-CDF,
absolute 4e-13 for joint log likelihood, unchanged 32-spacing guard
before/at/after, exact support endpoints, both shape signs, near-zero
shape and subnormal coordinate handling, underflow refusal, and all
existing additional-family and #93 frozen actual-sampler criteria.
These synthetic tolerances are regression criteria, not universal
engineering precision bounds. Run applicable static checks and focused
tests before independent review. No candidate acceptance claimed yet.

## First actual combined verification

[Run 46539658223](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46539658223), job 142274704546, combined #104 `c234b588576b750bdc4f3a24f6a96ce44d7af20e` with #93 `8e492634a101e06466b1382b4ff29ba8d1f89c5f` in validation-only #95. Ubuntu CPython 3.11.18: 31 focused tests passed in 27.67 s, including all new endpoint tests and unchanged #93 moving-support precision and additional-family regressions. The three actual SF results were `4.3563141094845155e-143`, `1.7316911442644435e-16` and `6.174929285035406e-71`; log survival and density each matched the frozen rounded values exactly. Whole-tree lint/format flagged one blank line and one expression parenthesis; strict typing flagged the float/int narrowing branch. Correct these by testing for the tuple interval directly, preserving all numeric behavior. No tolerance or resource changes. Final combined head validation and independent review remain separate. #95 must never merge.
