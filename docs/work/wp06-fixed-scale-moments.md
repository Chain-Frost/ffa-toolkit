# Full fixed-scale censored scalar precision

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

Refs #5. Separate candidate on the return-period inverse increment.
Preserve earlier source heads and coordinator grouped integration.
See issue #5 predeclaration 7267689360.

For fixed sigma>0 set K=R exp(sigma Phi^-1(p)). The design quantile is
Q_p=K exp(mu); hence the raw posterior design mean is K E_pi[exp(mu)],
the design at expected parameters is K exp(E_pi[mu]), and the
log10 mean is (ln K + E_pi[mu])/ln(10). They are distinct estimands.
For any fixed center c the log10 design SD is

    sqrt(E_pi[(mu-c)^2] - (E_pi[mu]-c)^2)/ln(10).

This is independent of p, and uses the fixed prior mean as center
before any draws. Direct log-space arithmetic does not require a
representable raw discharge. Reciprocal expected AEP uses 1/E_pi[S],
not a posterior mean or quantile of reciprocal survival.

The existing Gaussian base times bounded censor likelihood, divided
by the strictly positive normalizer, bounds every finite positive
moment of exp(mu) and every finite polynomial moment of mu. Under
the admitted normalized ratio ceiling, finite SNIS product moments
follow, including fourth moments for the SD audit. No native or
finite-sample coverage claim. Reuse the already bounded mean mu,
exp(mu), centered second mu and expected direct AEP reference values.
Apply the full directed Normal-score and arithmetic transforms
to the independent reference intervals. The sampled raw and log
means use direct scalar checks; the at-mean discharge transforms
the full accepted location integration interval. SD checks both
centered moments and propagates their simultaneous intervals through
the existing nonnegative variance transform. Reciprocal AEP requires
a strictly positive lower AEP bound. Preserve every predeclared
seed, weight/product/side gate, complete containment and refusals.

The new fixed_scale_censored_full route includes the prior inverse and
period routes and only adds these fixed-scale scalar outputs. Other
routes and report schemas stay unchanged. Ledger /6 identifies the
new explicit route. The same-primary direct log-space estimates replace
only already-defined matching report log moments, not by acceptance
state. A report that cannot produce its ordinary raw-discharge outputs
is not made representable by this audit.

Grid reservation includes all unique mapped scalar identities before
sampling, plus the unchanged inverse-pair budget when relevant. For
raw mean, at-mean and log mean reserve 8 scalar evaluations per draw,
400 fixed transform terms per stream (certified score and complete
transforms), and two one-sided allocations per audit. SD reserves
12 per draw, 8 fixed terms and four one-sided allocations. Reciprocal
AEP retains the existing scalar reservation.

## Independent numerical verification

Single left-censor at R=2, sigma=1, mu~N(0,1), posterior density
2 phi(mu) Phi(-mu). Integration by parts gives E(mu)=-1/sqrt(pi),
exponential tilting gives E(exp(mu))=2 exp(.5) Phi(-1/sqrt(2)),
reflection gives E(mu^2)=1, and E(S at R)=1/3 from Beta(1,2).
p=.9, independent Python 3.13.5 / NumPy 2.3.5 / SciPy 1.17.0
and Random.gauss prior-proposal replay, no Toolkit imports:

| Output | Population | Primary seed 51 | Tolerance |
| --- | ---: | ---: | ---: |
| Raw design mean | 5.69556394322275 | 5.751079171711848 | .6 |
| Design at expected location | 4.0980414422184 | 4.12565229256654 | .45 |
| Log10 design mean | .6125763459723905 | .6154926231080742 | .08 |
| Log10 design SD | .3585731852814924 | .36391091001358616 | .1 |
| Reciprocal expected AEP at R | 3 | 2.963806540227538 | .4 |

N=1800, seeds 51/52/53, alpha=.05, side count/ESS8, ratio cap1.2.
24 simultaneous one-sided bounds. Extent8 level8, 4096 cells,
4 unique scalar requests and 24598 cell terms. Independent binary64
interval-range and weighted residual interval calculations predict
all five passes at level8; level6 may not contain the complete raw
mean and reciprocal AEP references. These are synthetic, not
engineering tolerances or actual production timing claims. Tests
exercise full directed enclosures and independent replicate gates,
budget-minus-one pre-draw refusal, legacy route refusal, negative
logarithmic mean and installed output identities. No new dependencies,
broader exposure/rating/family or adaptive stopping admission.
