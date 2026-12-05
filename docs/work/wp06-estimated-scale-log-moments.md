# Centered lognormal design-moment reference enclosures

**Historical certificate investigation — superseded by #104 (2 December 2026).**
The directed reference engine, its versioned settings and certificate ledgers are retired.
The derivations, original acceptance criteria, sources and test receipts below are retained as
scientific evidence, not current installed controls or outstanding certificate development.
Ordinary calculations, genuine moment/support restrictions and independent mathematical
verification remain required. See the [current library-first policy](library-first-numerics.md)
and [delivery matrix](../initial-delivery-matrix.md).

**Acceptance update (29 November 2026):** #49 was accepted via [#55](https://github.com/Chain-Frost/ffa-toolkit/pull/55) at `b17c0ef1e17305e72c5b355fad7c1c4984ee8367` (internal centered reference). Earlier candidate narrative and receipts remain historical evidence. Installed controls and broader inverse-output qualification remain #5 work.

Refs #5; candidate on the reviewed transform branch #45 at
`f3d10f5383b96d40cd69d76f95f4a17e63f3f15d`. This increment extends the
deterministic reference component only. It does not enable log10 SD
precision acceptance, change the installed API, or imply finite raw
upper design-discharge means.

## Mathematical construction

For an estimated-scale lognormal with coordinates mu and eta, let
z = Phi^-1(p) and c be an explicitly declared finite natural-log
centering constant. Define H = mu + z exp(eta) - c.
The reference discharge R only adds ln(R) to the natural-log
design discharge, so

    SD(log10 Q_p) = sqrt(E[H^2] - E[H]^2) / ln(10).

The expectations use the same untruncated posterior. In the existing
tilted Gaussian finite-box integration, enclose H over each joint
coordinate cell using the certified Normal inverse and directed
interval arithmetic. Enclose H^2 by squaring the complete signed
range, including zero when the range spans it. This retains
dependence between the two coordinates; it does not substitute a
product of marginal moments. Use the same center and probability
for both moments. A future runtime audit must retain those identities
and either use that fixed centering constant or rigorously transform
the reference moments to the primary-centered convention.

For omitted base Gaussian mass T, W <= 1 and Cauchy-Schwarz give

    |E_base[W H 1_outside]| <= sqrt(E_base[H^2] T),
    0 <= E_base[W H^2 1_outside] <= sqrt(E_base[H^4] T).

Let X = mu-c and Y = z exp(eta). The pointwise inequalities
|X+Y|^2 <= 2 (X^2 + Y^2) and |X+Y|^4 <= 8 (X^4 + Y^4)
bound the required full-base moments regardless of correlation.
Use the tilted marginal Gaussian moments
E[X^2] = d^2+v and E[X^4] = d^4+6 d^2 v+3 v^2, where
d = E_base[mu]-c and v = Var_base(mu).
For k=2,4, E[Y^k] = z^k exp(k m_eta + k^2 v_eta/2).
All are finite under the explicit Gaussian prior. At p=0.5 the
scale term vanishes, including in the tail bound. Enclose all
quantities outward and normalize with the existing positive
normalizer interval. No omitted mass is discarded.

The final variance interval subtracts the entire first-moment
square range from the second-moment range and intersects the
known nonnegative support. An upper bound at or below zero refuses
the positive-variance reference; a zero lower bound remains a
valid but potentially uninformative enclosure. Square-root and
log-base conversion are outward. No stochastic MCSE or acceptance
decision is made in this reference component.

## Declared resource limit

For the new requests, the usual per-cell terms include each
centered integrand separately. Add 129 point SF evaluations for
each distinct declared design probability (including the conservative
reservation for p=0.5) and 64 additional setup and analytic-tail
terms per centered moment. The certified score is computed once per
distinct p before grid evaluation; no inverse solve inside the grid.
The existing request budgets are unchanged. The new tests check
the exact reservation and refuse a budget one term below it.

## Independent numerical check

The original correlated mixed-censor example uses Gaussian prior mean
(0,0), covariance ((0.16,0.02),(0.02,0.0144)), exact log flows
(-0.4,0.5), left censor -0.2, right censor 0.1, and interval (-0.5,0.5).
Reference discharge is 1. The independent NumPy/SciPy calculation
used tensor Gauss-Legendre quadrature at 64,96,128 points per axis
over +/-10 independent tilted standard Gaussian deviations. The
normalizer and all centered outputs agreed between the two finest
orders to approximately 9.1e-16 absolute. The test oracles are:

| p | c | E[H] | E[H^2] | SD(log10 Q) |
| ---: | ---: | ---: | ---: | ---: |
| 0.2 | -0.75 | -0.08676319610789612 | 0.09070527330793815 | 0.1252526827993452 |
| 0.5 | 0 | -0.008276123837132741 | 0.0928259626422732 | 0.13226920854279844 |
| 0.9 | 1.25 | 0.003275821560730456 | 0.14191413683699272 | 0.16359902868092452 |

Independent binary64 cell-range calculations enclosed each of
these values on both tested grids (extent 4, level 1 and extent
6, level 2). The latter grid returned approximate SD intervals
[0,0.209513], [0.0369815,0.201639] and [0.0307401,0.259753].
These wide intervals are not engineering precision acceptance.
The mathematical enclosure uses Decimal, not these binary64
calculations.

An additional independent 100-digit calculation of the exact full-base second and fourth moments used Gaussian exponential tilting for the mixed moments of mu and exp(eta), including their covariance. Across 200 fixed-seed combinations of location, scale, center, score, SPD correlation and omitted mass, all 400 Cauchy-Schwarz upper-bound comparisons passed. No mpmath dependency was added.

The 13 helper tests were executed in the local Python 3.13.5
harness against a transcribed excerpt of the accepted interval
arithmetic. They cover cell corners, correlated Gaussian moment
identities, centering invariance, ambient Decimal context
isolation and invalid variance refusal. Source and test blob
identity is verified in the candidate commit. The new full
reference-grid tests are not yet executed against the repository.
No production conditional pass is admitted.

## Remaining gates

Run pinned Ruff/Pyright, actual repository tests, complete Python
3.11/3.14 qualification and independent mathematical/software
review. Integrate independently bounded centered moments with the
stochastic audit, preserving conditional centering identity,
simultaneous one-sided bounds, complete attempt ledger and budget
refusal. General inverse endpoints, finite lower design means,
useful reference tightness, installed controls and broader
family admission remain outstanding. Keep #5 open. No merge,
release, native qualification or publication.
