# Mixed-exposure Monte Carlo error at rare probabilities

[Issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) extends the
[fixed-scale comparison](issue5-tail-replay.md) to estimated location and
scale with classified, grouped and historical observations. The question is
how well the optional Monte Carlo standard error (MCSE) describes variation
between simulations of the **same data**. Every row holds the flood record,
likelihood, prior and proposal fixed. The results say nothing about the
probability of observing a design flood or the uncertainty from short records.

## Reproduce the comparison

In an editable development checkout run the following from the repository root.

```console
python -m scripts.assess_exposure_precision > exposure-replay.json
```

The [script](../../scripts/assess_exposure_precision.py) verifies each pair of
newline-normalized source and settings hashes before running each family's
file-to-result calculation. It uses the [mixed examples and independent
reference table](installed-classified-exposure.md#original-synthetic-examples-and-independent-references)
with either sign of GEV shape (EVT convention) or LP3 skew. As in the
[512-draw regression](../../tests/test_wp06_family_exposure.py), set
`approximate_mcse`, minimum effective size 40 and maximum weight 0.08.
Request expected AEP at 18 m³/s and predictive discharge at 1% and 0.1% AEP.
These experimental controls leave the bundled examples unchanged.

For each of the four cases, compare the three production values and three
reported numerical errors at seed 87 against an independent replay on the
same 512 draws (relative agreement 2e-10). For the wider assessment use
seeds 0–127 with 512 and 2,048 draws. This makes 1,024 replays, each using
the same correlated Gaussian transformation as the proposal. Larger runs
extend each stream and cases share innovations. Interpret each row separately.
Failed weight checks, unresolved quadrature and unusable error estimates stop
the experiment. No stream is replaced. The full experiment remains opt-in.

## Independent reference

The proposal equals the prior, so the importance ratio is proportional to
the mixed likelihood L. Transform a tensor grid of independent standard normal
variates using the same prior and integrate with SciPy Gauss–Hermite weights.
For conditional survival h, compute the reference p = E[L h] / E[L].
Solve the same equation with Brent's method for discharge when p is given.
The population first-order SE for n draws is
`sqrt(E[(L (h - p))²] / n) / E[L]`. For a predictive inverse, divide this
by the posterior mean conditional density at the root. The sampled version
uses normalized weights and the sampled mean and root, following the
[ratio and inverse derivation](../wp08-bayesian-cli.md#basis-and-limitations).

The 64 and 96 node grids initially differed by 0.015% for the LP3 negative-skew
0.1% predictive error coefficient. Increasing the orders to 192 and 320 per
axis resolved all reference values and coefficients within the original 1e-5
relative convergence criterion. This is a numerical cross-check. The
[fast regressions](../../tests/test_exposure_precision_assessment.py) separately
compare conditional probability and density to SciPy distributions and check
the likelihood normalizer and expected AEP at 10 m³/s against stored references.

## Results

Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3. All four production
calculations matched the replay. The table reports pairs for **512 / 2,048**
draws. AEP is a fraction, Q is in m³/s. The last column counts absolute errors
within 1.96 times the individual MCSE, out of 128 at each budget. The JSON
also contains bias, across-seed sample SD and population first-order SE.

| Model | Quantity | Reference | Mean MCSE | RMSE | Count |
| --- | --- | ---: | ---: | ---: | ---: |
| GEV -0.2 | AEP at 18 | 0.017753 | 0.0008501 / 0.0004247 | 0.0009067 / 0.0004204 | 121 / 123 |
| GEV -0.2 | 1% Q | 18.881 | 0.08249 / 0.04134 | 0.08847 / 0.04088 | 119 / 122 |
| GEV -0.2 | 0.1% Q | 21.927 | 0.1171 / 0.05895 | 0.1236 / 0.05804 | 121 / 121 |
| GEV +0.2 | AEP at 18 | 0.094005 | 0.001714 / 0.000855 | 0.001815 / 0.000833 | 118 / 125 |
| GEV +0.2 | 1% Q | 31.844 | 0.1994 / 0.09958 | 0.2237 / 0.09867 | 117 / 124 |
| GEV +0.2 | 0.1% Q | 54.147 | 0.3826 / 0.1912 | 0.4395 / 0.1909 | 116 / 124 |
| LP3 -1 | AEP at 18 | 0.022425 | 0.00128 / 0.0006378 | 0.001194 / 0.0005973 | 125 / 122 |
| LP3 -1 | 1% Q | 19.413 | 0.1216 / 0.06089 | 0.1116 / 0.05588 | 125 / 122 |
| LP3 -1 | 0.1% Q | 23.231 | 0.212 / 0.1065 | 0.1904 / 0.1029 | 125 / 122 |
| LP3 +1 | AEP at 18 | 0.083415 | 0.001453 / 0.0007268 | 0.001299 / 0.0006496 | 125 / 123 |
| LP3 +1 | 1% Q | 34.551 | 0.3309 / 0.1656 | 0.3195 / 0.1528 | 125 / 123 |
| LP3 +1 | 0.1% Q | 67.846 | 0.9999 / 0.5014 | 0.9948 / 0.4752 | 122 / 121 |

The largest absolute predictive RMSE was 0.995 m³/s for LP3 skew +1 at
0.1% AEP, falling to 0.475 m³/s at the larger budget. The lowest count
was 116/128 for positive-shape GEV at 0.1% AEP, where mean MCSE was 0.383
m³/s against RMSE 0.440 m³/s at 512 draws. Individual streams can therefore
give an optimistic impression of tail accuracy. These counts have sampling
variation and do not establish a universal coverage rate, draw budget or
automatic stopping rule. Other priors, proposal mismatches, rating models
and quantities beyond these two output types require separate evidence.
