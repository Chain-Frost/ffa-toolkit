# Regional information and counts spanning multiple rating epochs

Issues [#63](https://github.com/Chain-Frost/ffa-toolkit/issues/63),
[#8](https://github.com/Chain-Frost/ffa-toolkit/issues/8),
[#9](https://github.com/Chain-Frost/ffa-toolkit/issues/9) and
[#10](https://github.com/Chain-Frost/ffa-toolkit/issues/10).
Baseline `6a397d82cb235ecdf0ce8a54be8bc335eda8f5be`.

## Admitted combinations

Use classified lognormal exposure with positive measured thresholds, fixed or
estimated log-SD and weights on complete joint vectors of rating errors.
Both whole-period and pooled-count estimators support the original supplied
Gaussian or an independently supplied regional Gaussian. Each pooled group
can cross two or more known epochs, even when an epoch contains only
pooled years. Membership of every monitored year is required exactly once.
Historical periods with dated peaks remain whole. No event date is imputed.

The [regional prior contract](issue-63-regional-prior.md) requires a complete,
disjoint training-gauge list. The caller must additionally declare
`independent_regional_training: true` for a regional rated fit. This asserts
that regional training uses neither local flood records nor rating calibration
information and supports the conditional factorization below. If the
assertion is unavailable, the regional fit is inadmissible. The software
checks declared identities and cannot authenticate the caller's provenance.

## Conditional law

Write θ = μ or (μ,η) where μ is the mean of ln(Q/r) and η is the natural
log of its standard deviation. A supplied regional Gaussian with reference
r₀ translates by adding ln(r₀/r) to its first mean only. Its full covariance
is unchanged and the determinant of the translation Jacobian is one.
The posterior density in these coordinates is proportional to

```text
N(θ | translated mean, covariance) × Σ_s w_s L_whole(θ,s) ∏_g L_g(θ,s).
```

In scenario s, every measurement in epoch i uses Y = Q exp(b_si). The
[whole-period likelihood](../methods/correlated-rating-error.md) includes
the exact-density Jacobian exp(−b_si) and measured censor probabilities.
For complete count-only group g with measured threshold T, define
p_i = S_Q(T exp(−b_si)), f_i = F_Q(T exp(−b_si)). If n_i years lie in
epoch i and the total exceedance count is k, conditional independence of
annual maxima gives

```text
L_g(θ,s) = coefficient of z^k in ∏_i (f_i + p_i z)^n_i.
```

The coefficient counts each labelled outcome once. Equal offsets collapse
to the ordinary binomial law. Multiplying separately marginalized groups
would discard the shared offsets. No density Jacobian applies to a count.
For admitted positive finite thresholds, each feasible count has positive
probability bounded by one. As η increases without bound at bounded μ, it
tends to choose(N,k)/2^N with N = Σ n_i. Consequently the existing Gaussian
integrability bounds and divergent upper design means for estimated scale
are unchanged. Predictions remain true discharge.

The two-epoch calculation retains its previous summation order. With more
epochs the implementation multiplies the conditional polynomials using
NumPy logaddexp and truncates powers above the required count, indexing by
non-exceedances if fewer. Direct probability products lose finite log
likelihoods. For example, SciPy 1.16.3 returned negative infinity for
`poisson_binom.logpmf(120, [0.001] * 120)` although the exact log likelihood
is 120 ln(0.001) ≈ −828.93. Such draws can arise even when the fitted model
assigns substantial mass to the observed count. The log calculation uses
linear working storage in the smaller count and does not enumerate event dates.

## Reproduction and independent checks

After exporting the bundled examples, run in the export directory

```console
ffa fit --ams classified-exposure-three-epochs.json --settings classified-exposure-three-epochs-regional.json --output regional-rated
```

The synthetic 1998–2000 group has one exceedance. The two rating vectors are
(−0.35, 0.10, −0.20) and (0.45, −0.30, 0.25), with weights 0.35 and 0.65.
The [independent comparison](../../tests/test_two_epoch_counts.py) explicitly
sums three labelled outcomes and integrates over the bivariate prior with
160 and 240 Gauss-Legendre nodes per axis on [−10,10] in independent standard
Normal coordinates. This finite domain applies to the test only.

| Quantity | Quadrature | Seed 87, 4,000 draws |
| --- | ---: | ---: |
| Mean μ | 0.075869 | 0.078709 |
| Mean η | −0.474498 | −0.470911 |
| Expected true AEP at 2 m³/s | 0.184660 | 0.186769 |

All three means and three covariance entries agreed within six independent
reference sampling standard errors. The tests also enumerate all 128 labelled
outcomes of a seven-year, four-epoch group and exercise rare-event log tails,
overlap, unit mismatches, missing scenarios and the fixed-scale prior translation.
Precision remains `not_assessed` for reported outputs.

## Boundaries

Detection in true-flow coordinates requires a separate observation model,
including scenario-dependent support for measured exceedances. Incomplete
detection or undated magnitudes with rating require an identifiable reporting
law and cannot be deduced from a missing date. Overlapping training data
require a joint dependence model. Non-lognormal regional information needs
explicit source coordinates, support and moment checks. These cases,
unidentified native defaults and native qualification remain open. This
extension makes no claim about the behaviour of a proprietary implementation.
