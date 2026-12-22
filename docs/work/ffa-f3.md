# FFA-F3 · Published examples and posterior admission

[Issue #13](https://github.com/Chain-Frost/ffa-toolkit/issues/13), 22 December 2026.
The checks below use the #181 source tree at `15442fbfd46aef08be89768ca01e9996c9191c38`
with the FFA-F integration changes in progress on Linux CPython 3.11.18.
The diagnostics leave the production solver and acceptance tolerances unchanged.

## Replaying the Australian examples

Follow the [external transcription and command](../external-evidence.md#australian-rainfall-and-runoff).
The [ARR Book 3 v4.2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf)
transcription matched the pinned SHA-256. Three fresh CLI fits passed all 33
independent checks and matched 6 of 12 printed cells. The comparison correctly
exited 1. The UK series was outside this run.

**Styx.** Equation 3.2.73 approximates shape by a cubic in sample LH-skew.
Use the H=0 coefficients from Table 3.2.5, then solve the first two moment
equations for scale and location. The resulting location 100.659588 m³/s,
scale 104.156825 m³/s and ARR shape −0.218922929 reproduce all three
Table 3.2.13 parameters at three decimals. With this approximation the
1% AEP flow is 927.35 m³/s compared with 924.24 m³/s from numerical
inversion, a difference of about 0.34%. This explains the discrepancy
without identifying the original software build.

**Albert.** Section 2.8.7.1 names the installed source
`albertRvGaugedFlows.txt`. Section 2.8.10 restores all flows and
reports H=4. Replacing the root with the Table 3.2.5 H=4 cubic alone
leaves the same three printed flow discrepancies.

A separate exploratory calculation tests a possible transcription error.
In the descending series on printed page 88, the 28th entry breaks rank
order. Interchanging its tens and units digits makes it equal to the
29th entry and raises the count at or below 250 m³/s from 22 to 23,
as specified in §2.8.7.4.2. This is the only adjacent digit swap within
the integer part of that entry satisfying both checks. For a reproducible
sensitivity test on the verified input, take the third row as tuple `x`
and evaluate `independent` and `wang_diagnostic` in
[`compare_published_gev.py`](../../scripts/compare_published_gev.py)
at H=4 for `x` and for `x[:27] + (x[28],) + x[28:]`. Do not modify the
source file. The following values are calculated point flows in m³/s.

| Inputs and shape calculation | 10% | 2% | 1% | 0.2% |
| --- | ---: | ---: | ---: | ---: |
| Printed, numerical inversion | 1405.79 | 1782.36 | 1868.75 | 1983.19 |
| Printed, ARR cubic | 1405.81 | 1782.32 | 1868.68 | 1983.07 |
| Trial swap, numerical inversion | 1406.20 | 1782.08 | 1868.06 | 1981.67 |
| Trial swap, ARR cubic | 1406.22 | 1782.04 | 1868.00 | 1981.55 |

Both trial fits recover the 10%, 1% and 0.2% published integer flows.
All four calculations round to 1782 m³/s at 2% AEP. The printed 782
violates quantile ordering and falls below its tabulated lower limit.
A missing leading digit is plausible. No altered observation or target
earns a pass. Confirm both hypotheses against the original input and
report, including the precision used before publication.

## A support check for the published GEV posterior

[Lerat and Vaze (2025), Methods, equations 1–3](https://doi.org/10.1038/s43247-025-02307-z)
describe flat location and raw scale priors and a Gaussian shape prior.
The [CSIRO Northern Rivers report, Appendix H.3, equations 15–22](https://www.nema.gov.au/sites/default/files/2024-08/Characterisation%20of%20the%202022%20floods%20in%20the%20Northern%20Rivers%20region.pdf)
uses different priors including a catchment-area-dependent location law
and a Gaussian log-scale law. Its settings cannot fill gaps in the article.

A tied sample maximum matters even when large positive ARR shapes have
extremely small prior probability. Let the upper endpoint be
$u=τ+α/k$ for $k>0$, let $M$ be the largest exact peak and suppose it
occurs $m$ times. Holding $α>0$ and $k$ fixed, integration over $τ$
is integration over $d=u-M$ with unit Jacobian. At $M$ the GEV support
factor is $kd/α$. As $d$ approaches zero from above, the combined density
for those peaks is proportional asymptotically to $d^{m(1/k-1)}$.
Smaller observations retain positive finite densities. The endpoint
integral diverges if $m≥2$ and $k≥m/(m-1)$. With flat location and
positive raw scale on their full domains and an untruncated Gaussian
shape density, this happens on a set of positive prior measure.
The resulting normalising integral is infinite. This argument assumes
exact observations and full prior support. A different actual support
or a rounded-data likelihood requires its own analysis.

The [pinned read-only archive audit](../pyflood2022-validation.md)
now reports maximum multiplicity under `raw_peak_maximum_multiplicity`.
The new screen was run directly on the verified uncensored v5 archive.
It counts exact numerical ties in the source decimals, using all rows
per site and each single water-year omission. No missing years were filled.

| Maximum multiplicity | Full vectors | Single omissions |
| --- | ---: | ---: |
| 1 | 1082 | 42434 |
| 2 | 7 | 282 |
| 3 | 2 | 94 |
| 4 | 1 | 66 |
| 5 | 1 | 56 |
| 7 | 0 | 8 |
| 8 | 1 | 6 |
| Total | 1094 | 42946 |

The conditional obstruction applies to 12 full vectors and 512 omission
vectors. A unique maximum alone does not establish posterior propriety.
These are counts of potential input vectors only. The archive cannot
establish which inputs, precision, tie treatment or parameter bounds
were actually used in Stan. No historical posterior is classified as
improper from these counts. The [admission requirements](issue13-published-posterior-admission.md)
remain open. Obtain a bound input, model and output with documented
precision and support before attempting the first matched comparison.

## Bromfleet archive and independent posterior check

The [pinned v5 archive and station metadata](../pyflood2022-validation.md)
identify Queensland station 145102 as Albert River at Bromfleet. The
uncensored archive contains 86 annual peaks. **Zero** of the 50 printed
peaks have an exact decimal match, using multiset intersection with the
entire archive. This rules out taking a literal subset as the original input.
It does not identify the cause, confirm a transposition, or establish
whether rounding, rating versions or annual definitions differ.

To reproduce, place the verified `sites_info.csv` and `flood_data_v5.zip`
in an external directory. Transcribe only the 50 entries on ARR Book 3
v4.2 printed page 88 in reading order as a single ASCII row in `albert.csv`,
commas without spaces, original decimal spellings and one final newline.
Run `python -m scripts.audit_albert_posterior EXTERNAL_DIRECTORY` from the
checkout. All three inputs are pinned. The output contains aggregate
diagnostics only. Keep the source data outside the repository.

The two vectors provide separate numerical tests of the
[explicit flat lognormal model](../examples/bayesian-flat-estimated.json).
Use every peak once with synthetic sequence indices. No gap imputation,
year correspondence, censoring or threshold correction is implied. This
is a new mathematical comparison under a specified prior, independent
of the unresolved published GEV run. The program exit code tests the
posterior calculation only. Inspect the subset flag separately.

For natural log flows with mean m and sample SD s, adopt the flat measure
in location and log-SD. Conditional on u = s/σ, the location is Normal
with mean m and SD σ/√n. The law of (n−1)u² is chi-square with n−1
degrees of freedom. Integrate over u using SciPy QUADPACK. At returned
flow q and non-exceedance F, integrate the Normal CDF at
√n[(ln q−m)u/s−Φ⁻¹(F)] for the design limits and median, or at
(ln q−m)u/(s√(1+1/n)) for a future flow. This checks the inverse
Student and noncentral Student calculations without reusing either inverse.

For each vector test the median and 5th and 95th percentiles against
0.5, 0.05 and 0.95, plus the predictive quantile against F, at 10%, 2%,
1% and 0.2% AEP. The numerical screen requires absolute CDF residual plus
estimated integration error ≤ 1e-8, at most five parts per million of
the smallest tail. Integration estimates are diagnostic, not rigorous bounds.
Both sets passed 16/16 on Linux CPython 3.11.18. Maximum residuals were
3.39e-15 and 2.57e-12 respectively. Neither result supplies the original
Flike input or the historical Stan model, draws or sampling precision.
