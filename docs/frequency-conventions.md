# Frequency conventions at data exchange

For a **1% annual exceedance probability (AEP)**, enter `0.99` in
`non_exceedance_probabilities` or use `ffa init --non-exceedance 0.99`.
Entering `0.01` requests the opposite tail, a 99% AEP.

| Quantity | Convention for the same design level |
| --- | --- |
| Non-exceedance probability F | 0.99, the fraction supplied to the quantile calculation |
| AEP fraction | 1 − F = 0.01, used in result and frequency-coordinate tables |
| AEP percent | 100 × (1 − F) = 1%, used on the frequency plot axis |
| Annual-maxima return period | 1 / AEP fraction = 100 years |

The CLI requires strictly increasing F fractions between zero and one,
excluding both endpoints. It accepts no substitute AEP, exceedances per
year (EY) or average recurrence interval (ARI) fields. An EY rate counts
events and can exceed one. An ARI in years needs an explicit event or
annual-maxima convention. Check the source definition before preparing F.
A discharge unit conversion leaves all frequency coordinates unchanged.
FFA uses the exact physical scale from [Ryan Core](https://github.com/Chain-Frost/ryan-core) for declared
discharge conversions. For example, 2,500 L/s is 2.5 m³/s at the same annual
AEP.

## Compare a discharge with a regional estimate

Export a completed `ffa fit` report and retain its full output directory.
For a deterministic comparison, use the fitted quantile from `results.json`.
For a Bayesian report, select one named estimand and retain its meaning
alongside the value. An expected-parameter, posterior median or posterior
predictive quantile answers a different statistical question. Read the source
report for intervals and warnings.

In [Ryan Hydrology's worked comparison](https://github.com/Chain-Frost/ryan-hydrology/blob/main/docs/ffa-comparison.md), the reader
`read_ffa_comparison` selects a named point discharge estimand from the report
and carries the source unit, source report coordinates and comparison value
in m³/s. Align catchment and gauge, annual basis and AEP percent before
matching a regional estimate. Retain the reported annual AEP fraction when
present. A partial-series ARI of two years corresponds to about 39.35% annual
AEP under the Poisson assumption. An annual 1-in-2 event is 50% AEP.
