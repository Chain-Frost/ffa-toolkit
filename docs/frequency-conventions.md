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
