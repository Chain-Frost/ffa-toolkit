# Changelog

## Unreleased

- Compare rare flood estimates across passing LH shifts and inspect successful bootstrap reselections.
- Request numerical standard errors for expected AEP and predictive flow in fixed-shape GEV and LP3 exposure fits.
- Combine independent regional priors with measured lognormal rating scenarios and pool complete counts across multiple epochs.
- Plot bounded-shape GEV and LP3 with location or scale fixed and regional lognormal exposure with declared plotting positions.
- Check published GEV approximations independently while preserving the fitted estimator.

## Changes since 0.1.0a1

- Check rare-flow extrapolation and bootstrap availability in the deterministic reports.
  Compare Gumbel, GEV and LP3 on the same 40 annual peaks in the offline manual.
- Fit GEV and LP3 with a fixed scale and an explicit bounded shape prior. Choose a
  fixed or estimated location independently.
- Combine classified historical and grouped observations with shared rating for
  Gumbel and fixed-location, fixed-shape annual-maximum GP. Each period must
  belong to one measured rating epoch. These fits produce numerical reports only.
- Plot supported historical thresholds and censored ranks for Gumbel and fixed GP
  without rating adjustments. See the [examples](README.md#choosing-an-example).
- Compare [published GEV fits](docs/external-evidence.md#published-gev-fits-from-annual-peaks)
  and [bootstrap sensitivity](docs/work/wp04-budget-scale.md). Published differences
  remain documented. No native equivalence has been established.

## 0.1.0a1 — first alpha

- Install the `ffa-toolkit` distribution and run `ffa`. The internal namespace remains `ffa_methods`.
- Explore annual maxima with the bundled synthetic records, ordinary L-moments, fixed-H GEV
  LH-moments and selected Bayesian fits. Export static frequency reports for supported configurations.
- Check the [supported calculations](docs/initial-delivery-matrix.md) before combining options.
  General historical and censored reports, arbitrary prior and rating combinations, and wider
  operational reliability assessment remain incomplete. Unsupported combinations fail explicitly.
- This release preparation changes packaging and publication controls without changing numerical
  methods. No native Flike equivalence is claimed. Sustainable Use License 1.0 applies.
