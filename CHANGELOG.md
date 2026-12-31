# Changelog

## Unreleased

- Add installed discovery recipes for ordinary LP3, fixed-H GEV support diagnostics
  and same-series comparison of Gumbel, GEV and LP3 at common AEPs.

- Rename the internal import namespace to `ffa_toolkit` to match the distribution.
  The `ffa` CLI and numerical methods are unchanged; update internal imports and
  `python -m ffa_toolkit` invocations. The former namespace is not installed.

- Publish Perth calendar versions as `YY.M.D.N`. Install with `python -m pip install ffa-toolkit`.

- Follow the [engineering guide](docs/engineering-guide.md) and updated offline manual
  from data preparation through model comparison and replay. The README plot comes
  from the bundled ordinary Gumbel example.

## Engineering workflows since the first alpha

These entries describe changes on main. Check the [release history](https://github.com/Chain-Frost/ffa-toolkit/releases)
and installed capabilities for the contents of a particular alpha.

- Extract candidate annual peaks and quality evidence from DWER daily cross-tabs.
- Screen annual maxima against that evidence and record analyst-approved decisions separately.
- Declare discharge units across CSV, classified exposure, marked history and low-flow workflows.
  Fit depths in metres or convert elevations using a common datum and fixed reference.
- Inspect inputs, initialise examples, export schemas and compare saved reports.
  Use `ffa agent-usage` for offline automation guidance.
- Use Ryan Core for unit conversion and output handling. Check the frequency coordinate,
  discharge units and point estimate before exchanging results with Ryan Hydrology.

- Compare rare flood estimates across passing LH shifts and inspect successful bootstrap reselections.
- Request numerical standard errors for expected AEP and predictive flow in fixed-shape GEV and LP3 exposure fits.
- Combine independent regional priors with measured lognormal rating scenarios and pool complete counts across multiple epochs.
- Plot bounded-shape GEV and LP3 with location or scale fixed and regional lognormal exposure with declared plotting positions.
- Check published GEV approximations independently while preserving the fitted estimator.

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
