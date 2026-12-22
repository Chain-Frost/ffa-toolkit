# Selected H and sensitivity of design flows

## Prospective check

Use the same records at 10% and 1% AEP. For 20 and 60 years, cross each
length with ARR shape -0.2 and +0.3 in that order. In each of the four
cells generate eight independent synthetic records from the existing
`synthetic_record` inverse (location 20, scale 1 m³/s) using a fresh Python
Random stream seeded at 2027122200 plus the zero-based cell number. Retain
all refusals. Use `settings_selected()` with calibration seed 7, cutoff 1.96,
all five shifts, no bootstrap and the two requested probabilities. Keep the
lowest passing H. Independently recompute every passing quantile using
SciPy's GEV inverse with the reported parameters and check agreement to
1e-9 m³/s absolute. Report counts of selected records and those with two or
more passing candidates. For the latter, compare median within-record
ranges across passing H at each probability. This measures sensitivity to
H conditional on that set. It cannot estimate sampling coverage or justify
choosing another H.

## Results

Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3, using the development
checkout based on [#181](https://github.com/Chain-Frost/ffa-toolkit/pull/181).
The source was a complete Year,AMS record starting at 1950, with Python float
strings in generation order. The run used `calculate_from_bytes`, with
`scripts.wp04_operational_audit.settings_selected` and both probabilities in
ascending order. For each passing H, the check compared `fit_gev_lh` at each
probability with `genextreme.ppf(F, k, loc=location, scale=scale)` from the
candidate diagnostics. It also checked that all selected points and each
reported F=0.99 sensitivity value matched those same fixed-H evaluations
exactly. All 260 comparisons with SciPy agreed within 7.11e-15 m³/s.

| Years | ARR k | Selected / 8 | Multiple passing H / 8 | Median range at 10% AEP (m³/s) | Median range at 1% AEP (m³/s) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | -0.2 | 6 | 6 | 0.1664 | 0.5566 |
| 20 | +0.3 | 6 | 6 | 0.0375 | 0.3537 |
| 60 | -0.2 | 8 | 7 | 0.0784 | 0.3195 |
| 60 | +0.3 | 8 | 8 | 0.0312 | 0.1928 |

Of 32 records, 26 selected H=0 and two selected H=2. Each short-record
cell had one variance refusal. The other short-record refusals were an
unresolved cutoff at k=-0.2 and a fitted-domain failure at k=+0.3.
In each cell the median range grew towards the rarer flow. These small
samples cannot establish population rates. Inspect the reported flows
alongside each candidate's support. Passing the cutoff alone gives no
assurance that a fit describes every observation.

## Research disposition and limits

- [#99](https://github.com/Chain-Frost/ffa-toolkit/pull/99) at
  `6e0d29c2d39bd71168a67618de5eead3860c2bdc` records an owner-stopped
  investigation. Preserve the 4,800 Stage C calls and 151 completed
  Stage D workloads separately from seven interrupted and 82 unstarted
  workloads. Retain the evidence on its research branch. Do not reconstruct
  full rates from partial records or restart that campaign.
- [#105](https://github.com/Chain-Frost/ffa-toolkit/pull/105) at
  `3a5795bd666345835b7163702b845ab4562d38ec` retains a prototype and
  unqualified variance interpolation. The bounded exact-stream reuse
  already landed in [#109](https://github.com/Chain-Frost/ffa-toolkit/pull/109).
  Retain the experiment separately. No near-gate verification supports
  replacing the production calibration with the surface.

The [tail pilot](wp04-tail-coverage.md) and [paired budget study](wp04-budget-scale.md)
show that a precise bootstrap endpoint can still miss the generating
quantile. No new refusal threshold follows from this experiment. Keep
all existing refusal rules, record the successful reselections separately
from failed attempts and withhold claims of nominal coverage. Operational
coverage of selected-H intervals across the intended tails remains open
under [#2](https://github.com/Chain-Frost/ffa-toolkit/issues/2).
