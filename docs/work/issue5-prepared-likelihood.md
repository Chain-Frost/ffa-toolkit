# FFA2-B — Prepare classified likelihood data once

Refs #5, #9, #13. Base: `0dc2019cb76afe60fa0383a36201f08e00df08dc` (main after actual #104 squash merge). Initial implementation used #104 head `60b5deac3a57ccf467b34fca88495f86bc17590d`; its tree `19acb7caf70ea4039fea44481ed11621dbdf674b` exactly matches this main. The unpublished assignment branch was rebased before opening the PR. No changes to the inference algorithm, priors, sampling controls, source/settings identity, distribution kernels, or interval quadrature.

## Caller and contract review

The fixed/estimated lognormal, fixed/estimated-scale GEV/LP3, Gumbel/fixed-location GP and classified exposure bindings previously consumed only the scalar from a newly allocated ledger at every likelihood call (including curvature/proposal evaluation). The preparation boundary now validates disjoint intervals and classified records once during binding. The existing more restrictive model/source checks still apply. The immutable prepared object retains ledger order, precomputed binomial multiplicities and the fixed data required by each contribution. Both scalar and ledger paths share the same contribution code and invalid-value checks. Missing/excluded terms remain zero and explicitly excluded; exact year-labelled historical densities are unconditional, and the exchangeable counts cover only the remaining years. Direct tails, narrow-interval behaviour, support and explicit failures are unchanged.

`log_likelihood` remains a one-off convenience for ledger consumers. `likelihood_integration.py`, rating-error marginalization and RNG are unchanged. `ClassifiedFamilySource.validate_source()` initializes `prepared_likelihood` for derived bindings; FFA2-A owns the shape model hookup (`self.prepared_likelihood.log_value(self.kernel(values))`). No shape source changes in this PR. Existing #89 and remaining family PRs must preserve their specific admission constraints when integrating.

## Implementation and hosted validation

The implementation measured here is [332ce1b](https://github.com/Chain-Frost/ffa-toolkit/commit/332ce1b686568f512a68a6d7a7bfb7e44d495a83)
on the base recorded above. [Windows quality run 46914191472](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46914191472)
passed Ruff lint and format, strict Pyright, 1,373 routine tests, wheel and sdist build and verification,
and clean installed-wheel/CLI smoke. The routine selection uses the deferrals in #116. Exact-head Codex
review reported no findings, and the coordinator's static science review found no material change in
the likelihood expressions. See [PR #147](https://github.com/Chain-Frost/ffa-toolkit/pull/147).

## Local Windows performance acceptance

Measured 3 December 2026 on Windows 10 Pro x64 build 19045, AMD Ryzen 7 7700X (8 cores, 16 logical
processors), Balanced power plan, CPython 3.11.16, NumPy 2.4.6 and SciPy 1.16.3. Separate worktrees and
fresh virtual environments used non-editable wheels from the specified commits. Both built distributions
passed the repository verification script. Baseline wheel SHA-256
`2f4e0afc0c4873fa2748e3056c0df5009ab03068af15d84e96bf2705daa15026`, candidate
`11e5e81f29e1f4e27db189d8db16c40a6241e44a7ed2f86e8deee6a118eb5f48`.

Each workload used one discarded warm-up pair and seven measured pairs with alternating baseline-first
and candidate-first order. Only one benchmark arm ran at a time. The harness set OpenBLAS, OMP and MKL
thread limits to one. CLI time is wall-clock duration of a fresh installed `ffa fit` process outside
both checkouts through publication of the report and input snapshots. It includes process startup,
parsing, fitting, any configured precision audits, output calculations and writing. Exposure also
used the smoke script's `--frequency-report` option. All sources, settings, seeds and draw counts came
from the packaged examples without modification.

Preparation times average 4,000 calls per repetition against already parsed evidence. The baseline
column measures exposure validation alone because baseline has no standalone preparation stage.
The candidate column measures `prepare_likelihood`, including exposure validation and construction of
the classified terms and count constants. Candidate scalar timings use one prepared object across all
vectors. Each repetition evaluates 128 prebuilt kernels 32 times (4,096 calls), excluding kernel
construction from the timer. Vectors use the prior means as centers, adding
`0.08 * (((i * (2*j + 1) + 13*j) % 128) / 127 - 0.5)` to coordinate `j` for indices `i = 0..127`.
For bounded LP3 the prior maps those innovations to physical coordinates before kernel construction.

The baseline scalar call is `log_likelihood(kernel, series, ...).log_value` and the candidate scalar
call is `prepared.log_value(kernel)`. The rating sentinel runs the actual joint marginal likelihood
with the same two epochs and two scenarios. The existing bounded LP3 sentinel uses the one-off
`log_likelihood(...).log_value` call on both revisions. The ratio columns show the median of
baseline/candidate ratios for individual pairs. The CLI ratio also shows its observed minimum and
maximum. The rows column counts exact/left/right/interval/missing/excluded annual records.

| Case | Rows | Draws / seed | Prep µs baseline / candidate | Scalar µs baseline / candidate | Scalar ratio | CLI s baseline / candidate | CLI ratio (range) |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| LN exact | 3/0/0/0/0/0 | 1,800 / 51 + 52, 53 audits | 0.69 / 4.06 | 9.33 / 5.15 | 1.82x | 1.616 / 1.521 | 1.05x (0.56–1.33) |
| LN mixed | 2/1/1/0/0/0 | 4,000 / 87 | 0.75 / 5.29 | 11.32 / 6.48 | 1.78x | 1.598 / 1.553 | 0.97x (0.83–1.14) |
| GEV fixed | 3/0/0/0/0/0 | 256 / 87 | 0.67 / 4.23 | 210.35 / 204.37 | 1.02x | 1.869 / 1.973 | 0.94x (0.89–1.29) |
| GEV estimated | 3/0/0/0/0/0 | 256 / 87 | 0.68 / 4.22 | 272.76 / 274.26 | 1.00x | 2.325 / 2.390 | 0.95x (0.90–1.14) |
| LP3 fixed | 3/0/0/0/0/0 | 256 / 87 | 0.73 / 4.51 | 89.47 / 81.86 | 1.09x | 1.418 / 1.360 | 1.02x (0.83–1.12) |
| LP3 estimated | 3/0/0/0/0/0 | 256 / 87 | 0.68 / 4.17 | 204.84 / 201.60 | 1.03x | 1.813 / 1.899 | 0.93x (0.86–1.15) |
| Gumbel | 2/1/1/1/1/1 | 1,600 / 87 | 1.03 / 7.88 | 403.87 / 384.54 | 1.05x | 1.972 / 1.915 | 1.03x (0.91–1.12) |
| GP | 2/1/1/1/1/1 | 1,600 / 87 | 1.04 / 7.91 | 60.89 / 51.96 | 1.17x | 1.214 / 1.153 | 1.04x (0.87–1.19) |
| Exposure | 4/0/0/0/0/0 + 1 group / 1 historical period | 1,600 / 87 | 1.07 / 7.64 | 20.73 / 13.01 | 1.60x | 0.966 / 0.939 | 1.03x (0.98–1.10) |
| Rating | 3/0/0/0/0/0 | 4,000 / 87 | - | 30.74 / 37.18 | 0.83x | 1.122 / 1.116 | 1.01x (0.90–1.08) |
| Bounded LP3 | 2/1/1/1/1/1 | 1,600 / 87 | 1.04 / 7.84 | 735.70 / 715.95 | 1.02x | 2.958 / 2.962 | 1.00x (0.91–1.04) |

### Numerical replay and performance findings

All 176 installed fits in the primary run, including warm-ups, succeeded. Report artifacts were
byte-identical within each workload across both wheels and every replay, including numerical JSON/CSV,
text reports, original source and settings snapshots, and exposure plot and position files. The maximum
absolute report value difference was 0.0. All 1,408 workload/vector combinations had finite scalar values
and a maximum absolute log-likelihood difference of 0.0 across wheels and repetitions. For the ten
non-rating cases, the one-off ledgers also matched term by term in source, inclusion, order and value.

- Preparation on the prepared production paths cost 4.06–7.91 µs per workload. Repeated evaluation
  sped up 1.82x for exact lognormal, 1.78x for mixed lognormal, and 1.60x for classified exposure by
  median paired ratio. GP reached 1.17x. The remaining prepared paths ranged from 1.00x to 1.09x.
- End-to-end median paired ratios ranged from 0.93x to 1.05x. Each case had pairs on both sides of
  parity. GEV fixed-scale and LP3 estimated-scale showed the largest initial paired wall-time
  penalties. A separate rerun, with both arms pinned to the same logical CPU (affinity mask 0x8000)
  and the same warm-up and pairing protocol, measured GEV fixed-scale at 1.334 s to 1.448 s,
  0.89x (range 0.85–1.51x), and LP3 estimated-scale at 1.754 s to 2.010 s, 0.99x (range 0.69–1.28x).
  A diagnostic using process CPU time inside the already-imported installed GEV fixed-scale CLI
  entry point measured 0.422 s to 0.422 s, 1.00x (range 0.87–1.08x).
  Both follow-ups produced identical report bytes. The shared workstation was also running other
  jobs. Fixed GEV showed a recurring wall-time penalty, while its repeated likelihood and the
  post-import CPU check did not establish a corresponding compute penalty. The source of the
  wall-time difference remains unresolved.
- Shared rating's one-off ledger path rose from 30.74 to 37.18 µs per marginal evaluation
  (0.83x median paired ratio). Its complete fit was comparable at 1.122 s and 1.116 s.
  The existing bounded LP3 path was comparable both per evaluation and end to end.
  That sentinel measures the pre-hookup implementation.

This evidence covers small synthetic installed examples with three to seven annual rows and one
classified ten-year exposure example. No production correction was made in the acceptance record.
The coordinator integrated A2 in [#148](https://github.com/Chain-Frost/ffa-toolkit/pull/148) at
`1b5c04a9fc8f1b32e441c294bfbb8625dfdfa8cd` on the held #147 branch. A2 calls the inherited
prepared evaluator for bounded shape. [B+A2 routine quality](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46914956510)
passed on the tree-identical reviewed child. The shared campaign after A1 integration owns the paired
composed results and applicable full two-seed independent comparators. Native compatibility evidence
remains separate.

### Source and settings SHA-256

Filenames are relative to [the installed example sources](../examples/).

| Case | Source | Source SHA-256 | Settings | Settings SHA-256 |
| --- | --- | --- | --- | --- |
| LN exact | `bayesian-fixed-ams.csv` | `a0b3e40aac54c71e3622084420caa1294c93dad60cca0f5f037992ec87e85b05` | `bayesian-fixed-settings.json` | `74ce679745fa8df1e490abed633fd80f94d1744d83d72a8749247b3e31eb097b` |
| LN mixed | `bayesian-censored-ams.csv` | `b85bc34b8f718970680dbd4c21a64d473f0d71fcaa72b2d0a4bd9ec39e4755c9` | `bayesian-censored-settings.json` | `8d433573fa244f4b7412e6c65de9d91744c8e27ec995f5e3cef0f7cce248cec5` |
| GEV fixed | `bayesian-fixed-shape-ams.csv` | `d68ba599ae24bfb94d8cc10aab32d5e4513dc3a51bc9b29e9e72abc4246d5ba6` | `bayesian-fixed-shape-gev-fixed.json` | `29623116acea50bb9e887047706ca8a63b7b1aadcef2175fda130036e4e716fc` |
| GEV estimated | `bayesian-fixed-shape-ams.csv` | `d68ba599ae24bfb94d8cc10aab32d5e4513dc3a51bc9b29e9e72abc4246d5ba6` | `bayesian-fixed-shape-gev-estimated.json` | `d4da84c15102658313d51d427a9123c4c61053eb2092105199150de81116567e` |
| LP3 fixed | `bayesian-fixed-shape-ams.csv` | `d68ba599ae24bfb94d8cc10aab32d5e4513dc3a51bc9b29e9e72abc4246d5ba6` | `bayesian-fixed-shape-lp3-fixed.json` | `96050239ee582ac6ed53a1e8f25d27a316a96f81a24be3e552840222444db127` |
| LP3 estimated | `bayesian-fixed-shape-ams.csv` | `d68ba599ae24bfb94d8cc10aab32d5e4513dc3a51bc9b29e9e72abc4246d5ba6` | `bayesian-fixed-shape-lp3-estimated.json` | `ffa9625708bb2a4fa8e56933c21656d344114c04ecdedfb644f91a2f263292a7` |
| Gumbel | `bayesian-additional-ams.csv` | `cd599496c9f64d5e77e42afd23bde63db4bacce73a44be0c51e291fe7f443377` | `bayesian-gumbel-settings.json` | `8a2a28baf7319c6319b2eae4395349952d4460148d05e4e433198e020b232ba4` |
| GP | `bayesian-additional-ams.csv` | `cd599496c9f64d5e77e42afd23bde63db4bacce73a44be0c51e291fe7f443377` | `bayesian-gp-settings.json` | `91028ce1296d7e9d36013e451f24c8c787d4ba2d676cee14181bf7b2711455e5` |
| Exposure | `classified-exposure.json` | `837605932fe34585d0b7bff4db386cd16d2d87e9b5e264a30ddb70c53d5a1f19` | `classified-exposure-settings.json` | `c0aaa46c9a01e0e684bdcbaaee7fad8b1ecdc4d9706bc758134714e557656291` |
| Rating | `bayesian-shared-rating-ams.csv` | `b617fef9fef13807481756ed258d616e6961d8d4698e1785c68609c632fea112` | `bayesian-shared-rating-settings.json` | `209451a4149e6e80a11219caa9553fba19d460225f2a09fe0e7cda1fca4f76aa` |
| Bounded LP3 | `bayesian-shape-ams.csv` | `f715e44b204a4252886d1c99a08893132936691824028841060af94b84a00e83` | `bayesian-shape-settings.json` | `a35f74f406523b68e4f369b4ffd2feceb08b29c18db84c6a9e56cce74897c93c` |
