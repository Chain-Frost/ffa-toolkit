# WP04 installed operational reliability

The prospective study tests the provisional five-candidate GEV selector and the availability and coverage of its selected-H bootstrap limits. The [frozen design](wp04-reliability-protocol.md), [execution notes](wp04-reliability-execution-notes.md) and [earlier Stage A/B evidence](wp04-reliability-stage-ab-evidence.md) specify the settings and limits. Results apply to synthetic, complete, positive annual maxima at the stated generating laws.

## Execution and custody

| Item | Identity |
| --- | --- |
| Actual main base, including #70 and #83 | `163ca0604cb1473a5cda13c41b93cb4e52712ab4` |
| Frozen design | `249faaf46da34e983700005aa32ffa3b7b0d3614` |
| Study wheel source | `458f656c90a63c9d65c41fd40d577b53c4f8e69d` |
| Non-editable study wheel SHA-256 | `1282686d45a9320c14f090e5aba4e12bd894e1357743c806cc9a3fdec1b59139` |
| Stage D runner | `c3bc7bd75bb44c077b8e99306de0cdeca0aada49` |
| Stage C runner | `55baa8a09f8c50039f1925e2341c39dfbc654468` |
| Profile runner with process peak memory | `3139f0a3ee9f748a5d4bdc901e33d5f4bbdd266f` |
| Postprocessing | `278c06d8266472b1ca04aa83bc1d94fb40dc183b` |
| Original Stage A/B archive SHA-256 | `35d3ecc68b087ef040c539d0c8043be6a6d91c384616747f98cbcb943cac2b47` |
| Original Stage A/B manifest SHA-256 | `62bf867d023ab7fa23925013f0298606bf30dea9adcf77201c3a9d499d1f9c56` |

The archive and its manifest matched the prospective evidence register. All 57 payload hashes and ZIP CRCs passed readback. Stage C read the original hexadecimal binary64 inputs and corresponding Stage A fit rows directly from the archive. The reader checked indices, n, generating shape, seed and fitted-envelope pattern. The original executed Stage A/B script blobs remain pinned in the [earlier register](wp04-reliability-stage-ab-evidence.md). The later lint, formatting and typing edits were made after those studies.

The study used Windows, Python 3.11.16, NumPy 2.4.6 and SciPy 1.16.3 on an AMD Ryzen 7 7700X with eight cores and 16 logical processors. All five numerical-library thread limits were set to one before starting Python. Stage C used four worker processes and Stage D used seven on a shared host. Each worker called the installed CLI entry point with the accepted operational audit helper. The independent review verified all 109 installed package members against the study wheel. The package sources were identical at both runner revisions. The acceptance wheel built after the method guidance update has its own identity below.

## Reproducing or resuming an indexed execution

Build from the study wheel source, pin the Python and numerical library versions above and install the wheel in a clean environment. Verify its digest and the import location. Each runner requires a clean checkout of its executed commit, an external evidence directory, the wheel file and host notes. Set `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `BLIS_NUM_THREADS` and `NUMEXPR_NUM_THREADS` to `1` before Python starts. In these PowerShell commands `$python` is the non-editable wheel environment. Use one coordinator per output directory.

```powershell
# At c3bc7bd, run Stage D or resume the original indexed execution.
& $python -m scripts.wp04_reliability_bootstrap --output $stageD --wheel $wheel --source-sha (git rev-parse HEAD) --hardware-notes $notesD --workers 7

# At 55baa8a, use the supplied archive for Stage C.
& $python -m scripts.wp04_reliability_selection selection --archive $stageAB --output $stageC --wheel $wheel --source-sha (git rev-parse HEAD) --hardware-notes $notesC --workers 4
# At 3139f0a, profile each original case in a fresh process.
& $python -m scripts.wp04_reliability_selection profile --archive $stageAB --output $profiles --wheel $wheel --source-sha (git rev-parse HEAD) --hardware-notes $profileNotes --workers 1

# At the recorded postprocessing revision, read completed evidence without refitting.
& $python -m scripts.wp04_reliability_results c $stageC $selectionSummary
& $python -m scripts.wp04_reliability_results first-three $stageC $candidateSummary
& $python -m scripts.wp04_reliability_results d $stageD $bootstrapSummary
& $python -m scripts.wp04_reliability_results profile $profiles $profileSummary
```

Stage D's observer recorded the original installed attempt return and successful quantile after each indexed refit. On resumption an existing attempt is bound to the same input, configuration, source, runtime and uniform-stream hash. The independent verifier checked attempt order, RNG hashes, H, failures and quantiles, as well as the CLI's published or refused interval. Only the predeclared paired subset ran both budgets. For outer refusals the two invocations have no refit prefix.


## Stage C installed selection

All 4,800 scheduled calls completed. The CLI admitted 3,025 calls, including 38 that evaluated all five candidates and returned no passing H. It refused 1,736 calls because at least one fitted shape fell outside the envelope and 39 because a candidate's calibration bounds straddled the specified cutoff. There were zero variance-budget, numerical or other refusals. Each of the 434 original out-of-envelope records accounts for four domain refusals. These workload counts include repeated settings on the same record.

| Comparison | Admission disagreements / pairs | H or no-pass disagreements / jointly admitted pairs |
| --- | ---: | ---: |
| Change seed at fixed cutoff | 7 / 2,400 | 0 / 1,509 |
| Change cutoff at fixed seed | 39 / 2,400 | 110 / 1,493 |

All seven seed-dependent admission differences were cutoff straddles. They occurred at n=20, k=+0.45 (index 42), n=30, k=−0.8 (55), n=60, k=−0.8 (75), n=60, k=−0.6 (33, 77) and n=60, k=+0.45 (16, 91). The admitted partner and the refused partner used the same record, fitted envelope and cutoff. A different cutoff changes the selection rule. The 110 changes under that comparison measure sensitivity to the declared rule.

Of the 48 cell/seed/cutoff settings, 34 met the high-refusal screen and 14 were indeterminate. None met the low-refusal screen. Every retained cell already contained at least six fitted-domain refusals per 100 records. At fixed cutoff, 14 of the 24 cell/cutoff combinations met the seed-stability criterion. With zero observed differences, at least 73 jointly admitted records are needed to put the marginal Wilson upper bound at or below 5%. The three k=+0.6 cells had at most 19, 18 and 18 eligible records respectively. The aggregate pair counts above are workload totals. Statistical interpretation uses the individual cells.

The [selection table](wp04-reliability-selection.csv) gives each all-record refusal count and Wilson interval, eligibility, causes, H-specific rejections and selected H counts. Use the admitted column as denominator for the H counts. The [pair table](wp04-reliability-pairs.csv) gives both denominators and marginal 95% Wilson intervals for each of the 48 comparisons. The full external summary also gives the H-specific Wilson intervals and refusal conditional on eligibility.

Independent replays checked all 144 first-three configurations, including refusals. At their retained shapes, all 720 deterministic candidate checks met the frozen limits. Maximum ratio and point errors were 1.19e-13 and 5.33e-14 m³/s. Calibration produced z and bounds for 412 candidate rows. For the remaining 308 the point procedure stopped before returning a calibrated variance. The supplement retains independent and installed residuals for those rows and leaves z undefined.

A separate reviewer checked all 1,200 original inputs and fit rows, all 4,800 installed calls, all 144 decision replays, all 48 stream summaries and all 48 pair summaries. Independent Wilson limits agreed to 5e-15. The read-only review receipt is `independent-selection-review.json` (SHA-256 `852ae705a5b422ae9ff1222c5913e79e347ae63ce356a7a7158822f69b56ab86`). The Stage C summary SHA-256 is `c595f3189f0088084100ee017e1ab89015240b69fc21a752ec4d3e2aa523f69b`.

