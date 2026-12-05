# WP04 installed operational reliability

**Owner-stopped partial evidence.** Stage C is complete. Stage D is complete for n=20 and incomplete for n=60. The separate bootstrap profiles did not run.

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

## Execution commands and indexed resumption

Build from the study wheel source, pin the Python and numerical library versions above and install the wheel in a clean environment. Verify its digest and the import location. The commands below identify the original invocations and the planned profile, which was canceled. Each runner requires a clean checkout of its executed commit, an external evidence directory, the wheel file and host notes. Set `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `BLIS_NUM_THREADS` and `NUMEXPR_NUM_THREADS` to `1` before Python starts. In these PowerShell commands `$python` is the non-editable wheel environment. Use one coordinator per output directory.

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

## Stage D at the owner stop

The owner stopped the remaining scientific work at 07:30 Perth time on 1 December 2026. Stage D retained 151 completed workloads, seven interrupted workloads and 82 unstarted workloads out of 240 scheduled. The seven workers stopped and the queued B=24/48 profiles were canceled before execution. The stop preceded any substitute run or parameter change.

| Generating cell and workload | Completed / planned | Outer domain | Refit failure gate | Endpoint precision gate | Published | Covering |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| n=20, k=+0.45, B=48 | 100/100 | 52 | 48 | 0 | 0 | 0 |
| n=20, same first 20, B=48 | 20/20 | 10 | 10 | 0 | 0 | 0 |
| n=20, same first 20, B=200 | 20/20 | 10 | 10 | 0 | 0 | 0 |
| n=60, k=−0.6, B=48 | 18/100 | 0 | 17 | 1 | 0 | 0 |
| n=60, same paired design, B=200 | 13/20 | 0 | 13 | 0 | 0 | 0 |

For the complete n=20 cell at B=48, publication was 0/100 (95% Wilson 0–3.70%) and joint covering publication was 0/100 (0–3.70%). Conditional coverage had denominator zero and is undefined. For the predeclared n=20 paired subset, each budget had publication 0/20 (0–16.11%) and joint covering publication 0/20 (0–16.11%). Conditional coverage was undefined for both budgets. All 20 paired outer decisions and all 480 actual first-48 refit replays matched exactly. For completed n=60 workloads, the descriptive publication and joint fractions were both 0/18 (Wilson 0?17.59%) at B=48 and both 0/13 (0?22.81%) at B=200. Conditional coverage is undefined because the completed workloads published zero intervals. The n=60 rows above show completed workloads only. Execution stopped at unequal points in the two budgets. Final n=60 publication, conditional coverage and joint covering-publication estimates remain unresolved.

Across the two cells, 8,457 finished attempt journals survived, comprising 7,080 unique origin/index pairs and 1,377 matching prefix replays. The counts exclude any in-flight attempt whose return was never written. The independent reviewer verified all 151 completed workloads and all 689 journaled attempts from the seven interrupted workloads. All 33 completed paired point/refusal comparisons and their 1,104 available refit pairs matched. Another 273 overlapping attempts from incomplete pairs matched. Independent partial receipt SHA-256: `9b230562ba6226816a62f7914737b4def02b43dbf5b363c5b8b8dd826d7ad418`. The seven interrupted workloads are n=60 B=200 indices 13, 14, 15, 16, 17 and 18, with 191, 157, 104, 116, 54 and 33 durable attempts respectively, and B=48 index 18 with 34. Each retained prefix is contiguous. The external inventory identifies every completed, interrupted and unstarted index, preserves the CLI reports, per-origin failures and available endpoint brackets, and binds them to the original inputs. No replacement records were drawn.

## Runtime and scientific disposition

The implementation fits each of five H values and calibrates its standardized kurtosis residual at that candidate's fitted shape. This follows the fitted-distribution goodness-of-fit question in Wang and ARR. The provisional direct simulator uses 20 batches of 10,000 synthetic records per candidate. At n=60, evaluating all five transforms and sorts up to 60 million observations per selection. B=200 repeats that selection for each bootstrap record and can process up to 12 billion observations plus the outer point calculation. The normal pytest suite does not launch this study. [Wang (1998)](https://agupubs.onlinelibrary.wiley.com/doi/abs/10.1029/98WR02364) and [ARR Book 3, chapter 2](https://www.arr-software.org/pdfs/ARR_190514_Book3_V4.2.pdf).

A short diagnostic used only already-scheduled n=60 attempts. The seven-worker window completed 199 attempts in 119 seconds (100.3/minute). The median interval for its 173 timed successful refits was 4.36 seconds. With six workers temporarily parked, one worker completed 15 attempts in 38 seconds (23.7/minute), with a 2.64-second median for 14 timed successes. All six resumed immediately after this observation. The windows cover different origins and host loads. These measurements explain part of the per-refit slowdown and show a throughput benefit from parallelism. They cannot establish the required isolated B=24/48 profile, the peak memory of those workflows, or an end-to-end speedup from the in-place candidate. On the frozen n=60 point input the earlier source-core measurement was 0.825 s and the installed shared-host Stage C call was 9.225 s. Both platform and workload concurrency changed.

The observed fitted-domain refusals put a hard limit on what a larger calibration budget could improve for these inputs. Precision research has a narrower justification for cutoff-sensitive decisions. The seven seed-dependent admission differences identify that mechanism directly. The complete n=20 outer cell also shows that an admissible point fit can still yield no publishable interval under the zero-failure policy. Larger B improves attainable endpoint ranks while increasing the number of opportunities for a failed refit. The completed evidence supports retaining provisional status. Reuse of invariant random variates across fitted shapes warrants investigation as a performance question if resumed separately. Exact identities, unchanged gates, cross-runtime validation and independent review remain prerequisites for production adoption. The statistical policy and production code were unchanged.

## Software validation and review

Local Windows Python 3.11.16 passed pinned Ruff 0.16.6 lint and formatting (247 files), strict Pyright 1.1.414 (zero errors or warnings) and the complete suite (1,346 passed, one SciPy overflow warning in the existing estimated-scale failure test). The full suite ran on the working checkout during research and documentation edits. The acceptance worktree at `9e76985896f2449b81abec8ca67e3664d8617479` rebuilt and verified the distributions after the packaged method guidance changed. The study and rebuilt wheels each passed the repository's clean installed-wheel/CLI smoke outside the checkout. The duplicate full test invocation was canceled. The final research scripts passed the repository lint, format and type commands after the profiling change.

| Python 3.11 artifact | SHA-256 |
| --- | --- |
| Study wheel | `1282686d45a9320c14f090e5aba4e12bd894e1357743c806cc9a3fdec1b59139` |
| Study sdist | `a266a6a55b66a95e2fb33bfff8ecadc7a66869ee0edc90be1f37a0e9d7887787` |
| Documentation-updated acceptance wheel | `8787db317ee990e583834854df3cce45383e32e91d0ce4dbd73e59857f1b3dec` |
| Documentation-updated acceptance sdist | `d2981f7c03fd41ceca0cd5c648ab263f017d10b0174c609686b1647972a97eba` |

Per the owner's updated instruction, Assignment N ran qualification on Python 3.11 only and withdrew the 3.14 coordination request. Draft PR checks are separate from local qualification. Stage C and the n=20 Stage D cell have independent scientific and code review. The complete Stage D study, installed bootstrap profiling, general operating qualification, merge readiness and native equivalence remain open.

## Retained evidence

The external owner packet `wp04-reliability-stage-cd-partial-evidence.zip` contains 54,029 payloads plus the manifest, 56,923,411 bytes. SHA-256 `e95a63c8ab9f15189ee9eb1d5541be07b348949e2681bff85da1621ac1ad0610`. The internal `manifest.json` has SHA-256 `5f9faf0a4ede615db2470f93349ebab7739d449f66e5b29e2fe16fd116c0dbd7`. The packer reopened the ZIP and verified every payload hash and the manifest bytes. The packet is held outside Git and the distributions. It includes the final indexed workload inventory, partial independent review, per-case reports and journals, exact executed research scripts, validation logs and both distribution builds.
