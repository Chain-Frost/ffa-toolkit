# WP04 operational evidence register

Status: frozen hosted operational study executed and audited; corrected-head quality validation and independent scientific review pending.
Source revision `b17c0ef1e17305e72c5b355fad7c1c4984ee8367`. Protocol: [prospective operational qualification](wp04-operational-qualification-protocol.md).
No changes to scientific gates. This register records bounded evidence, including failed and indeterminate operational criteria; it does not establish universal availability or native equivalence.

## Uncertainty in the retained production study

The counts below come from [the 600-record audit](wp04-direct-lh-held-out-validation.md).
Intervals are two-sided 95% Wilson score intervals: for p=x/n and z=1.959963984540054,
center=(p+z²/(2n))/(1+z²/n) and half-width=z sqrt(p(1-p)/n+z²/(4n²))/(1+z²/n).
They describe marginal binomial proportions under the sampled generating laws and
fixed calibration streams, not simultaneous bounds or a guarantee for every record.
The two seeds and five candidate H values are paired, not independent populations.

| n | Generating ARR k | Fitted-domain refusal [95% CI] |
| ---: | ---: | ---: |
| 20 | -0.3 | 6/100 [2.78, 12.48]% |
| 20 | 0 | 8/100 [4.11, 15.00]% |
| 20 | +0.3 | 34/100 [25.46, 43.72]% |
| 60 | -0.3 | 1/100 [0.18, 5.45]% |
| 60 | 0 | 1/100 [0.18, 5.45]% |
| 60 | +0.3 | 5/100 [2.15, 11.18]% |
| All cells (descriptive count only) | — | 55/600 [7.11, 11.74]% |

The pooled count is a mixture of different generating laws; the pooled interval is
only a descriptive Wilson calculation and is not a homogeneous-domain inference.

| n | k | Cutoff | All-record refusal seed 20261128 | All-record refusal seed 20261129 | Paired selection disagreements |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | -0.3 | 1.96 | 13/100 [7.76, 20.98]% | 9/100 [4.81, 16.23]% | 0/87 [0.00, 4.23]% |
| 20 | -0.3 | 2.5758293 | 11/100 [6.25, 18.63]% | 6/100 [2.78, 12.48]% | 0/89 [0.00, 4.14]% |
| 20 | 0 | 1.96 | 12/100 [7.00, 19.81]% | 12/100 [7.00, 19.81]% | 0/88 [0.00, 4.18]% |
| 20 | 0 | 2.5758293 | 8/100 [4.11, 15.00]% | 8/100 [4.11, 15.00]% | 0/92 [0.00, 4.01]% |
| 20 | +0.3 | 1.96 | 34/100 [25.46, 43.72]% | 34/100 [25.46, 43.72]% | 0/66 [0.00, 5.50]% |
| 20 | +0.3 | 2.5758293 | 34/100 [25.46, 43.72]% | 34/100 [25.46, 43.72]% | 0/66 [0.00, 5.50]% |
| 60 | -0.3 | 1.96 | 2/100 [0.55, 7.00]% | 2/100 [0.55, 7.00]% | 0/98 [0.00, 3.77]% |
| 60 | -0.3 | 2.5758293 | 1/100 [0.18, 5.45]% | 1/100 [0.18, 5.45]% | 0/99 [0.00, 3.74]% |
| 60 | 0 | 1.96 | 1/100 [0.18, 5.45]% | 1/100 [0.18, 5.45]% | 0/99 [0.00, 3.74]% |
| 60 | 0 | 2.5758293 | 1/100 [0.18, 5.45]% | 1/100 [0.18, 5.45]% | 0/99 [0.00, 3.74]% |
| 60 | +0.3 | 1.96 | 6/100 [2.78, 12.48]% | 6/100 [2.78, 12.48]% | 0/94 [0.00, 3.93]% |
| 60 | +0.3 | 2.5758293 | 7/100 [3.43, 13.75]% | 7/100 [3.43, 13.75]% | 0/93 [0.00, 3.97]% |

Under the newly proposed 10% operational screen, n=20,k=+0.3 is high-refusal for
both cutoffs and both seeds. The n=60, k=-0.3 and 0 cells meet the low-refusal
screen on both seeds/cutoffs. The other cell/cutoff decisions are reported
individually above; any upper bound greater than 10% with lower bound <=10%
is indeterminate. This is retrospective application of a prospective usability
screen, not a new acceptance rule. Zero selection differences in all paired
cells are reassuring but do not imply stability when either stream refuses.
In particular, 0/66 paired disagreements has an upper Wilson bound just above
5%, so it does not meet the proposed per-cell stability screen.

## Individual H rejection, conditional on admission

Each entry below is x/admitted count with a marginal 95% Wilson interval (%).
No nominal-size equivalence or independence across H or seeds is asserted.

| n | k | Cutoff | Seed | H=0 | H=1 | H=2 | H=3 | H=4 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | -0.3 | 1.96 | 20261128 | 4/87 [1.80, 11.23]% | 2/87 [0.63, 8.00]% | 1/87 [0.20, 6.23]% | 2/87 [0.63, 8.00]% | 3/87 [1.18, 9.65]% |
| 20 | -0.3 | 1.96 | 20261129 | 4/91 [1.72, 10.76]% | 3/91 [1.13, 9.25]% | 1/91 [0.19, 5.96]% | 2/91 [0.60, 7.66]% | 3/91 [1.13, 9.25]% |
| 20 | -0.3 | 2.5758293 | 20261128 | 0/89 [0.00, 4.14]% | 1/89 [0.20, 6.09]% | 0/89 [0.00, 4.14]% | 0/89 [0.00, 4.14]% | 0/89 [0.00, 4.14]% |
| 20 | -0.3 | 2.5758293 | 20261129 | 0/94 [0.00, 3.93]% | 1/94 [0.19, 5.78]% | 0/94 [0.00, 3.93]% | 1/94 [0.19, 5.78]% | 1/94 [0.19, 5.78]% |
| 20 | 0 | 1.96 | 20261128 | 2/88 [0.63, 7.91]% | 5/88 [2.45, 12.62]% | 3/88 [1.17, 9.55]% | 2/88 [0.63, 7.91]% | 6/88 [3.16, 14.09]% |
| 20 | 0 | 1.96 | 20261129 | 2/88 [0.63, 7.91]% | 5/88 [2.45, 12.62]% | 3/88 [1.17, 9.55]% | 2/88 [0.63, 7.91]% | 6/88 [3.16, 14.09]% |
| 20 | 0 | 2.5758293 | 20261128 | 1/92 [0.19, 5.90]% | 1/92 [0.19, 5.90]% | 2/92 [0.60, 7.58]% | 2/92 [0.60, 7.58]% | 1/92 [0.19, 5.90]% |
| 20 | 0 | 2.5758293 | 20261129 | 1/92 [0.19, 5.90]% | 1/92 [0.19, 5.90]% | 2/92 [0.60, 7.58]% | 2/92 [0.60, 7.58]% | 1/92 [0.19, 5.90]% |
| 20 | +0.3 | 1.96 | 20261128 | 3/66 [1.56, 12.53]% | 1/66 [0.27, 8.10]% | 1/66 [0.27, 8.10]% | 1/66 [0.27, 8.10]% | 3/66 [1.56, 12.53]% |
| 20 | +0.3 | 1.96 | 20261129 | 3/66 [1.56, 12.53]% | 1/66 [0.27, 8.10]% | 1/66 [0.27, 8.10]% | 1/66 [0.27, 8.10]% | 3/66 [1.56, 12.53]% |
| 20 | +0.3 | 2.5758293 | 20261128 | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% |
| 20 | +0.3 | 2.5758293 | 20261129 | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% | 0/66 [0.00, 5.50]% |
| 60 | -0.3 | 1.96 | 20261128 | 4/98 [1.60, 10.03]% | 5/98 [2.20, 11.39]% | 3/98 [1.05, 8.62]% | 4/98 [1.60, 10.03]% | 4/98 [1.60, 10.03]% |
| 60 | -0.3 | 1.96 | 20261129 | 4/98 [1.60, 10.03]% | 5/98 [2.20, 11.39]% | 3/98 [1.05, 8.62]% | 4/98 [1.60, 10.03]% | 4/98 [1.60, 10.03]% |
| 60 | -0.3 | 2.5758293 | 20261128 | 0/99 [0.00, 3.74]% | 0/99 [0.00, 3.74]% | 1/99 [0.18, 5.50]% | 1/99 [0.18, 5.50]% | 0/99 [0.00, 3.74]% |
| 60 | -0.3 | 2.5758293 | 20261129 | 0/99 [0.00, 3.74]% | 0/99 [0.00, 3.74]% | 1/99 [0.18, 5.50]% | 1/99 [0.18, 5.50]% | 0/99 [0.00, 3.74]% |
| 60 | 0 | 1.96 | 20261128 | 2/99 [0.56, 7.07]% | 6/99 [2.81, 12.60]% | 6/99 [2.81, 12.60]% | 7/99 [3.47, 13.88]% | 4/99 [1.58, 9.93]% |
| 60 | 0 | 1.96 | 20261129 | 2/99 [0.56, 7.07]% | 6/99 [2.81, 12.60]% | 6/99 [2.81, 12.60]% | 7/99 [3.47, 13.88]% | 4/99 [1.58, 9.93]% |
| 60 | 0 | 2.5758293 | 20261128 | 0/99 [0.00, 3.74]% | 1/99 [0.18, 5.50]% | 2/99 [0.56, 7.07]% | 1/99 [0.18, 5.50]% | 1/99 [0.18, 5.50]% |
| 60 | 0 | 2.5758293 | 20261129 | 0/99 [0.00, 3.74]% | 1/99 [0.18, 5.50]% | 2/99 [0.56, 7.07]% | 1/99 [0.18, 5.50]% | 1/99 [0.18, 5.50]% |
| 60 | +0.3 | 1.96 | 20261128 | 6/94 [2.96, 13.23]% | 4/94 [1.67, 10.44]% | 5/94 [2.29, 11.85]% | 2/94 [0.59, 7.43]% | 1/94 [0.19, 5.78]% |
| 60 | +0.3 | 1.96 | 20261129 | 6/94 [2.96, 13.23]% | 4/94 [1.67, 10.44]% | 5/94 [2.29, 11.85]% | 2/94 [0.59, 7.43]% | 1/94 [0.19, 5.78]% |
| 60 | +0.3 | 2.5758293 | 20261128 | 1/93 [0.19, 5.84]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% |
| 60 | +0.3 | 2.5758293 | 20261129 | 1/93 [0.19, 5.84]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% | 0/93 [0.00, 3.97]% |

Aggregate selection counts from the same source (not extra independent trials):
at 1.96, seed 20261128 selected H=0/1/2/3/4 in 511/15/4/0/1 records,
with one no-pass among 532 admitted; seed 20261129 admitted 536 with 515/15/4/0/1
and one no-pass. At 2.5758293, seed 20261128 admitted 538 with 536/2/0/0/0,
seed 20261129 admitted 543 with 541/2/0/0/0; neither had a no-pass.
All 55 fitted-domain refusals remain in the original all-record denominator.

## Bootstrap and runtime

The [bootstrap evidence](wp04-bootstrap-evidence.md) records 1/48 failed
selected-H refits (1/48 [0.37, 10.90]%), on one originating synthetic record. That
is consistent with the declared zero-failure refusal, not a population-wide
failure-rate estimate. Four attempts refused by endpoint count; the declared
24-attempt 50% example published. The ordinary and fixed-H 200-attempt
examples each had 0/200 failures (0/200 [0.00, 1.88]%), on one originating record
each; their intervals were independently replayed. The earlier 283-second
48-attempt run was concurrent and is not a qualified runtime measurement.
No repeated-record coverage estimate exists in this accepted evidence.
An interval conditional on successful refits is not unconditional flood uncertainty.

## New isolated numerical evidence

Protocol frozen at `678f8b41878389b7c178977dc64f706277bc3466` before execution.
The four production estimator modules at main
`b17c0ef1e17305e72c5b355fad7c1c4984ee8367` were reconstructed from authenticated
GitHub content, with Git blob identity verified for each. No production code changed.
The reference and check modules were also verified against their committed blobs.
The environment was Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0 and pytest 9.0.2,
Linux x86-64 on Intel Xeon Platinum 8370C, five exposed logical CPUs, four-CPU
cgroup quota and 4 GiB cgroup memory limit. OPENBLAS_NUM_THREADS, OMP_NUM_THREADS,
MKL_NUM_THREADS, BLIS_NUM_THREADS and NUMEXPR_NUM_THREADS were all set to 1.
This was a shared container, not an isolated dedicated-machine benchmark or a
clean-wheel test. Python 3.11/3.14 and pinned quality/build tools were unavailable;
direct clone failed at DNS resolution. The following results are isolated checks,
not full repository acceptance.

### Same-draw variance reference

All three predeclared cells (200,000 draws each) passed the independent
rank-weight/Schur-complement comparison and the unchanged 2% precision gate.

| n | k | H | Seed | Production variance | Relative error | Relative precision half-width |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | -0.3 | 0 | 2026120200 | 0.003637472557311959 | 2.15e-15 | 1.110% |
| 50 | 0 | 2 | 2026120202 | 0.001302396951392988 | 5.16e-15 | 1.172% |
| 50 | +0.3 | 4 | 2026120204 | 0.0015077077126432617 | 3.16e-15 | 0.966% |

### Selected-H first-record checks

The first predeclared record in each of the six n=30/50, k=-0.3/0/+0.3 cells
was checked through the production estimator at both seeds and both cutoffs.
All 24 calls were retained. Twenty admitted calls agreed with independent
scoring and selected H=0. Four refusals correspond to one originating record
(n=30, k=+0.3): fitted H=3 and H=4 shapes were 0.6415721295844794 and
0.7128094235530067, outside the unchanged upper bound of 0.6.
Maximum admitted discrepancies: moment ratio 1.99e-13, z 5.26e-12,
F=0.9 point quantile 7.11e-15 m3/s; maximum variance precision half-width
1.538%. These are six originating records, not 24 independent observations.
They do not replace the full predeclared installed screen.

### Bootstrap replay and conditional interval

On the regular n=50 record, seed 7, cutoff 1.96, F=0.9 and bootstrap seed 42,
the production point was 22.216605807164825 m3/s (H=0).
The actual 48-attempt primitive replay retained all generated records and
attempt rows. There were 46 H=0 successes, one H=1 success and one refit refusal
(attempt index 10, zero-based; H=4 cutoff uncertainty straddles critical z).
The production result correctly refused at the failure-fraction gate.
Maximum discrepancy of independently evaluated successful refit quantiles was
7.11e-15 m3/s. Independent calculations on the same attempt-stream prefixes
(not separate installed runs) gave:

| Attempts | Failures | Gate or conditional publication |
| ---: | ---: | --- |
| 4 | 0 | endpoint_count |
| 24 | 1 | 50% interval published with explicitly declared 0.25 failure allowance |
| 48 | 1 | failure_fraction (zero permitted) |

The 24-attempt prefix gave conditional endpoints 22.050569725413627 and
22.555260584683726 m3/s, with MC brackets [21.666972607211743,
22.3027918312857] and [22.3027918312857, 22.71791364595629] respectively.
The independent prefix calculations do not establish installed exit status
or saved report/ledger identity. No outer-record coverage estimate yet.

### Runtime investigation

Three warm direct production point calls on each regular record, all H=0:

| n | Minimum (s) | Median (s) | Maximum (s) |
| ---: | ---: | ---: | ---: |
| 20 | 0.599 | 0.613 | 0.642 |
| 50 | 1.378 | 1.404 | 1.459 |
| 60 | 1.398 | 1.409 | 1.436 |

A separate n=50 point profile took approximately 1.453 s.
The 100 calls to `_simulate_pairs` consumed 1.216 s self and 1.354 s
cumulative time; sorting accounted for approximately 0.136 s within that
path. Covariance calculation consumed approximately 0.032 s cumulative.
The 48-attempt primitive replay took 72.762 s (includes reference
checks, excludes initial point fit). These timings diagnose a simulation
bottleneck, not clean installed runtime or a controlled speedup relative
to the old 283 s concurrent run. No production performance change is
proposed without a safe, independently verified correction.

### Verification boundary

Fourteen focused reference tests passed in the isolated environment.
An initial test expectation for the lower binomial rank was incorrect;
the exact binomial CDF established rank 1 (zero-based), not 0, and the
test was corrected before the successful run. No production tolerance
or scientific gate was changed. The installed audit driver is a new
development script and has not completed pinned lint/format/type/build,
installed execution or review. Raw isolated records, attempt rows and
profile are retained separately; no restricted data were used.

## Frozen hosted study — Python 3.11

[Workflow run 46289623380](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46289623380)
executed all five stages sequentially on 29 November 2026, at source commit
`4d7f6c15a239abd7cdaca50b17d40d0c3c849a6f`, before any audit-script quality fixes.
The production source remained byte-identical to the baseline.
Python 3.11.18, NumPy 2.4.6, SciPy 1.16.3; Ubuntu x86-64 Azure VM, AMD EPYC 9V74
(4 exposed logical CPUs, 2 cores, 15 GiB RAM), one worker and all five declared
thread limits set to 1. The exact non-editable wheel SHA-256 was
`d91eb1b231b1f452109581ce4f31ad2faf15ccba921397d870f9f6927f233fe1`.
No other workload ran within the qualification job; physical host contention
cannot be excluded.

**Custody:** [run artifact 15322614048](https://github.com/Chain-Frost/ffa-toolkit/actions/runs/46289623380/artifacts/15322614048)
contains the original inputs, settings, reports, every installed attempt ledger,
48-attempt replay records and quantile vectors, refusal stderr, timings, profiles,
versions and manifests. Archive SHA-256
`c73f3aa32357b37f4ec6d723e5976c19738e4feb06241bbad352841a6029dac3`
matches GitHub's recorded digest. All five stage manifests were checked against
5,319 files (4 covariance, 4,795 screen, 74 bootstrap, 202 coverage, 244 benchmark).
The artifact expires 29 December 2026; retain the downloaded original separately.
The other bootstrap runs retain complete attempt metadata rather than all raw
simulated values; those streams are reproducible from their input record and
declared RNG settings. No proprietary or native data are involved.

### Installed screen and numerical replay

All three same-draw covariance comparisons passed again (maximum relative
discrepancy 5.17e-15, with the variance estimates and half-widths in the isolated
table above reproduced). The full screen retained 120 originating records and
480 installed calls. A total of 11 originating records were outside the fitted
domain (44 calls); another eight calls refused on cutoff uncertainty; 428
calls admitted, none with no-pass. No variance or other numerical refusals.
Each seed had exactly the same admitted records and H selections at each cutoff.
The two streams must not be pooled as independent observations.

The first table reports the all-record domain refusal for each originating cell.

| n | Generating ARR k | Domain refusal (95% Wilson) |
| ---: | ---: | --- |
| 30 | -0.3 | 0/20 [0.0, 16.1]% |
| 30 | 0 | 1/20 [0.9, 23.6]% |
| 30 | 0.3 | 7/20 [18.1, 56.7]% |
| 50 | -0.3 | 1/20 [0.9, 23.6]% |
| 50 | 0 | 1/20 [0.9, 23.6]% |
| 50 | 0.3 | 1/20 [0.9, 23.6]% |

Both seeds had the following identical marginal outcomes. Refusal includes
domain and cutoff failures; the eligible-refusal denominator excludes only
domain-ineligible records. Pair disagreement is conditional on admission by both
streams. All intervals are marginal 95% Wilson, not simultaneous intervals.

| n | k | Cutoff | All-record refusal | Refusal among eligible | Paired disagreement |
| ---: | ---: | ---: | --- | --- | --- |
| 30 | -0.3 | 1.96 | 1/20 [0.9, 23.6]% | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% |
| 30 | -0.3 | 2.5758293 | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% |
| 30 | 0 | 1.96 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |
| 30 | 0 | 2.5758293 | 2/20 [2.8, 30.1]% | 1/19 [0.9, 24.6]% | 0/18 [0.0, 17.6]% |
| 30 | 0.3 | 1.96 | 8/20 [21.9, 61.3]% | 1/13 [1.4, 33.3]% | 0/12 [0.0, 24.2]% |
| 30 | 0.3 | 2.5758293 | 7/20 [18.1, 56.7]% | 0/13 [0.0, 22.8]% | 0/13 [0.0, 22.8]% |
| 50 | -0.3 | 1.96 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |
| 50 | -0.3 | 2.5758293 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |
| 50 | 0 | 1.96 | 2/20 [2.8, 30.1]% | 1/19 [0.9, 24.6]% | 0/18 [0.0, 17.6]% |
| 50 | 0 | 2.5758293 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |
| 50 | 0.3 | 1.96 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |
| 50 | 0.3 | 2.5758293 | 1/20 [0.9, 23.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% |

Individual-H rejection and selection distributions are conditional on admission.
Every entry applies separately to each of the two seeds. H counts in the final
column are in H=0,1,2,3,4 order; no-pass count is zero throughout.
The per-cell selected-H proportions and their marginal Wilson intervals can
be reproduced from these counts with the formula above; unrounded values are
retained in the six screen summary JSON files in the artifact.

| n | k | Cutoff | Admitted | Rejected H=0 (95% CI) | H=1 | H=2 | H=3 | H=4 | Selected H counts |
| ---: | ---: | ---: | ---: | --- | --- | --- | --- | --- | --- |
| 30 | -0.3 | 1.96 | 19 | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 19, 0, 0, 0, 0 |
| 30 | -0.3 | 2.5758293 | 20 | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% | 0/20 [0.0, 16.1]% | 20, 0, 0, 0, 0 |
| 30 | 0 | 1.96 | 19 | 2/19 [2.9, 31.4]% | 1/19 [0.9, 24.6]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 1/19 [0.9, 24.6]% | 17, 2, 0, 0, 0 |
| 30 | 0 | 2.5758293 | 18 | 0/18 [0.0, 17.6]% | 0/18 [0.0, 17.6]% | 0/18 [0.0, 17.6]% | 0/18 [0.0, 17.6]% | 0/18 [0.0, 17.6]% | 18, 0, 0, 0, 0 |
| 30 | 0.3 | 1.96 | 12 | 1/12 [1.5, 35.4]% | 0/12 [0.0, 24.2]% | 0/12 [0.0, 24.2]% | 0/12 [0.0, 24.2]% | 0/12 [0.0, 24.2]% | 11, 1, 0, 0, 0 |
| 30 | 0.3 | 2.5758293 | 13 | 0/13 [0.0, 22.8]% | 0/13 [0.0, 22.8]% | 0/13 [0.0, 22.8]% | 0/13 [0.0, 22.8]% | 0/13 [0.0, 22.8]% | 13, 0, 0, 0, 0 |
| 50 | -0.3 | 1.96 | 19 | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 1/19 [0.9, 24.6]% | 2/19 [2.9, 31.4]% | 2/19 [2.9, 31.4]% | 19, 0, 0, 0, 0 |
| 50 | -0.3 | 2.5758293 | 19 | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 19, 0, 0, 0, 0 |
| 50 | 0 | 1.96 | 18 | 1/18 [1.0, 25.8]% | 1/18 [1.0, 25.8]% | 1/18 [1.0, 25.8]% | 0/18 [0.0, 17.6]% | 0/18 [0.0, 17.6]% | 17, 0, 0, 1, 0 |
| 50 | 0 | 2.5758293 | 19 | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 19, 0, 0, 0, 0 |
| 50 | 0.3 | 1.96 | 19 | 2/19 [2.9, 31.4]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 1/19 [0.9, 24.6]% | 2/19 [2.9, 31.4]% | 17, 2, 0, 0, 0 |
| 50 | 0.3 | 2.5758293 | 19 | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 0/19 [0.0, 16.8]% | 1/19 [0.9, 24.6]% | 19, 0, 0, 0, 0 |

All 24 predeclared first-record comparisons and all 428 admitted installed
report checks recorded zero discrepancies. Additionally, a read-only
post-run audit (Python 3.13.5, mpmath 1.3.0 at 45 decimal digits, SciPy 1.17.0)
re-evaluated ordered-subset rank moments and expected-maxima CDF expansions,
using sample skew against population skew at the fitted domain endpoints for
all five H. It independently confirmed all 120 eligibility classifications,
all 428 admitted decisions and report input/settings hashes. The maximum
absolute moment-ratio, signed-z and point-quantile discrepancies were respectively
1.011e-13, 2.405e-12 and 2.843e-14 m3/s; maximum relative covariance Schur-complement
discrepancy 8.685e-15; largest reported variance half-width 1.743% (gate 2%).
The 120 source records and all 20 coverage outer records also matched their
declared generator stream and settings. Every new conditional rejection interval
included its nominal 5% or 1% benchmark; this has very low power and does not
validate nominal size, especially after conditioning. This extra arithmetic audit
is by the implementation owner, not independent human scientific review.

### Installed bootstrap and coverage

All regular-record selected-H budgets used the same original H=0 point fit
(Q(0.9)=22.216605807164825 m3/s). The installed ordered ledgers were exactly
prefix-consistent across B=4/24/48/200 and the separate 48-attempt primitive replay.
Every refusal returned status 2 with the original point fit and no percentile
rows; admitted runs returned status 0 with both percentile and MC-bracket endpoints.

| Workload | Failed / attempts (95% Wilson) | Result | Wall s |
| --- | --- | --- | ---: |
| Ordinary Gumbel, B=200, 80% | 0/200 [0.0, 1.9]% | completed | 3.792 |
| Fixed H=1, B=200, 80% | 0/200 [0.0, 1.9]% | completed | 0.653 |
| Selected H, B=4, 80% | 0/4 [0.0, 49.0]% | endpoint_count | 6.405 |
| Selected H, B=24, 50%, allowance 0.25 | 1/24 [0.7, 20.2]% | completed | 30.200 |
| Selected H, B=48, 80%, zero failure | 1/48 [0.4, 10.9]% | failure_fraction | 58.520 |
| Selected H, B=200, 80%, zero failure | 5/200 [1.1, 5.7]% | failure_fraction | 235.221 |

The B=200 refusal counted four cutoff-precision and one fitted-domain failed
refits; the 195 successes selected H=0/1/2/3/4 in 186/7/1/1/0 attempts. The
B=24 conditional interval was [22.050569725413627, 22.555260584683722] m3/s;
its numerical brackets were [21.666972607211743, 22.3027918312857] and
[22.3027918312857, 22.71791364595629] m3/s. Independent binomial ranks and type-7
percentiles recomputed from the retained successful replay quantiles agreed
(within 1e-8 m3/s and exact bracket ranks). These endpoints describe the explicitly
declared conditional 50% procedure, not an 80% unconditional interval.

The additional 20-record n=50, k=0 coverage pilot used B=48, the frozen independent
outer and bootstrap seeds, zero failure allowance and the declared 80% interval
and endpoint tolerance. All 20 outer fits admitted (19 selected H=0 and one H=3).
The true F=0.9 quantile was 22.250367327312446 m3/s. Twelve interval refusals
were due to the failure-fraction gate. Across the 960 attempted refits, 18
failures (11 cutoff, 6 domain, 1 no-pass) occurred; per-record failed counts
in original order were 1,0,1,2,0,0,1,0,1,0,0,2,1,1,1,0,1,0,2,4. Do not treat
these attempts from different fitted laws as one independent binomial sample.

| Coverage pilot estimand | Count | 95% Wilson |
| --- | ---: | --- |
| Publication fraction | 8/20 (40%) | [21.9, 61.3]% |
| Interval contains true quantile, conditional on publication | 8/8 (100%) | [67.6, 100]% |
| All-record covering-publication fraction | 8/20 (40%) | [21.9, 61.3]% |

The conditional interval contains nominal 80% coverage, but the pilot cannot
establish nominal coverage or equivalence. Nonpublication is not observed
noncoverage of an interval. The 40% covering-publication rate directly describes
the bounded operational pilot, not unconditional confidence-interval coverage.
The zero-failure policy markedly limits availability even at n=50, k=0; a larger
replication budget alone is not a remedy. A separate, predeclared experiment
and scientific review would be needed before adopting any change to failure
conditioning, endpoint precision or interval definition.

All 1,708 installed attempt rows across the regular matrix (676), coverage
pilot (960) and repeated B=24 benchmark/profile (72) were re-audited against
reported counts, failure reasons, statuses, interval targets, numeric endpoint
tolerances and report hashes. The latter runs repeat the same stream; the
ledger total is an accounting quantity, not an independent sample size.
All regular selected-H point estimates remained identical; the 48 retained
generated records reproduced from the original fit and seed within 3.56e-15
m3/s. No audit discrepancies.

### Hosted runtime and profile

Fresh denotes a new CLI process; warm denotes repeat entry calls in the same
installed environment. Each point timing has three repetitions; all admitted.

| n | Fresh median (range), s | Warm median (range), s |
| ---: | --- | --- |
| 20 | 1.058 (1.055–1.066) | 0.241 (0.240–0.488) |
| 50 | 1.747 (1.721–1.759) | 1.190 (1.184–1.198) |
| 60 | 1.570 (1.555–1.624) | 1.009 (1.004–1.010) |

Two warm B=24 calls published; median 28.887 s (28.884–28.891).
The whole fresh selected-H B=4/24/48/200 workloads took approximately
1.601/1.258/1.219/1.176 seconds per attempted replicate (including initial fit
and CLI overhead). A refused workload is not a completed uncertainty interval.
All indicative wall-clock screening targets (point <=10 s, B=24 <=180 s,
B=200 <=1200 s) were met on this VM, but B=200 refused for scientific reasons.
The hosted measurements are not a dedicated physical-workstation guarantee.

Separate n=50 point and B=24 profiles took 0.907 s and 24.986 s. The
`_simulate_pairs` path accounted for 0.815/22.524 s cumulative (~90% in each),
with 0.717/20.078 s self time, and sorting within that path 0.096/2.402 s.
Covariance work accounted for 0.011/0.338 s cumulative. Profiled calls were
faster than the corresponding unprofiled medians, so no reliable profiler
overhead or acceleration ratio can be inferred. The earlier concurrent 283 s
measurement is not a controlled baseline. No production optimization is
justified by a demonstrated performance failure; retain exact arithmetic,
calibration and RNG semantics. Revisit simulation transformations only if
a real target machine or workload fails the runtime requirement.

### Operational disposition

The mathematical/installed calculations passed the bounded observed cases.
The supported provisional admission domain remains **fitted**, not generating,
ARR shape in [-0.8, 0.6] at each H and n in [20, 60], with the existing
variance, cutoff and bootstrap gates. This is not a claim that every
generating parameter or input within a continuous domain has low refusal.

- **Low-refusal screen met:** retained n=60, generating k=-0.3 and 0 cells,
  both cutoffs/seeds, under the proposed 10% criterion. These are sampled
  generating laws, not an extension of the mathematical admission domain.
- **High-refusal:** n=20 and n=30, generating k=+0.3, at both cutoffs/seeds
  (lower Wilson bounds exceed 10%). No gate relaxation or seed substitution.
- **Indeterminate:** other sampled cells/cutoffs under the 10% screen.
  In particular even 0/20 gives upper Wilson 16.1%; every new n=30/50 paired
  stability cell is indeterminate under the 5% upper-bound target. The
  retained n=20, k=+0.3 paired cell also misses this bound.
- **Selected-H bootstrap:** the declared zero-failure 80% pilot shows limited
  publication. Numerical correctness of refusal is verified, but no
  satisfactory general availability or nominal coverage qualification.
  The 50% conditional example is not evidence of an unconditional interval.
- **Runtime:** screening criteria met on the observed hosted VM; dedicated
  machine performance remains unassessed, not failed. No new performance
  code or production restriction is warranted on this evidence.

Keep the accepted direct calibration, selected-H and bootstrap implementation
unchanged. If a wider reliability claim is needed, predeclare adequately powered
independent cells near the short-record positive-shape boundary; assess domain
admission and bootstrap publication separately before considering an alternative
failure-conditioning policy. Do not retrospectively enlarge this finite study,
infer native defaults or silently convert refusal into success.

### Quality and acceptance boundary

The original hosted log recorded **1,028 tests passed, one warning** and
successful wheel/sdist, distribution and clean installed CLI checks. However,
the temporary workflow piped quality commands through `tee` without explicit
`pipefail`: despite its green overall status, raw logs recorded 5 Ruff lint
violations, 3 unformatted files and 18 strict Pyright errors in the new audit
tooling/tests. This is not a passed quality gate. The corrective commit
`40d4e364a048df214788d25c6c85f4dc6ec6057f` fixes the reported findings and
removes the temporary workflow; the permanent CI policy and production source
are unchanged. Validate the corrected PR head with the standard 3.11 job.
The numerical study is bound to its executed revision, not the later
formatting/type/refactor-only revision; retain both references and avoid
repeating the 49-minute frozen study absent a verified numerical code change
or material audit finding.

## Remaining acceptance

- Verify corrected-head standard Python 3.11 quality, tests, build and installed
  checks; obtain independent scientific review of the bounded domain, failure
  conditioning, arithmetic and interpretation. Coordinate final 3.14/platform
  validation through #1, avoiding duplicate full runs.
- Operational criteria that failed or remain indeterminate are explicit above.
  Any broader reliability target or hardware-specific guarantee is a separate
  proposed study, not permission to relax the current gates.
- Per the owner decision on #1 dated 30 November 2026, native Flike comparison
  and qualification are deferred, not an acceptance dependency for the current
  independent mathematical/software delivery. Preserve the native criteria
  and unresolved questions separately. No native equivalence or default inferred.
