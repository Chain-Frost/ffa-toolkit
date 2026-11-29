# WP04 operational evidence register — existing counts

Status: reanalysis of accepted #32/#40 evidence and isolated numerical checks; installed qualification pending.
Source revision `b17c0ef1e17305e72c5b355fad7c1c4984ee8367`. Protocol: [prospective operational qualification](wp04-operational-qualification-protocol.md).
No changes to scientific gates. This register is incomplete until new protocol results and
independent scientific review are recorded.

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

## Remaining qualification

- Complete the frozen n=30/50 installed screen and same-draw installed checks;
  the first-record and isolated covariance checks above are supplementary.
- Execute the installed bootstrap matrix, coverage pilot, dedicated-machine
  benchmarks and B=24 profile; check exit status, point-fit retention,
  full ledger and endpoint uncertainty. Diagnose any discrepancies without
  changing seeds or gates. Preserve all attempted records and refusals.
- Confirm the qualified domain and explicit indeterminate/failed criteria.
  Complete Python 3.11 pinned checks, coordinate 3.14/platform acceptance,
  and obtain independent scientific review. The existing proposed usability
  thresholds are review criteria only, not new runtime gates.
- Native qualification remains with Agent G; no native defaults or
  compatibility inferred here.
