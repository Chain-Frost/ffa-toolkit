# WP04 operational evidence register — existing counts

Status: descriptive reanalysis of accepted #32/#40 evidence, not a new production run.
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

## Remaining qualification

- New n=30/50 production gap screen and same-draw covariance/reference checks.
- Installed replay and retained replicate values, coverage pilot, clean benchmark
  and measured profile; optimize only after a verified bottleneck and numerical replay.
- Confirmed operating domain, explicit indeterminate and failed criteria,
  Python 3.11/3.14 acceptance and independent scientific review.
- Native qualification remains with the native-evidence owner; no native defaults
  or compatibility inferred here.
