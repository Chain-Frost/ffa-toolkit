# WP04 operational qualification protocol (issue #2)

**Status: prospective, not executed or scientifically accepted.** Freeze this protocol
before running new cases. Starting production commit `b17c0ef1e17305e72c5b355fad7c1c4984ee8367` (integrated #40);
source #32 and its review history remain authoritative for the accepted mathematics.
This is independent mathematical/operational qualification, not native Flike qualification.

## 1. Decision rules and estimands

Keep the production constraints: complete exact positive AMS; n=20..60; all five
fitted ARR shapes in [-0.8, 0.6]; direct PCG64 20 x 10,000 records per candidate;
candidate seed = base seed + H; 2% variance half-width; fail on cutoff straddling;
lowest passing H only after all five decisions are resolved. No retries, fallback,
clipping, omitted candidates or changed seeds. Keep the declared bootstrap MT19937
stream, type-7 percentiles, success conditioning, binomial endpoint ranks and refusal
status. The scientific approximation is not an exact-size test or a nominal-coverage
guarantee.

Use separate denominators for (a) all records, (b) eligible records, (c) admitted
records, (d) jointly admitted paired records, (e) all attempted bootstrap refits and
(f) intervals actually published. For each cell/seed/cutoff retain all records and
all refusals; report H=0..4 rejection and selected-H counts (including no-pass).
Report two-sided 95% Wilson intervals for each marginal binomial proportion and
paired disagreement. These are descriptive marginal intervals, not simultaneous
certificates; do not pool paired seeds or the five correlated H indicators as
independent trials. Bootstrap failure rate intervals apply per originating record;
do not pool its dependent selection/publishing outcomes into a population estimate.

For operational screening (not a new runtime gate), classify a cell as low-refusal
only if the upper Wilson bound on all-record refusal is <= 10%; classify as
high-refusal if its lower bound exceeds 10%; otherwise indeterminate. Ten percent
is a proposed usability screen (one in ten inputs unavailable), not a scientific
size target. Selection stability requires zero observed disagreements on paired
admissions, with upper Wilson bound <= 5% before calling a cell stable; any actual
mismatch requires investigation, not automatic rejection of the algorithm. Never
report stability for unadmitted records. Record conditional individual-H rejection
against nominal two-sided normal 5% and 1%; compare Wilson intervals to those
nominal values as descriptive diagnostics, not an equivalence test. A discrepant
cell is a review trigger; compatibility is not established by overlap.

## 2. Existing evidence (reuse rather than repeat)

Use the frozen 600-record production held-out study, boundary cases, independent
large interpolation-oracle study, variance algebra and ordinary/fixed-H bootstrap
replays in wp04-direct-lh-held-out-validation.md, wp04-optimized-h-specification.md,
wp04-bootstrap-evidence.md and #32 reviews. Recompute uncertainty from the published
integer counts. The 600 are not a fresh validation set; keep n=20/60 and cutoffs
separate. The earlier 48-attempt runtime under concurrent work is not a clean
benchmark. Preserve the known 34/100 fitted-domain refusal at n=20,k=+0.3.
Do not repeat those studies absent a source change, concrete discrepancy or missing
artifact needed for a gate.

## 3. New finite production screening

Fill the n=30 and n=50 gaps: 20 records per (n, k), k=-0.3, 0, +0.3,
120 records total. For each cell use Python Random (MT19937) seed
`2026120100 + 10*n + shape_index` (shape index 0,1,2); take records in generator
order, n uniforms per record, open lower endpoint via max(u,2**-53); independent
ARR inverse with u=20 and alpha=1, using expm1/log and the k=0 limit.
Do not regenerate nonpositive inputs; retain input and rejection. Use complete
calendar years 1951 onward, discharge unit m3/s, F=0.9. Run the installed
selected-H workflow for both calibration bases 20261128/20261129 and both cutoffs
1.96 and 2.5758293035489004 (480 record/seed/cutoff calls). Treat these as paired
within-record comparisons. No adaptive enlargement if results are favourable.
The 20-record cells are gap screens: even 0/20 has a ~16% upper Wilson limit,
so low-refusal/stability may remain indeterminate. Do not claim a continuous
generating-parameter domain or use the generating shape as the fitted-domain gate.

Independently score candidate sample LH ratios by direct rank weights, population
LH ratios by expected order statistics (beta-density integration or analytic
expected maxima), and z from residual/variance. Recompute the cutoff bracket
and lowest passing H independently of the selection helper. For a predeclared
same-draw covariance replay at n=30, k=-0.3, H=0; n=50,k=0,H=2; and n=50,k=+0.3,H=4,
use seed 2026120200+H, direct rank weights and a sample Schur complement (B-1).
Require relative variance agreement <=1e-9 (generous binary64 accumulation
allowance, not an MC tolerance); retain precision refusals. For sample ratios
and z, require absolute agreement <=1e-9 on the admitted, unit-scale generated
cases; flag any larger discrepancy for conditioning analysis. Compare actual
installed selections and report point quantiles to independent scoring; use
absolute 1e-8 m3/s for point quantiles on these cases, not a new product gate.
At least the first record per cell and both seeds must receive the independent
full score, whether admitted or refused; capture fit/variance/cutoff reason for
refusals. A mismatch or missing ledger is a failed audit, not a discarded record.

## 4. Bootstrap and publication

Reuse the regular Gumbel quantile record n=50 from wp04-bootstrap-evidence.md,
calibration seed 7, cutoff 1.96, F=0.9 and bootstrap seed 42.
Run clean installed CLI workloads: selected-H point only, 4 attempts/80%/zero
failure/1 m3/s, 24 attempts/50%/0.25 failure/2 m3/s, 48 attempts/80%/zero
failure/1 m3/s, and 200 attempts/80%/zero failure/1 m3/s. Also run ordinary
Gumbel and fixed H=1 at 200 attempts/80%/zero failure/1 m3/s. These are explicit
workloads, not recommendations to loosen defaults. Preserve the 4 and 48 refusal
outcomes and 24 success when replaying the accepted numerical baseline; compare
the first four attempt rows across the selected-H budgets, and compare all
common prefixes (settings affect publication, not generation). Compare point-fit
values to point-only within exact same-runtime binary64 equality, report status,
attempted/successful/failed counts and reasons, and absence of percentile rows
on a refused interval. On admission require both endpoints and all numerical
brackets, independently recompute endpoint ranks and type-7 quantiles from a
retained successful-replicate replay (reuse accepted ordinary/fixed references;
for selected-H replay the fixed seed/refit procedure once for the 48-attempt
workload, retaining each quantile vector, even if publication refuses).
Require ordered exact attempt identity within a pinned runtime. Use 1e-8 m3/s
for independent endpoint value comparisons; keep the production endpoint
tolerance unchanged. Refusal is an expected valid outcome, not necessarily a defect.

For a bounded coverage pilot, use 20 independent outer records at n=50,k=0,
u=20, alpha=1, MT19937 seed 2026120300, F=0.9, and selected-H seed 7.
For each outer record use bootstrap seed 2026120400+index (zero-based), B=48,
80% confidence, failure tolerance zero and endpoint tolerance 1 m3/s.
Retain outer fit refusal/no-pass, interval refusal, published interval, and
indicator of containing the true ARR quantile. Estimate both publication
fraction and coverage conditional on publication, and separately the fraction
of all records yielding a covering published interval. The latter is not
coverage conditional on admission. No interval means coverage is not defined
for that record. Report Wilson intervals; if none publish, conditional coverage
is undefined. This small pilot cannot certify 80% coverage; no claim of calibrated
coverage or selection-conditioned inference is authorized. Larger studies need
a new frozen protocol and scientific review, not selective replication.

## 5. Runtime and profiling

Use a single dedicated machine, no concurrent validation, pinned versions, one
worker and OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=MKL_NUM_THREADS=BLIS_NUM_THREADS=
NUMEXPR_NUM_THREADS=1 set before Python import. Record CPU model, logical/physical
cores if available, RAM, OS, interpreter/NumPy/SciPy versions, BLAS configuration,
actual source SHA and wheel hash, affinity/power state if available. Record
wall/perf-counter time, exit status, and precision/failure outcome for every run.
Benchmark regular theoretical Gumbel quantile records n=20,50,60 (formula in
existing study, replace 50 by n) at seed 7/cutoff 1.96; three fresh CLI processes
per n and three warm in-process calls (after one untimed warm-up per n). Cold
means process startup, not flushed disk caches. The bootstrap workload matrix
above uses one fresh CLI process per workload; repeat n=50 B=24 twice warm
after one point-fit warm-up. Report median/range where repeated, per attempted
replicate and total, and distinguish point fit, process startup and full interval
runtime. Proposed usability targets on the recorded machine: median fresh
point <=10 s, B=24 <=180 s and B=200 <=1200 s. These are engineering review
targets only; a faster refusal is not equivalent to a completed interval.
Profile n=50 point and B=24 once with cProfile after unprofiled timing; report
top cumulative and self-time functions and profiler overhead, not inferred
bottlenecks. If an optimization is justified, commit separately, rerun affected
frozen cases on the old and new revisions using identical inputs/settings and
verify outcomes, gates, draws, ordered ledgers and numerical differences.
No caching across fitted shapes or reduced simulation budget to obtain speed.
Do not change production code merely because a static hotspot looks plausible.

## 6. Acceptance and custody

Keep original generated AMS, settings, all subprocess exit codes/stdout/stderr,
results bundles, attempt rows, profiles and machine metadata in a new external
run directory with commit/command/version provenance and hashes. No overwrites,
failed-record deletion or native/restricted data. Keep public evidence concise;
commit original scripts, aggregate counts and independently reviewable synthetic
regressions, not bulky run directories. Mark incomplete runs explicitly.
Validate Python 3.11 first (focused LH/selected/bootstrap and independent audit
tests; pinned Ruff, format, strict Pyright, pytest, build, distribution and
clean installed wheel checks), coordinate 3.14 and platform lanes with #1.
Require independent scientific review of the protocol, outcomes, any change
and the stated qualified domain. Agent G owns native settings and controlled
Flike evidence. Report any indeterminate criteria, failures and remaining
work; #2 stays open until accepted. No merge, release or publication authority.
