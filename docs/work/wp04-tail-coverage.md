# Record length and uncertainty in the 1% AEP flow

## Design fixed before the run

For [issue #2](https://github.com/Chain-Frost/ffa-toolkit/issues/2), use the
production CLI at `4306848ee75a1a21288f5a2d581afb4c8b3a9319`. This opt-in
synthetic experiment measures how far a point estimate lies from a known
population value, how often the software publishes an interval and how
often those intervals include the truth. These are three separate questions.

Use the independent inverse in `scripts/wp04_operational_reference.py`
with ARR location 20 and scale 1 m3/s. Cross 20 and 60 years, in that
order, with ARR k = -0.2, 0, +0.3 (heavy upper tail, Gumbel, finite upper
endpoint). Number these six cells from zero with shape varying fastest.
Generate 512 independent complete records per cell in order, using Python
MT19937 seed 2027010100 + cell. Keep all records, without screening,
replacement or optional stopping. These seeds are separate from the
[previous study](wp04-candidate-sets.md).

- Fit GEV with fixed H=0 to all records to measure sampling variability
  without a selection step. Also run full selected-H on indices 0 to 15
  in each cell, irrespective of the H=0 result. The common subset permits
  paired comparisons. H=0 is a prespecified comparator, never a fallback.
- Target F=0.99 only. For each method use 48 parametric refits, seed
  2027020000 + 1000 times cell + record index, central 80% type-7
  percentile limits, zero failures allowed, endpoint tolerance 1 m3/s.
  Keep all existing [bootstrap controls](../wp04-bootstrap-evidence.md).
  Re-select H at each selected-H refit with all five candidates, calibration
  base 7, unchanged 20 x 10,000 simulations per candidate, 2% variance
  half-width, cutoff 1.96, lowest passing H. No intervals on unselected fits.
- Report point count and median absolute error in m3/s for issued points,
  plus the 10th and 90th percentiles of signed error (linear interpolation).
  Check truth separately against SciPy genextreme.isf(0.01, k) with these
  location and scale parameters. Keep refusal reasons, publications per
  planned record, inclusive coverage given publication, and covering
  publications per planned record. Use marginal 95% Wilson limits, with
  undefined coverage when none publish. Check source and settings identity,
  status, ledger counts, failure and endpoint gates. Stop on audit error.
- Separate cells and estimators. With only 16 selected-H records per cell
  the coverage estimates are exploratory even if all 16 publish. No claim of
  calibrated coverage, operational readiness, native behaviour or a minimum
  usable record length. This design complements the [25-year study](wp04-short-record-study.md).
  Independent jobs may run concurrently with one numerical thread per job.
  Do not interpret study runtime as a performance benchmark.

## Results

**The 20-year samples had greater point errors under all three parents.**
Even when a point was available, the 48-refit procedure often withheld the
interval. Longer records helped point estimation but did not make the
intervals dependable under this configuration.

### Point error

Errors are estimated minus true 1% AEP flow in m3/s. The bracketed values
are the 10th and 90th percentiles of signed error among fitted records.
The preceding number is the median absolute error. The parent flow and
record length are held fixed within each row. Selected-H uses only the
first 16 records and can refuse to fit. Do not use these two columns to
rank estimators.

| Years | ARR k | Truth | Fixed H=0, 512 fits | Selected fits / 16 | Selected-H |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | -0.2 | 27.547 | 2.169 [-3.824, +5.211] | 7 | 1.576 [-4.677, +1.132] |
| 20 | +0.0 | 24.600 | 1.219 [-1.854, +2.440] | 8 | 1.167 [-1.723, +1.288] |
| 20 | +0.3 | 22.495 | 0.408 [-0.695, +0.814] | 11 | 0.314 [-0.314, +1.058] |
| 60 | -0.2 | 27.547 | 1.526 [-2.549, +3.184] | 15 | 1.490 [-3.137, +2.233] |
| 60 | +0.0 | 24.600 | 0.668 [-1.166, +1.389] | 16 | 0.580 [-0.971, +0.759] |
| 60 | +0.3 | 22.495 | 0.198 [-0.412, +0.434] | 15 | 0.157 [-0.258, +0.188] |

### Interval availability and coverage

Each entry gives the count over its denominator, with marginal 95% Wilson
limits in percent. A hit includes either endpoint. The conditional rate
uses published intervals only. The final column asks how often a record
produced an interval containing the true value. A withheld interval is
neither an observed hit nor an observed miss.

| Method | Years | ARR k | Published / planned | Hits / published | Hits / planned |
| --- | ---: | ---: | ---: | ---: | ---: |
| H=0 | 20 | -0.2 | 30/512 [4.1, 8.2] | 0/30 [0.0, 11.4] | 0/512 [0.0, 0.7] |
| H=0 | 20 | +0.0 | 85/512 [13.6, 20.1] | 14/85 [10.1, 25.8] | 14/512 [1.6, 4.5] |
| H=0 | 20 | +0.3 | 351/512 [64.4, 72.4] | 259/351 [68.9, 78.1] | 259/512 [46.3, 54.9] |
| H=0 | 60 | -0.2 | 29/512 [4.0, 8.0] | 4/29 [5.5, 30.6] | 4/512 [0.3, 2.0] |
| H=0 | 60 | +0.0 | 203/512 [35.5, 43.9] | 122/203 [53.2, 66.6] | 122/512 [20.3, 27.7] |
| H=0 | 60 | +0.3 | 499/512 [95.7, 98.5] | 396/499 [75.6, 82.7] | 396/512 [73.5, 80.8] |
| Selected | 20 | -0.2 | 0/16 [0.0, 19.4] | undefined | 0/16 [0.0, 19.4] |
| Selected | 20 | +0.0 | 0/16 [0.0, 19.4] | undefined | 0/16 [0.0, 19.4] |
| Selected | 20 | +0.3 | 0/16 [0.0, 19.4] | undefined | 0/16 [0.0, 19.4] |
| Selected | 60 | -0.2 | 0/16 [0.0, 19.4] | undefined | 0/16 [0.0, 19.4] |
| Selected | 60 | +0.0 | 4/16 [10.2, 49.5] | 4/4 [51.0, 100.0] | 4/16 [10.2, 49.5] |
| Selected | 60 | +0.3 | 0/16 [0.0, 19.4] | undefined | 0/16 [0.0, 19.4] |

With fixed H=0 every point fit succeeded. Every withholding arose from
the endpoint Monte Carlo precision check. The tolerance is absolute, so
its effect depends on the flow scale as well as the parent and sample size.

An exploratory check after the planned analysis found that **all 30**
published intervals in the heavy-tail 20-year case lay entirely below
the generating flow. All 71 misses for the 20-year Gumbel parent were
also low. In the heavy-tail 20-year cell, the median signed point error
was -4.287 m3/s on published cases versus -0.539 on withheld cases.
This association is consistent with preferentially publishing narrower,
lower estimates. It does not identify the effect of changing any single gate.
A nominal 80% label cannot by itself justify an 80% coverage claim.

### Selected-H outcomes per 16 records

The first three reasons prevent a point estimate. The next two withhold
an interval after a successful point fit. Each record occurs once.

| Years | ARR k | Fitted domain | Variance precision | Cutoff unresolved | At least one refit failed | Endpoint precision | Published |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | -0.2 | 1 | 8 | 0 | 7 | 0 | 0 |
| 20 | +0.0 | 4 | 3 | 1 | 8 | 0 | 0 |
| 20 | +0.3 | 5 | 0 | 0 | 11 | 0 | 0 |
| 60 | -0.2 | 0 | 0 | 1 | 10 | 5 | 0 |
| 60 | +0.0 | 0 | 0 | 0 | 9 | 3 | 4 |
| 60 | +0.3 | 1 | 0 | 0 | 15 | 0 | 0 |

At 20 years 26 of 48 records gave a point. All 26 had at least one failed
refit. At 60 years 46 of 48 gave a point. The four publications were all
Gumbel. Even four hits out of four have a Wilson lower limit of 51%.
These totals describe the balanced experiment only. Keep the parent-specific
denominators for inference. The [domain study](wp04-length-risk.md) counted
blocks of independent records from a fixed parent. A block with one domain
failure is distinct from a failed record or a bootstrap from a fitted law.

For engineering use, show the sample length, assumptions, fitted support
and failure ledger. Examine the sensitivity of the rare flow to defensible
model choices and independent information. Retain refused results and the
original settings. Do not switch H or loosen the tolerance after inspecting
the results to obtain an interval. Further work should separate endpoint
Monte Carlo precision from sampling uncertainty using a prospectively
defined comparison across replication budgets and discharge scales.

## Reproduction and checks

Run from a development checkout with the five numerical thread variables
set before starting Python. Use an existing, empty external directory.
For example, on Linux:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=$(mktemp -d)
for mode in fixed selected
do
  for cell in 0 1 2 3 4 5
  do
    python -m scripts.wp04_tail_coverage "$root" "$mode" "$cell" || exit 1
    python -m scripts.wp04_tail_coverage "$root" "$mode" "$cell" --audit > "$root/$mode-$cell.json" || exit 1
  done
done
~~~

Linux CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3. Use the unmodified
in-memory stream cache where memory allows. Some concurrent processes here
were killed (exit 137). Incomplete directories were set aside and the
same indices and seeds rerun. For the 60-year selected cases the execution
harness generated each of the five `LHCalibrationStreams(60,7).get(60,seed)`
arrays separately, checked the saved batches byte-for-byte and served those
same arrays read-only via NumPy memory maps at the cache boundary. Only storage
changed. A separate run of cell 3 record 0 with the original CLI and its
built-in low-memory fallback gave byte-identical reports. No production
implementation or budget changed.

Independent review reconciled all 3,168 planned fits and 150,912 attempt
rows. The maximum difference from independent SciPy evaluation of the
fitted discharges was 2.14e-14 m3/s or less. The audit checks the
requested probability, source and settings hashes, status, candidate
decisions, attempt totals and reported precision bounds. The calculations
are synthetic and independent of native Flike qualification.
