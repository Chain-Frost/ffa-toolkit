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
