# How often does selection withhold an interval at 40 years?

## Design before simulation

Extend the [20 and 60 year pilot](wp04-tail-coverage.md) for
[issue #2](https://github.com/Chain-Frost/ffa-toolkit/issues/2) with
eight new independent 40-year records from the Gumbel parent at location
20 and scale 1 m³/s. Use production code at c912d814b03cf5ce81aaea3b28e144c2c42e5ee8.
Generate in order using the study's inverse with Python Random seed
2027122300. Pair a fixed H=0 GEV comparator with the full selected-H
search for every input. Keep calibration seed 7 and cutoff 1.96. Target
1% AEP with 48 refits per successful point fit, sharing bootstrap seed
2027122400 plus zero-based record index within each pair. Require zero
failures and endpoint tolerance 1 m³/s for the central 80% interval.
No replacement, gate adjustment or optional stopping.

Retain the complete publication cross-tabulation and distinguish losses
at selection, refit and endpoint checks. Count successful refits by H,
failures, intervals covering the generating flow per eight records, and
hits conditional on publication. Verify the paired attempt streams when
both methods fit H=0 on the original record. A fixed comparator serves
only to isolate the impact of the selection process. No fallback or
nominal coverage inference follows from this small experiment.

## Replay and interpretation

From the checkout with development dependencies installed, choose a
new output directory outside the source tree. The first invocation uses
the CLI in-process. The second rejects missing pairs, changed source
records or settings, inconsistent attempt ledgers and discrepancies
between the publication decision and the independent endpoint check.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
root=$(mktemp -d)/pairs
python -m scripts.wp04_paired_selection "$root"
python -m scripts.wp04_paired_selection "$root" --audit
~~~

The [paired checker](../../scripts/wp04_paired_selection.py) reuses
the original pilot's independent checks of the five candidate ratios and
cutoff decisions on the source records. For the inner bootstrap, replay
uses the recorded H or failure state on each attempt. It consumes the
same uniform stream even on failures, regenerates observations with the
reference GEV inverse and applies the production fixed-shift estimator
at each successful H. SciPy evaluates the resulting 1% AEP flow. When
both original fits and both refits use H=0, the two reconstructed flows
must agree at the same attempt index.

With no failures, explicit binomial sums and linear interpolation
reconstruct the limits and endpoint precision decision. Check published
limits and their numerical bounds to 1e-8 m³/s absolute, as in the earlier
operational replay. A refit failure takes precedence under this design.
The replay does not independently reselect H on each bootstrap sample
or estimate coverage from a censored subset of successful draws.
