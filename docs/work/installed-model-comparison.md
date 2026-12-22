# Choosing a flood model from the installed CLI

Use `ffa manual` and select **Compare three fits**. The
[worked example](../methods/manual.html#model-comparison) contains all 40 original
synthetic peaks and a Python script that uses the installed command. Run it in
a fresh export of `ffa examples`. It fixes the observation years, discharge unit
and probabilities across three settings files.

At 10% AEP the largest estimate is 2.5% above the smallest. At 1% AEP the
difference is 26.4%. All three 1% AEP estimates extrapolate beyond the largest
peak's empirical rank, including the Gumbel estimate below that peak. The
spread between models has no assigned confidence level. These illustrative
fits do not select a distribution, establish a station's reliability or
qualify native Flike behaviour.

## Installed checks

The original run used the wheel built from [integration commit `3ae11d7`](https://github.com/Chain-Frost/ffa-toolkit/commit/3ae11d7311b225d02de4e8af8a5bdb2552fafe0b) on Linux,
CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3, outside the checkout with
`PYTHONPATH` unset. Three separate fits with static reports took 2.50 seconds
combined, including process startup. A rebuilt wheel with the revised manual
replayed the example. Both wheels used the same calculation code.

- For each model the source files matched the original bytes and reported
  SHA-256 hashes. Replaying both snapshots without plotting reproduced
  `results.json`, `results.csv` and `report.txt` byte for byte.
- All 120 observed plotting positions matched (rank − 0.4)/(40 + 0.2) and
  preserved the source year and discharge. All 126 marker coordinates matched
  the SVG. Each fitted discharge agreed across the JSON, CSV and plot data.
- SciPy's Gumbel, GEV and Pearson III quantiles reproduced all six reported
  values at the reported parameters within relative tolerance 1e−12. For GEV
  use the reported ARR shape directly. For LP3 use the exponential of the
  reported log-SD for scale, then exponentiate the quantile and multiply by
  the reference discharge of 2 m³/s. This checks the quantile interpretation
  at fitted parameters. It does not independently estimate the parameters.
- Reusing an existing output folder exited 2. The manual now specifies fresh
  exports and creates separate inputs with exclusive writes.
- The previous GP instructions ruled out both estimated-shape plots. The
  packaged exact record produced a plot. Requesting a plot for the packaged
  classified record exited 2. The instructions now distinguish the input
  formats and preserve the censored and omitted years.
