# Numerical error in GEV and LP3 tail estimates

This [issue #5](https://github.com/Chain-Frost/ffa-toolkit/issues/5) experiment
measures Monte Carlo error for two small synthetic examples with unknown location,
fixed scale and fixed shape. The GEV and LP3 product reports retain
`not_assessed` precision. The script estimates standard errors separately in a
development calculation. It changes no fit, production default or acceptance rule.

## Run the comparison

From a development checkout with the current package installed in editable mode, run

```console
python scripts/assess_tail_precision.py > tail-replay.json
```

The script checks the example files against their SHA-256 digests after newline
normalization. It performs one production calculation per family at seed 87 and
256 draws using the file-to-result workflow. Only the requested output grid changes.
For each family the script independently reconstructs the sampled estimates from
the fitted proposal and checks agreement at relative tolerance 2e-10. This tight
comparison checks replay of the same samples, separate from the error relative to
the population reference.

The two production fits supply proposal means and SDs for 512 replay
calculations of the sampling and output steps, with seeds 0 through 127,
256 and 1,024 draws and both families. The larger budget extends the same
stream. Families share random innovations. Treat seeds as replicates within each
family and budget. The script stops on an unresolved reference, failed weight
gate or unavailable standard error. It never selects a replacement seed. Only
small checks of support, density, aggregation and refusal run in routine CI.

## Independent calculation

Both examples use exact annual maxima 3.2, 3.2 and 3.5 m3/s. The repeated value
represents two years. The model equations and ARR basis are in the
[fixed-family specification](../wp06-fixed-family-posterior.md). The script
uses these specialized forms independently of the product distribution kernels.

- GEV has unit scale, EVT shape +0.2 and Gaussian location prior with mean 3
  and SD 0.25. For `t = 1 + (q - mu)/5 > 0`, the conditional survival is
  `-expm1(-t^-5)` and density is `exp(-t^-5) t^-6`. Below the lower endpoint,
  survival is one and density zero.
- LP3 has skew -1 and unit log-flow SD. The Gaussian prior on the mean of
  `ln(Q/2)` has mean 0.5 and SD 0.25. Given that location mu, log flow
  equals `mu + 2 - G/2` for a unit-scale gamma variable G with shape four.
  For `x = 2 (mu + 2 - ln(q/2)) > 0`, survival is the gamma CDF at x
  and density is `x^3 exp(-x)/(3q)`. At and above the conditional upper
  endpoint both vanish. Such draws still enter the posterior normalization.

Normalize the prior times the three densities by Gauss-Legendre integration
over location. Split the LP3 integration at the data and prediction support
boundaries. Solve for the discharge q at which integrated survival equals
the target annual exceedance probability p. This supplies both the predictive
quantile reference and the fixed discharge for the expected-AEP comparison.
The script compares 80 nodes per interval over 12 prior SDs on each side
with 56 nodes over 10 SDs. Required relative agreement is 1e-9 for discharge
and 1e-8 for the standard error coefficients. These are convergence checks,
without a rigorous enclosure.

For normalized posterior density f, proposal density g and conditional
survival h at q, the first-order variance coefficient is the integral of
`f^2 (h - p)^2 / g` over location. Divide by the draw count and take the
square root for the expected-AEP standard error. For predictive q divide
again by the integrated conditional density at q. This follows from
the self-normalized ratio and inverse derivative calculation in the
[Monte Carlo error derivation](../wp08-bayesian-cli.md#basis-and-limitations).
The two fixed-scale laws here have bounded likelihoods and continuous
densities at their finite endpoints. Their locally bounded densities allow
integration of the derivative, and both predictive slopes are positive.
The Normal proposal variance exceeds half the prior variance, sufficient
here to integrate the squared importance ratios.

For each sampled stream, use the Euclidean norm of the normalized weights
times centered conditional survivals. For predictive discharge evaluate
at the sampled root and divide by the sampled mixture density there. Compare
these plug-in numerical errors with the independent integral, the observed
across-seed sample SD and the root mean square error (RMSE) against the
reference. The JSON count `within_1.96` records how many absolute errors
are at most 1.96 times that stream's estimated error. It establishes no
confidence coverage or hydrological uncertainty.

## Worked comparison

The following relative RMSEs use CPython 3.11.18, NumPy 2.4.6 and SciPy 1.16.3
with the example settings from `40ae349a`. Each pair gives 256 / 1,024 draws.
Expected-AEP errors are relative percentages of the target AEP.

| Family | AEP | Reference q (m3/s) | Predictive q RMSE | Expected AEP RMSE |
| --- | ---: | ---: | ---: | ---: |
| GEV | 50% | 3.457627 | 0.380% / 0.187% | 0.834% / 0.410% |
| GEV | 10% | 5.926072 | 0.220% / 0.108% | 0.789% / 0.388% |
| GEV | 1% | 10.624625 | 0.123% / 0.060% | 0.518% / 0.254% |
| GEV | 0.1% | 17.976405 | 0.073% / 0.036% | 0.328% / 0.161% |
| LP3 | 50% | 3.560395 | 1.300% / 0.641% | 1.065% / 0.525% |
| LP3 | 10% | 9.801706 | 1.339% / 0.671% | 3.747% / 1.876% |
| LP3 | 1% | 17.084200 | 1.444% / 0.736% | 8.494% / 4.341% |
| LP3 | 0.1% | 23.468345 | 1.553% / 0.813% | 13.673% / 7.221% |

At 0.1% AEP and 256 draws the LP3 mean estimated AEP error was 0.00014034
as a probability fraction, compared with 0.00013925 by quadrature and
0.00013613 observed SD. For predictive discharge these figures were 0.37163,
0.37256 and 0.36462 m3/s. Across the 32 family, probability, budget and
quantity combinations the mean estimated error divided by the quadrature
error ranged from 0.9975 to 1.0079. Dividing instead by sample SD gave
0.9725 to 1.0309. Agreement of the averages does not guarantee accuracy
for a particular seed.

The LP3 upper endpoint depends on the sampled location. At the rarest level
only a subset of locations can contribute positive survival, so estimating
a small exceedance probability can be much more demanding than estimating
its corresponding discharge. Assess each quantity separately. These two
examples do not support default draw recommendations, extrapolation to
other priors or shape and scale settings, or native Flike qualification.
