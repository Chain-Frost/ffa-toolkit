"""Fast independent checks of the opt-in mixed-exposure precision experiment."""

from math import isclose, log, pi

import numpy as np
import pytest
from scipy.special import roots_hermitenorm
from scipy.stats import genextreme, pearson3

from scripts.assess_exposure_precision import CASES, components, replay
from scripts.assess_tail_precision import Family


@pytest.mark.parametrize(("family", "shape"), CASES)
def test_support_and_density_in_discharge_units(family: Family, shape: float) -> None:
    model = components(family, shape, np.array([-2.0, 0.0, 1.0]), np.array([0.3, 0.0, -0.7]))
    for q in (0.5, 12.0, 40.0):
        if family == "gev":
            expected = genextreme(-shape, loc=model.location, scale=model.scale)
            x, divisor = q, 1.0
        else:
            expected = pearson3(shape, loc=model.location, scale=model.scale)
            x, divisor = log(q / 10), q
        np.testing.assert_allclose(
            model.law(q), np.array([expected.cdf(x), expected.sf(x), expected.pdf(x) / divisor]), rtol=1e-11, atol=1e-15
        )


@pytest.mark.parametrize(
    ("family", "shape", "normalizer", "aep"),
    [
        ("gev", -0.2, 1.5470234385e-5, 0.5510901969),
        ("gev", 0.2, 1.2171890434e-5, 0.5468972453),
        ("lp3", -1.0, 2.4491140e-5, 0.5130955710),
        ("lp3", 1.0, 3.0665689881e-5, 0.4218450001),
    ],
)
def test_mixed_weights_against_stored_exposure_quadrature(
    family: Family, shape: float, normalizer: float, aep: float
) -> None:
    """Reference table in docs/work/installed-classified-exposure.md."""
    nodes, weights = roots_hermitenorm(80)
    model = components(family, shape, np.repeat(nodes, 80), np.tile(nodes, 80))
    mass = np.outer(weights, weights).ravel() / (2 * pi) * model.likelihood()
    assert isclose(float(mass.sum()), normalizer, rel_tol=5e-8)
    assert isclose(float(np.average(model.law(10)[1], weights=mass)), aep, rel_tol=1e-8)


def test_unsupported_law_and_failed_seed_stop_replay() -> None:
    with pytest.raises(ValueError, match="unsupported"):
        replay("lp3", 0.5, 87, 512)
    with pytest.raises(ValueError, match="weight gate"):
        replay("gev", 0.2, 87, 16)
