"""Select the routine or full synthetic scientific comparator scope."""

import pytest


def pytest_addoption(parser: pytest.Parser) -> None:
    parser.addoption(
        "--routine-comparators",
        action="store_true",
        default=False,
        help="Run only seed 87 in issue #13 comparators; default pytest retains both original seeds.",
    )


@pytest.fixture
def issue13_seeds(request: pytest.FixtureRequest) -> tuple[int, ...]:
    """Use the existing WP06 seed for routine checks and both seeds for qualification."""
    if request.config.getoption("--routine-comparators") is True:
        return (87,)
    return (51, 87)
