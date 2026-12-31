"""Dispatch registered Bayesian workflows to preparation and execution."""

from collections.abc import Callable
from dataclasses import replace
from hashlib import sha256

from ffa_toolkit import report_schema
from ffa_toolkit.bayesian_exposure_workflow import prepare_exposure, prepare_family_exposure
from ffa_toolkit.bayesian_rating_workflow import prepare_exposure_rating, prepare_shared_rating
from ffa_toolkit.bayesian_systematic_workflow import (
    prepare_additional,
    prepare_fixed_shape,
    prepare_flat_lognormal,
    prepare_lognormal,
    prepare_shape,
)
from ffa_toolkit.bayesian_threshold_workflow import prepare_arr_threshold
from ffa_toolkit.bayesian_workflow_common import BayesianRequest, FitContext, FitResult, PreparedFit
from ffa_toolkit.depth_input import DepthInput, InputConversion

BAYESIAN_SCHEMAS = report_schema.BAYESIAN_SCHEMAS


def _prepare(request: BayesianRequest) -> PreparedFit:
    spec = report_schema.workflow_for(request.values.get("schema_version"))
    prepare = _PREPARE_FIT.get(spec.route)
    if prepare is None:
        msg = "expected a registered Bayesian fit schema"
        raise ValueError(msg)
    if isinstance(request.shift, DepthInput) and not spec.supports_depth:
        msg = "this discharge workflow cannot be used with depth or elevation inputs"
        raise ValueError(msg)
    if request.frequency_report and spec.plot_refusal:
        # Check the fit inputs before returning the workflow's unconditional plot refusal.
        prepare(replace(request, frequency_report=False))
        raise report_schema.PlotEligibilityError(spec.plot_refusal)
    return prepare(request)


def validate_bayesian(
    raw_ams: bytes,
    values: dict[str, object],
    *,
    shift: InputConversion = 0,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
) -> tuple[int, int]:
    """Bind the actual model and controls, returning declared and informative years."""
    return _prepare(BayesianRequest(raw_ams, values, frequency_report, shift, warning_threshold)).counts


def calculate_bayesian(
    raw_ams: bytes,
    raw_settings: bytes,
    values: dict[str, object],
    *,
    frequency_report: bool = False,
    warning_threshold: float | None = None,
    shift: InputConversion = 0,
) -> FitResult:
    """Compose the admitted target, proposal, posterior and report."""
    prepared = _prepare(BayesianRequest(raw_ams, values, frequency_report, shift, warning_threshold))
    return prepared.execute(
        FitContext(sha256(raw_settings).hexdigest(), warning_threshold, isinstance(shift, DepthInput))
    )


_PREPARE_FIT: dict[str, Callable[[BayesianRequest], PreparedFit]] = {
    "lognormal": prepare_lognormal,
    "shape": prepare_shape,
    "additional": prepare_additional,
    "fixed_shape": prepare_fixed_shape,
    "exposure": prepare_exposure,
    "family_exposure": prepare_family_exposure,
    "shared_rating": prepare_shared_rating,
    "exposure_rating": prepare_exposure_rating,
    "arr_threshold": prepare_arr_threshold,
    "flat_lognormal": prepare_flat_lognormal,
}
