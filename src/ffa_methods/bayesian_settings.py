"""Typed validation for Bayesian fit settings, shared by preflight and execution."""

from dataclasses import dataclass, replace
from itertools import pairwise
from math import isfinite
from typing import cast

from ffa_methods.contracts import ResultMeaning
from ffa_methods.importance_precision import PrecisionPlan, PrecisionRequest
from ffa_methods.importance_proposal import CurvatureControls, validate_curvature_inputs
from ffa_methods.importance_sampling import ExplicitNormalProposal, ExplicitSamplingControls
from ffa_methods.lognormal_mcse import MCSE_MODE
from ffa_methods.priors import JointGaussianPrior, LegacyPriorMode
from ffa_methods.regional_prior import RegionalPriorEvidence
from ffa_methods.report_schema import settings_text as _text

WITHDRAWN_REFERENCE_PRECISION_MODE = "fixed_budget_reference/1"


def parse_object(value: object, fields: frozenset[str], *, name: str) -> dict[str, object]:
    if not isinstance(value, dict):
        msg = f"{name} must be a JSON object"
        raise TypeError(msg)
    result = cast(dict[str, object], value)
    if frozenset(result) != fields:
        msg = f"{name} keys must match exactly; missing={sorted(fields - set(result))}, unknown={sorted(set(result) - fields)}"
        raise ValueError(msg)
    return result


def parse_number(value: object, *, name: str) -> float:
    if type(value) not in (int, float):
        msg = f"{name} must be a finite number (not boolean)"
        raise ValueError(msg)
    result = float(cast(int | float, value))
    if not isfinite(result):
        msg = f"{name} must be finite"
        raise ValueError(msg)
    return result


def parse_integer(value: object, *, name: str) -> int:
    if type(value) is not int:
        msg = f"{name} must be an integer (not boolean)"
        raise ValueError(msg)
    return value


def parse_items(value: object, *, name: str, maximum: int = 200) -> list[object]:
    if not isinstance(value, list) or len(cast(list[object], value)) > maximum:
        msg = f"{name} must be an array of at most {maximum} entries"
        raise ValueError(msg)
    return cast(list[object], value)


def parse_vector(value: object, *, name: str, maximum: int = 2) -> tuple[float, ...]:
    return tuple(parse_number(item, name=name) for item in parse_items(value, name=name, maximum=maximum))


def parse_optional_number(value: object, *, name: str) -> float | None:
    return None if value is None else parse_number(value, name=name)


def _level(value: object, *, name: str) -> float:
    result = parse_number(value, name=name)
    if not 0 < result < 1:
        msg = f"{name} must be strictly between zero and one"
        raise ValueError(msg)
    return result


def _ordered(value: object, *, name: str, probability: bool, allow_zero: bool = False) -> tuple[float, ...]:
    numbers = parse_vector(value, name=name, maximum=200)
    if any(n < 0 or (n == 0 and not allow_zero) or (probability and n >= 1) for n in numbers) or any(
        b <= a for a, b in pairwise(numbers)
    ):
        domain = "nonnegative" if allow_zero else "positive"
        msg = f"{name} must be strictly increasing, {domain} and within the requested domain"
        raise ValueError(msg)
    return numbers


@dataclass(frozen=True, slots=True)
class OutputSettings:
    probabilities: tuple[float, ...]
    discharges: tuple[float, ...]
    interval_mass: float


def parse_outputs(raw: object, *, allow_zero_discharge: bool = False) -> OutputSettings:
    values = parse_object(
        raw, frozenset({"non_exceedance_probabilities", "discharges", "interval_mass"}), name="outputs"
    )
    probs = _ordered(values["non_exceedance_probabilities"], name="non_exceedance_probabilities", probability=True)
    flows = _ordered(values["discharges"], name="discharges", probability=False, allow_zero=allow_zero_discharge)
    mass = _level(values["interval_mass"], name="interval_mass")
    if not 0 < len(probs) + len(flows) <= 200 or not 0 < (1 - mass) / 2 < 1 - (1 - mass) / 2 < 1:
        msg = "one to 200 output levels/flows and representable central interval endpoints are required"
        raise ValueError(msg)
    return OutputSettings(probs, flows, mass)


def normalized_report_outputs(outputs: OutputSettings) -> dict[str, object]:
    return {
        "non_exceedance_probabilities": outputs.probabilities,
        "discharges": outputs.discharges,
        "interval_mass": outputs.interval_mass,
    }


@dataclass(frozen=True, slots=True)
class ProposalSettings:
    start: tuple[tuple[str, float], ...]
    controls: CurvatureControls
    gamma: float


def parse_proposal(raw: object, coordinates: tuple[str, ...]) -> ProposalSettings:
    keys = frozenset(
        {
            "start",
            "gamma",
            "scales",
            "initial_step",
            "max_refinements",
            "max_iterations",
            "gradient_tolerance",
            "mode_tolerance",
            "curvature_tolerance",
            "max_condition",
        }
    )
    v = parse_object(raw, keys, name="proposal")
    proposal = ProposalSettings(
        tuple(zip(coordinates, parse_vector(v["start"], name="proposal start"), strict=True)),
        CurvatureControls(
            scales=parse_vector(v["scales"], name="proposal scales"),
            initial_step=parse_number(v["initial_step"], name="initial_step"),
            max_refinements=parse_integer(v["max_refinements"], name="max_refinements"),
            max_iterations=parse_integer(v["max_iterations"], name="max_iterations"),
            gradient_tolerance=parse_number(v["gradient_tolerance"], name="gradient_tolerance"),
            mode_tolerance=parse_number(v["mode_tolerance"], name="mode_tolerance"),
            curvature_tolerance=parse_number(v["curvature_tolerance"], name="curvature_tolerance"),
            max_condition=parse_number(v["max_condition"], name="max_condition"),
        ),
        parse_number(v["gamma"], name="gamma"),
    )
    validate_curvature_inputs(coordinates, proposal.start, proposal.controls, proposal.gamma)
    return proposal


def parse_sampling(raw: object) -> ExplicitSamplingControls:
    v = parse_object(
        raw,
        frozenset({"rng", "draw_count", "random_seed", "minimum_effective_size", "maximum_single_weight"}),
        name="sampling",
    )
    if v["rng"] != "python_random_gauss":
        msg = "sampling requires the explicitly supported python_random_gauss stream"
        raise ValueError(msg)
    return ExplicitSamplingControls(
        draw_count=parse_integer(v["draw_count"], name="draw_count"),
        random_seed=parse_integer(v["random_seed"], name="random_seed"),
        minimum_effective_size=parse_number(v["minimum_effective_size"], name="minimum_effective_size"),
        maximum_single_weight=parse_number(v["maximum_single_weight"], name="maximum_single_weight"),
    )


def _precision_request(raw: object, outputs: OutputSettings, *, allow_location_mean: bool) -> PrecisionRequest:
    v = parse_object(
        raw,
        frozenset(
            {"meaning", "absolute_tolerance", "non_exceedance", "discharge", "interval_mass", "side", "log_moment"}
        ),
        name="precision request",
    )
    meaning = _text(v["meaning"], name="precision meaning")
    side, moment = v["side"], v["log_moment"]
    if side not in (None, "lower", "upper") or moment not in (None, "mean", "standard_deviation"):
        msg = "unsupported precision side or logarithmic moment"
        raise ValueError(msg)
    request = PrecisionRequest(
        meaning="parameter_mean" if meaning == "parameter_mean" else ResultMeaning(meaning),
        absolute_tolerance=parse_number(v["absolute_tolerance"], name="absolute_tolerance"),
        non_exceedance=parse_optional_number(v["non_exceedance"], name="non_exceedance"),
        discharge=parse_optional_number(v["discharge"], name="discharge"),
        interval_mass=parse_optional_number(v["interval_mass"], name="interval_mass"),
        side=side,
        log_moment=moment,
    )
    if (
        (request.non_exceedance is not None and request.non_exceedance not in outputs.probabilities)
        or (request.discharge is not None and request.discharge not in outputs.discharges)
        or (request.interval_mass is not None and request.interval_mass != outputs.interval_mass)
        or (request.meaning == "parameter_mean" and not allow_location_mean)
    ):
        msg = "precision request does not identify a configured output or admitted location mean"
        raise ValueError(msg)
    return request


@dataclass(frozen=True, slots=True)
class AuditSettings:
    plan: PrecisionPlan
    requests: tuple[PrecisionRequest, ...]
    report_scalar_reservation: int


def parse_precision(
    raw: object, sampling: ExplicitSamplingControls, outputs: OutputSettings, *, fixed: bool
) -> AuditSettings | None:
    if raw in ({"mode": "not_assessed"}, {"mode": MCSE_MODE}):
        return None
    if isinstance(raw, dict) and cast(dict[str, object], raw).get("mode") == WITHDRAWN_REFERENCE_PRECISION_MODE:
        msg = "fixed_budget_reference/1 precision mode has been withdrawn; choose an explicit supported precision mode"
        raise ValueError(msg)
    keys = frozenset(
        {
            "mode",
            "audit_seeds",
            "maximum_total_draws",
            "maximum_scalar_evaluations",
            "alpha",
            "minimum_side_count",
            "minimum_side_ess",
            "maximum_log_ratio",
            "criterion_source",
            "requests",
        }
    )
    v = parse_object(cast(object, raw), keys, name="precision")
    if v["mode"] != "fixed_budget":
        msg = "precision mode must explicitly be not_assessed, approximate_mcse or fixed_budget"
        raise ValueError(msg)
    maximum_log_ratio = parse_number(v["maximum_log_ratio"], name="maximum_log_ratio")
    requests = tuple(
        _precision_request(item, outputs, allow_location_mean=fixed)
        for item in parse_items(v["requests"], name="precision requests")
    )
    if len({replace(request, absolute_tolerance=1.0) for request in requests}) != len(requests):
        msg = "precision output identities must be unique, regardless of tolerance"
        raise ValueError(msg)
    # The report sampler runs once; the existing audit replays that primary
    # stream and independently samples its audit streams. Reserve all draws.
    report_reservation = sampling.draw_count * (300 * len(outputs.probabilities) + 20 * len(outputs.discharges) + 10)
    plan = PrecisionPlan(
        primary=sampling,
        audit_seeds=tuple(
            parse_integer(seed, name="audit seed") for seed in parse_items(v["audit_seeds"], name="audit_seeds")
        ),
        maximum_total_draws=parse_integer(v["maximum_total_draws"], name="maximum_total_draws") - sampling.draw_count,
        maximum_scalar_evaluations=(
            parse_integer(v["maximum_scalar_evaluations"], name="maximum_scalar_evaluations") - report_reservation
        ),
        alpha=_level(v["alpha"], name="alpha"),
        minimum_side_count=parse_integer(v["minimum_side_count"], name="minimum_side_count"),
        minimum_side_ess=parse_number(v["minimum_side_ess"], name="minimum_side_ess"),
        maximum_log_ratio=maximum_log_ratio,
        criterion_source=_text(v["criterion_source"], name="criterion_source"),
    )
    plan.preflight(requests)
    return AuditSettings(plan, requests, report_reservation)


def parse_exposure_proposal(
    raw: object, coordinates: tuple[str, ...], *, name: str = "exposure proposal", family_label: str = "lognormal"
) -> ExplicitNormalProposal:
    v = parse_object(raw, frozenset({"source", "coordinates", "means", "covariance"}), name=name)
    names = tuple(_text(item, name="proposal coordinate") for item in parse_items(v["coordinates"], name="coordinates"))
    if names != coordinates:
        msg = f"{name} must use the exact ordered free {family_label} coordinates"
        raise ValueError(msg)
    return _normal_proposal(v, names, rows=parse_items(v["covariance"], name="proposal covariance", maximum=2))


def _normal_proposal(
    v: dict[str, object], coordinates: tuple[str, ...], *, rows: list[object]
) -> ExplicitNormalProposal:
    return ExplicitNormalProposal(
        coordinates=coordinates,
        means=parse_vector(v["means"], name="proposal means"),
        covariance=tuple(parse_vector(row, name="proposal covariance row") for row in rows),
        source=_text(v["source"], name="proposal source"),
    )


def parse_rating_proposal(raw: object, coordinates: tuple[str, ...]) -> ExplicitNormalProposal:
    v = parse_object(
        raw, frozenset({"law", "source", "coordinates", "means", "covariance"}), name="shared rating proposal"
    )
    named = tuple(_text(item, name="proposal coordinate") for item in parse_items(v["coordinates"], name="coordinates"))
    if v["law"] != "normal" or named != coordinates:
        msg = "shared rating proposal requires a Normal law in the exact ordered free coordinates"
        raise ValueError(msg)
    return _normal_proposal(v, named, rows=parse_items(v["covariance"], name="covariance"))


SYSTEMATIC_FIELDS = frozenset(
    {
        "schema_version",
        "estimator",
        "source_format",
        "source",
        "source_classification",
        "discharge_unit",
        "year_definition",
        "reference_discharge",
        "fixed_log_sd",
        "prior",
        "proposal",
        "sampling",
        "outputs",
        "precision",
    }
)


def parse_gaussian_prior(
    raw: object, coordinates: tuple[str, ...], *, family_label: str = "lognormal"
) -> JointGaussianPrior:
    values = parse_object(raw, frozenset({"mode", "source", "coordinates", "means", "covariance"}), name="prior")
    named = tuple(
        _text(v, name="prior coordinate") for v in parse_items(values["coordinates"], name="coordinates", maximum=2)
    )
    if values["mode"] != "supplied" or named != coordinates:
        msg = f"prior must be supplied Gaussian in the exact ordered free {family_label} coordinates"
        raise ValueError(msg)
    covariance = tuple(
        parse_vector(row, name="prior covariance row")
        for row in parse_items(values["covariance"], name="prior covariance", maximum=2)
    )
    return JointGaussianPrior(
        coordinates=named,
        means=parse_vector(values["means"], name="prior means"),
        covariance=covariance,
        source=_text(values["source"], name="prior source"),
        mode=LegacyPriorMode.SUPPLIED,
    )


def parse_regional_prior(raw: object) -> RegionalPriorEvidence:
    v = parse_object(
        raw,
        frozenset(
            {
                "mode",
                "source",
                "coordinates",
                "means",
                "covariance",
                "reference_discharge",
                "discharge_unit",
                "analysed_gauge",
                "training_gauges",
                "gauge_id_namespace",
                "training_source",
                "site_in_regional_estimate",
                "overlap_policy",
            }
        ),
        name="regional prior",
    )
    if v["mode"] != "regional" or v["site_in_regional_estimate"] is not False:
        msg = "regional prior requires regional mode and explicit absence of analysed-gauge contribution"
        raise ValueError(msg)
    return RegionalPriorEvidence(
        prior=JointGaussianPrior(
            coordinates=tuple(
                _text(c, name="prior coordinate") for c in parse_items(v["coordinates"], name="coordinates", maximum=2)
            ),
            means=parse_vector(v["means"], name="regional prior means"),
            covariance=tuple(
                parse_vector(row, name="regional covariance row")
                for row in parse_items(v["covariance"], name="regional covariance", maximum=2)
            ),
            source=_text(v["source"], name="regional prior source"),
            mode=LegacyPriorMode.REGIONAL,
            site_in_regional_estimate=False,
        ),
        reference_discharge=parse_number(v["reference_discharge"], name="regional reference_discharge"),
        discharge_unit=_text(v["discharge_unit"], name="regional discharge_unit"),
        analysed_gauge=_text(v["analysed_gauge"], name="analysed_gauge"),
        training_gauges=tuple(
            _text(gauge, name="training gauge")
            for gauge in parse_items(v["training_gauges"], name="training_gauges", maximum=10000)
        ),
        gauge_id_namespace=_text(v["gauge_id_namespace"], name="gauge_id_namespace"),
        training_source=_text(v["training_source"], name="training_source"),
        overlap_policy=_text(v["overlap_policy"], name="overlap_policy"),
    )
