"""Numerical identity and resource guards for workflow-local LH stream reuse."""

import numpy as np
import pytest

from ffa_methods.estimators import gev_lh_calibration as calibration
from ffa_methods.estimators.gev_lh_calibration import LHCalibrationStreams, LHPrecisionError, calibrate_fitted_lh


@pytest.mark.parametrize(("count", "shift", "seed"), [(20, 4, 2026125100), (60, 0, 2026125120)])
def test_full_stream_ratio_and_calibration_identity(count: int, shift: int, seed: int) -> None:
    streams = LHCalibrationStreams(count, seed)
    weights = calibration._gap_weights(count, shift)  # pyright: ignore[reportPrivateUsage]
    for shape in (-0.8, -1e-12, 0.0, 1e-12, 0.6):
        direct = calibration._simulation_batches(count, shape, seed, weights, None)  # pyright: ignore[reportPrivateUsage]
        cached = calibration._cached_ratios(streams, count, shape, seed, weights)  # pyright: ignore[reportPrivateUsage]
        assert cached is not None
        assert np.array_equal(cached.view(np.uint64), direct.view(np.uint64))
        try:
            expected = calibrate_fitted_lh(count, shape, shift, seed=seed)
        except LHPrecisionError as error:
            with pytest.raises(LHPrecisionError) as caught:
                calibrate_fitted_lh(count, shape, shift, seed=seed, streams=streams)
            assert str(caught.value) == str(error)
        else:
            actual = calibrate_fitted_lh(count, shape, shift, seed=seed, streams=streams)
            assert actual == expected
    assert streams.cached_bytes == 200_000 * count * 8


@pytest.mark.parametrize("seed", [2026122100, 2026122101])
def test_full_stream_variance_refusal_identity(seed: int) -> None:
    streams = LHCalibrationStreams(20, seed)
    with pytest.raises(LHPrecisionError) as direct:
        calibrate_fitted_lh(20, -0.8, 4, seed=seed)
    with pytest.raises(LHPrecisionError) as cached:
        calibrate_fitted_lh(20, -0.8, 4, seed=seed, streams=streams)
    assert str(cached.value) == str(direct.value)


def test_cache_is_bounded_and_workflow_local(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(calibration, "_BATCHES", 3)
    monkeypatch.setattr(calibration, "_RECORDS_PER_BATCH", 64)
    streams = LHCalibrationStreams(60, 70)
    other = LHCalibrationStreams(60, 70)
    assert streams.cached_bytes == other.cached_bytes == 0
    for seed in range(70, 75):
        stream = streams.get(60, seed)
        assert stream is not None
        assert stream.shape == (3, 64, 60)
        assert not stream.flags.writeable
        assert streams.get(60, seed) is stream
    assert streams.cached_bytes == 5 * 3 * 64 * 60 * 8
    assert other.cached_bytes == 0
    assert streams.get(59, 70) is None
    assert streams.get(60, 69) is None
    assert streams.get(60, 75) is None
    assert streams.cached_bytes == 5 * 3 * 64 * 60 * 8
    streams.disable()
    assert streams.cached_bytes == 0
    assert streams.get(60, 70) is None


def test_allocation_failure_discards_cache_and_reuses_direct_stream(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(calibration, "_BATCHES", 3)
    monkeypatch.setattr(calibration, "_RECORDS_PER_BATCH", 64)
    streams = LHCalibrationStreams(20, 70)
    assert streams.get(20, 70) is not None
    weights = calibration._gap_weights(20, 2)  # pyright: ignore[reportPrivateUsage]
    expected = calibration._simulation_batches(20, 0.2, 72, weights, None)  # pyright: ignore[reportPrivateUsage]

    def fail(_count: int, _seed: int) -> None:
        raise MemoryError

    monkeypatch.setattr(streams, "get", fail)
    actual = calibration._simulation_batches(20, 0.2, 72, weights, streams)  # pyright: ignore[reportPrivateUsage]
    assert streams.cached_bytes == 0
    assert np.array_equal(actual.view(np.uint64), expected.view(np.uint64))


def test_ambiguous_signed_zero_uses_direct_fallback(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(calibration, "_BATCHES", 3)
    monkeypatch.setattr(calibration, "_RECORDS_PER_BATCH", 64)
    streams = LHCalibrationStreams(20, 70)
    weights = calibration._gap_weights(20, 0)  # pyright: ignore[reportPrivateUsage]
    expected = calibration._simulation_batches(20, 0.0, 70, weights, None)  # pyright: ignore[reportPrivateUsage]
    ambiguous = np.zeros((3, 64, 20), dtype=np.float64)
    monkeypatch.setattr(streams, "get", lambda _count, _seed: ambiguous)
    actual = calibration._simulation_batches(20, 0.0, 70, weights, streams)  # pyright: ignore[reportPrivateUsage]
    assert np.array_equal(actual.view(np.uint64), expected.view(np.uint64))
