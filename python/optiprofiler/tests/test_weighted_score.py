"""The score of a profile is the integral of the profile times score_weight_fun."""
import numpy as np
import pytest

from optiprofiler.profile_utils import integrate
from optiprofiler.utils import ProfileOption


def test_weight_is_integrated_over_each_interval():
    # The profile is 0.5 on [0, 1) and 1 on [1, 3): with the weight 1 / (1 + t) its
    # weighted integral is 0.5 * log(2) + log(4) - log(2).
    x = np.array([0.0, 1.0, 3.0])
    y = np.array([0.5, 1.0, 1.0])
    opts = {ProfileOption.SCORE_WEIGHT_FUN: lambda t: 1.0 / (1.0 + t)}
    expected = 0.5 * np.log(2.0) + np.log(4.0) - np.log(2.0)
    for kind in ('perf', 'data'):
        np.testing.assert_allclose(integrate((x, y), kind, opts), expected, rtol=1e-10)
    # The value of the weight at the left end of each interval alone gives 0.5 + 1.
    assert abs(integrate((x, y), 'perf', opts) - 1.5) > 0.3


def test_weight_that_vanishes_inside_an_interval():
    # Only ratios below 2 count. The profile is 1 on [1.5, 5): the weighted integral is 0.5,
    # not the length 3.5 of the interval.
    x = np.array([1.5, 5.0])
    y = np.array([1.0, 1.0])
    opts = {ProfileOption.SCORE_WEIGHT_FUN: lambda t: (np.asarray(t) < 2.0).astype(float)}
    # The jump lies inside one of the finest panels: the error is at most their length, 3.5 / 4096.
    np.testing.assert_allclose(integrate((x, y), 'perf', opts), 0.5, atol=3.5 / 4096)


def test_weight_is_refined_until_the_stated_error():
    # 2 + cos(40 t) on [0, 4] needs more than the first sixteen panels: its integral is 8 + sin(160) / 40.
    x = np.array([0.0, 4.0])
    y = np.array([1.0, 1.0])
    opts = {ProfileOption.SCORE_WEIGHT_FUN: lambda t: 2.0 + np.cos(40.0 * np.asarray(t))}
    expected = 8.0 + np.sin(160.0) / 40.0
    np.testing.assert_allclose(integrate((x, y), 'perf', opts), expected, rtol=1e-9)


def test_negative_weight_is_rejected():
    x = np.array([0.0, 1.0, 3.0])
    y = np.array([0.5, 1.0, 1.0])
    for weight in (lambda t: -1.0, lambda t: 1.0 - np.asarray(t), lambda t: np.cos(np.asarray(t))):
        with pytest.raises(ValueError, match='nonnegative'):
            integrate((x, y), 'perf', {ProfileOption.SCORE_WEIGHT_FUN: weight})


def test_constant_weight_keeps_the_arithmetic_of_the_plain_integral():
    rng = np.random.default_rng(0)
    x = np.cumsum(rng.random(50))
    y = np.sort(rng.random(50))
    assert integrate((x, y), 'perf', {}) == np.sum(np.diff(x) * y[:-1])
    assert integrate((x, y), 'perf', {ProfileOption.SCORE_WEIGHT_FUN: lambda t: 3.0}) == np.sum(np.diff(x) * y[:-1] * 3.0)
    assert integrate((x, y), 'perf', {ProfileOption.SCORE_WEIGHT_FUN: lambda t: np.full(np.shape(t), 3.0)}) == np.sum(np.diff(x) * y[:-1] * 3.0)
