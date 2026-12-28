"""The NumPy warnings of a problem at its initial point are not shown, as those during a run are not."""
import warnings

import numpy as np
import pytest

from optiprofiler import Problem, benchmark


def overflows(x):
    return float(np.exp(1e3 * np.sum(x)) + np.sum(x ** 2))


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


@pytest.mark.parametrize('feature', ['plain', 'perturbed_x0', 'noisy+truncated'])
def test_no_warning_of_the_problem_at_the_start(feature):
    with warnings.catch_warnings(record=True) as shown:
        warnings.simplefilter('always')
        scores = benchmark([stay, half], problem=Problem(overflows, [1.0, 2.0]), feature_name=feature, score_only=True, silent=True, n_jobs=1)[0]
    assert [str(item.message) for item in shown if issubclass(item.category, RuntimeWarning)] == []
    # The value itself is what it was: an infinite start cannot be scored.
    assert np.all(np.isnan(scores))
