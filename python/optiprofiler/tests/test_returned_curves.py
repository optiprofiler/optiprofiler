"""The returned curves have the layout that the docstring of benchmark describes, and show_versions names every dependency."""
from importlib.metadata import requires
import re

import numpy as np

from optiprofiler import benchmark
from optiprofiler.utils import _get_deps_info


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    for step in (0.5, 0.0):
        fun(step * x0)
    return 0 * x0


def value(curve, t):
    """The step function that a pair (x, y) describes, at t."""
    x, y = curve
    return y[np.searchsorted(x, t, side='right') - 1]


def test_layout_of_the_curves():
    options = dict(plibs=['custom'], n_jobs=1, max_eval_factor=2, max_tol_order=3, score_only=True, silent=True, feature_name='noisy', n_runs=2)
    scores, profile_scores, curves = benchmark([stay, zero], normalized_scores=False, **options)
    assert len(curves) == 3
    for k, curve in enumerate(curves):
        assert set(curve) == {'hist', 'out'}
        for branch in curve.values():
            assert set(branch) == {'perf', 'data', 'log_ratio'} and len(branch['log_ratio']) == 2
            for kind in ('perf', 'data'):
                assert [len(runs) for runs in branch[kind]] == [3, 3]
                for runs in branch[kind]:
                    for t in np.linspace(0, runs[-1][0][-1], 7):
                        assert value(runs[-1], t) == np.mean([value(run, t) for run in runs[:-1]])
        x, y = curve['hist']['perf'][1][-1]
        assert np.sum(np.diff(x) * y[:-1]) == profile_scores[1, k, 0, 0]
    linear = benchmark([stay, zero], semilogx=False, **options)[2]
    for a, b in zip(curves, linear):
        np.testing.assert_allclose(a['hist']['data'][1][0][0][1:-1], np.log2(1 + b['hist']['data'][1][0][0][1:-1]))


def test_show_versions_names_every_dependency():
    declared = {re.match(r'[A-Za-z0-9_.-]+', item)[0].lower() for item in requires('optiprofiler') or [] if 'extra ==' not in item}
    assert declared <= set(_get_deps_info())
