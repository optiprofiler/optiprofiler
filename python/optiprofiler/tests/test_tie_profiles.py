"""Profiles of solvers that tie on every problem they both solve have a scale of 1.

When no ratio of the work of two solvers differs from 1, no ratio sets the scale of the log-ratio
profile or of the logarithmic axis of the performance profile. The scale is then 1, not machine
epsilon. The same cases and values as in the MATLAB class TestTieProfiles.
"""
import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from optiprofiler.plotting import (_draw_log_ratio_profiles, _get_extended_performances_data_profile_axes,
                                   _get_log_ratio_profile_axes)
from optiprofiler import benchmark
from optiprofiler.profile_utils import get_default_profile_options, integrate
from optiprofiler.opclasses import Feature

TIE = np.array([[5.0, 5.0], [7.0, 7.0], [3.0, np.nan]])[:, :, np.newaxis]
DIFFERENT = np.array([[4.0, 16.0], [6.0, 6.0], [3.0, np.nan]])[:, :, np.newaxis]


def empty_curves():
    return {'perf': [[None, None], [None, None]], 'data': [[None, None], [None, None]], 'log_ratio': [None, None]}


def options(**changes):
    result = get_default_profile_options([abs, abs], Feature('plain'), {})
    result.update(changes)
    return result


def test_log_ratio_of_a_tie_has_the_scale_one():
    # Two problems on which the solvers need the same work, and one that the first solver alone
    # solves: its bar goes down to -1.1, not to -1.1 times machine epsilon.
    x, y, ratio_max, n_fail, curves = _get_log_ratio_profile_axes(TIE, empty_curves())
    assert ratio_max == 1.0
    assert n_fail == 0
    assert x.tolist() == [1, 2, 3]
    assert y.tolist() == [-1.1, 0.0, 0.0]
    assert [values.tolist() for values in curves['log_ratio'][0]] == [[1], [-1.1]]
    assert [values.tolist() for values in curves['log_ratio'][1]] == [[], []]


def test_log_ratio_without_a_common_problem_has_the_scale_one():
    work = np.array([[3.0, np.nan], [np.nan, 4.0], [np.nan, np.nan]])[:, :, np.newaxis]
    _, y, ratio_max, n_fail, _ = _get_log_ratio_profile_axes(work, empty_curves())
    assert ratio_max == 1.0
    assert n_fail == 1
    assert y.tolist() == [-1.1, -1.1, 1.1, 1.1]


def test_log_ratio_that_differs_keeps_its_own_scale():
    _, y, ratio_max, _, _ = _get_log_ratio_profile_axes(DIFFERENT, empty_curves())
    assert ratio_max == 2.0
    assert y.tolist() == [-2.2, -2.0, 0.0]


def test_performance_axis_of_a_tie_spans_one_unit():
    dimensions = np.array([2, 3, 2])
    x_perf, y_perf, ratio_max_perf, _, _, _, _ = _get_extended_performances_data_profile_axes(
        TIE, dimensions, options(semilogx=True), empty_curves())
    assert ratio_max_perf == 1.0
    # The axis starts at log2(1) = 0 and ends at 1.1; the problem that the second solver does not
    # solve lies at the end.
    assert x_perf[:, 0].tolist() == [0.0, 0.0, 0.0, 0.0, 1.1]
    assert x_perf[:, 1].tolist() == [0.0, 0.0, 0.0, 1.1, 1.1]
    assert y_perf[-1, :, 0] == pytest.approx([1.0, 2.0 / 3.0], abs=1e-15)
    # Without the logarithm the ratios themselves set the scale, as before.
    x_perf, _, ratio_max_perf, _, _, _, _ = _get_extended_performances_data_profile_axes(
        TIE, dimensions, options(semilogx=False), empty_curves())
    assert ratio_max_perf == 1.0
    assert x_perf[:, 1].tolist() == [1.0, 1.0, 1.0, 1.1, 1.1]


def test_performance_axis_that_differs_keeps_its_own_scale():
    _, _, ratio_max_perf, _, _, _, _ = _get_extended_performances_data_profile_axes(
        DIFFERENT, np.array([2, 3, 2]), options(semilogx=True), empty_curves())
    assert ratio_max_perf == 2.0


def test_scores_of_a_tie_are_the_shares_of_solved_problems():
    # The scores are integrals over the axis, so they take its scale; their ratio, which is what
    # the normalized scores are, does not depend on it.
    profile_options = options(semilogx=True)
    curves = _get_extended_performances_data_profile_axes(TIE, np.array([2, 3, 2]), profile_options, empty_curves())[-1]
    first = integrate(curves['perf'][0][1], 'perf', profile_options)
    second = integrate(curves['perf'][1][1], 'perf', profile_options)
    assert first == pytest.approx(1.1, rel=1e-15)
    assert second / first == pytest.approx(2.0 / 3.0, rel=1e-15)


def test_equal_solvers_share_the_scale_one(tmp_path, monkeypatch):
    # Both solve every problem with the same work, so that both curves of the performance profile are 1 from
    # the ratio 1 to the end of the axis, log2(ratio) = 1.1. (The score was 2.4e-16 on the scale of epsilon.)
    monkeypatch.chdir(tmp_path)

    def halve(fun, x0):
        for k in range(30):
            fun(x0 / 2 ** k)
        return x0 / 2 ** 29

    def also(fun, x0):
        return halve(fun, x0)

    _, profile_scores, _ = benchmark([halve, also], plibs=['custom'], ptype='u', maxdim=2, max_tol_order=1, n_jobs=1,
                                     normalized_scores=False, score_only=True, silent=True)
    assert profile_scores[:, 0, 0, 0] == pytest.approx(1.1, rel=1e-12)


def drawn_log_ratio(names):
    work = np.array([[5.0, 5.0], [7.0, 7.0], [3.0, np.nan], [np.nan, 2.0]])[:, :, np.newaxis]
    x, y, ratio_max, n_fail, _ = _get_log_ratio_profile_axes(work, empty_curves())
    figure = Figure()
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    _draw_log_ratio_profiles(ax, x, y, ratio_max, n_fail, names, options())
    figure.canvas.draw()
    return figure, ax


def test_a_log_ratio_profile_of_a_tie_is_drawn_without_an_offset():
    _, ax = drawn_log_ratio(['first', 'second'])
    assert ax.get_ylim() == (-1.1, 1.1)
    # On the scale of machine epsilon the axis carried the multiplier "1e-16" above its ticks.
    assert ax.yaxis.get_offset_text().get_text() == ''
    # The two ties have no bar; the problems that one solver alone solves have one each.
    assert sorted(patch.get_height() for patch in ax.patches) == [-1.1, 1.1]
