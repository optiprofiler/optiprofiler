"""The logarithmic axis of a history plot is set by the curves, not by the lowest edge of an error band."""
import numpy as np
from matplotlib.figure import Figure
import pytest

from optiprofiler import Feature
from optiprofiler.plotting import compute_y_shift, draw_fun_maxcv_merit_hist
from optiprofiler.profile_utils import get_default_profile_options


def solver(fun, x0):
    return x0


def draw(history, errorbar_type, is_cum):
    options = get_default_profile_options([solver, solver], Feature('plain'), {'errorbar_type': errorbar_type, 'plot_options': {'rc': {'text.usetex': False}}})
    axes = Figure().subplots()
    n_eval = np.full(history.shape[:2], history.shape[2])
    draw_fun_maxcv_merit_hist(axes, history, ['A', 'B'], is_cum, 2, compute_y_shift(history, options), n_eval, options)
    curves = np.concatenate([line.get_ydata() for line in axes.lines])
    return axes.get_ylim(), curves


@pytest.mark.parametrize('errorbar_type', ['meanstd', 'minmax'])
@pytest.mark.parametrize('is_cum', [False, True])
def test_axis_follows_the_curves(errorbar_type, is_cum):
    # Two solvers, three runs that differ much: the band goes down to zero (and, with meanstd, below).
    decay = 10.0 ** np.linspace(2, 0, 50)
    history = np.stack([decay * factor for factor in (0.0, 1.0, 2.5)])[None].repeat(2, axis=0)
    (low, high), curves = draw(history, errorbar_type, is_cum)
    assert low <= curves.min() and curves.max() <= high
    assert np.log10(high / low) < np.log10(curves.max() / curves.min()) + 2
    assert low > 1e-3


def test_axis_of_a_single_run_is_unchanged():
    history = np.array([[[5.0, 2.0, -3.0]], [[4.0, 1.0, 0.5]]])
    (low, _), curves = draw(history, 'minmax', False)
    assert curves.min() < 1e-14 and low <= curves.min()
