"""The curves of a performance or data profile are drawn above the frame of the panel."""
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from optiprofiler.opclasses import Feature
from optiprofiler.plotting import _draw_performance_data_profiles, _get_extended_performances_data_profile_axes
from optiprofiler.profile_utils import get_default_profile_options

WORK = np.array([[5.0, 5.0], [7.0, 7.0], [3.0, np.nan]])[:, :, np.newaxis]


def test_a_profile_that_runs_along_the_frame_is_drawn_above_it():
    # A solver that solves every problem with the least work has a profile equal to 1 from the
    # start; Matplotlib draws the frame above lines, which used to hide such a curve.
    profile_options = get_default_profile_options([abs, abs], Feature('plain'), {'plot_options': {'rc': {'text.usetex': False}}})
    curves = {'perf': [[None, None], [None, None]], 'data': [[None, None], [None, None]], 'log_ratio': [None, None]}
    x_perf, y_perf, _, x_data, y_data, _, _ = _get_extended_performances_data_profile_axes(
        WORK, np.array([2, 3, 2]), profile_options, curves)
    for x, y in ((x_perf, y_perf), (x_data, y_data)):
        figure = Figure()
        FigureCanvasAgg(figure)
        ax = figure.subplots()
        handles = _draw_performance_data_profiles(ax, x, y, ['first', 'second'], profile_options)
        figure.canvas.draw()
        frame = max(spine.get_zorder() for spine in ax.spines.values())
        assert len(handles) == 2
        assert all(line.get_zorder() > frame for line in handles)
        assert all(line.get_zorder() < ax.legend().get_zorder() for line in handles)
        assert max(handles[0].get_ydata()) == 1.0
