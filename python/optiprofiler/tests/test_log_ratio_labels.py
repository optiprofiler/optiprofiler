"""The names of the two solvers of a log-ratio profile stand in its corners and fit the panel."""
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from optiprofiler.opclasses import Feature
from optiprofiler.plotting import _draw_log_ratio_profiles, _get_log_ratio_profile_axes, _log_ratio_label_fontsize
from optiprofiler.profile_utils import get_default_profile_options


def drawn_log_ratio(names):
    work = np.array([[5.0, 5.0], [7.0, 7.0], [3.0, np.nan], [np.nan, 2.0]])[:, :, np.newaxis]
    curves = {'perf': [[None, None], [None, None]], 'data': [[None, None], [None, None]], 'log_ratio': [None, None]}
    x, y, ratio_max, n_fail, _ = _get_log_ratio_profile_axes(work, curves)
    figure = Figure()
    FigureCanvasAgg(figure)
    ax = figure.subplots()
    profile_options = get_default_profile_options([abs, abs], Feature('plain'), {'plot_options': {'rc': {'text.usetex': False}}})
    _draw_log_ratio_profiles(ax, x, y, ratio_max, n_fail, names, profile_options)
    figure.canvas.draw()
    return figure, ax


def test_names_of_the_solvers_stand_in_the_corners_and_fit_the_panel():
    long_name = 'a' * 60
    # With a smallest size of 6 points, names of 300 characters left the panel and the page was
    # as wide as the names.
    for names in (['first', 'second'], [long_name, 'second'], ['a' * 300, 'second']):
        figure, ax = drawn_log_ratio(names)
        lower, upper = ax.texts
        assert (lower.get_text(), upper.get_text()) == tuple(names)
        # The first solver, whose bars go down, is named in the lower right corner; the second,
        # whose bars go up, in the upper left corner.
        assert lower.get_transform() is ax.transAxes and upper.get_transform() is ax.transAxes
        assert lower.get_position() == (0.97, 0.04)
        assert (lower.get_horizontalalignment(), lower.get_verticalalignment()) == ('right', 'bottom')
        assert upper.get_position() == (0.03, 0.96)
        assert (upper.get_horizontalalignment(), upper.get_verticalalignment()) == ('left', 'top')
        assert upper.get_fontsize() == 24.0
        renderer = figure.canvas.get_renderer()
        panel = ax.get_window_extent(renderer)
        for label in (lower, upper):
            extent = label.get_window_extent(renderer)
            assert panel.x0 <= extent.x0 and extent.x1 <= panel.x1
        if names[0] == 'first':
            assert lower.get_fontsize() == 24.0
        elif names[0] == long_name:
            # A name of 60 characters is written smaller, so that it stays in the panel.
            assert 6.0 <= lower.get_fontsize() < 24.0
        else:
            assert 1.0 <= lower.get_fontsize() < 6.0


def test_the_size_of_a_name_follows_the_width_of_the_panel():
    figure = Figure(figsize=(6.4, 4.8))
    ax = figure.subplots()
    assert _log_ratio_label_fontsize(ax, 'solver') == 24.0
    assert _log_ratio_label_fontsize(ax, '') == 24.0
    sizes = [_log_ratio_label_fontsize(ax, 'a' * count) for count in (30, 60, 120, 300, 100000)]
    assert sizes == sorted(sizes, reverse=True)
    # The size is reduced as far as the name needs; one point is the least.
    panel_width = ax.bbox.width * 72.0 / figure.dpi
    assert sizes[0] < 24.0 and sizes[3] == 0.9 * panel_width / (0.6 * 300) < 6.0 and sizes[-1] == 1.0
