"""Labels and title of the history plots: plain words, one font size on a page, a title above the panels."""
import matplotlib
matplotlib.use('Agg')
import numpy as np
import pytest
from matplotlib.figure import Figure

from optiprofiler import plotting, profiles
from optiprofiler.utils import ProfileOption


def options():
    return {
        ProfileOption.ERRORBAR_TYPE: 'minmax',
        ProfileOption.HIST_AGGREGATION: 'min',
        ProfileOption.LINE_COLORS: ['tab:blue', 'tab:orange'],
        ProfileOption.LINE_STYLES: ['-', '--'],
        ProfileOption.LINE_WIDTHS: [1, 1],
        ProfileOption.XLABEL_DATA_PROFILE: 'Number of simplex gradients',
        ProfileOption.FEATURE_STAMP: 'plain',
        ProfileOption.PLOT_OPTIONS: {},
    }


# Function values that reach zero (so that they are shifted on the logarithmic axis), constraint
# violations that reach zero too, and merit values that stay positive.
FUN = np.array([[[4.0, 1.0, 0.0]], [[4.0, 2.0, 1.0]]])
MAXCV = np.array([[[2.0, 0.0, 0.0]], [[2.0, 1.0, 0.0]]])
MERIT = np.array([[[9.0, 5.0, 3.0]], [[9.0, 6.0, 4.0]]])
SHIFT = r'shifted up by $2.22 \times 10^{-16}$'


def labels(cum, ptype, monkeypatch):
    monkeypatch.setattr(plotting, 'set_profile_context', lambda _: {'text.usetex': False})
    figure = Figure(figsize=(12, 4))
    axes = list(np.atleast_1d(figure.subplots(1, 1 if ptype == 'u' else 3)))
    plotting.draw_hist(FUN, MAXCV, MERIT, [4.0], [2.0], [9.0], ['a', 'b'], axes, cum, ptype, 2,
                       np.full((2, 1), 3), options(), 4.8)
    return [ax.yaxis.label for ax in axes]


def test_labels_use_plain_words_and_put_the_shift_on_a_second_line(monkeypatch):
    raw = labels(False, 'n', monkeypatch)
    assert [label.get_text() for label in raw] == [
        'Function values\n' + SHIFT, 'Maximum constraint violations\n' + SHIFT, 'Merit function values']
    cumulative = labels(True, 'n', monkeypatch)
    assert [label.get_text() for label in cumulative] == [
        'Cumulative minimum of function values\n' + SHIFT,
        'Cumulative minimum of maximum constraint violations\n' + SHIFT,
        'Cumulative minimum of merit function values']
    assert labels(True, 'u', monkeypatch)[0].get_text() == 'Cumulative minimum of function values\n' + SHIFT


@pytest.mark.parametrize('ptype', ['u', 'n'])
def test_all_the_labels_of_a_page_have_one_font_size(ptype, monkeypatch):
    # The size was counted for each label from its text with the LaTeX markup of the shift, so
    # that the labels of the middle panels were much smaller than the others.
    sizes = {label.get_fontsize() for cum in (False, True) for label in labels(cum, ptype, monkeypatch)}
    assert sizes == {10.0}
    # In a small figure the longest label that the page can have sets the size of them all.
    monkeypatch.setattr(plotting, 'set_profile_context', lambda _: {'text.usetex': False})
    figure = Figure(figsize=(9, 2))
    axes = list(figure.subplots(1, 3))
    plotting.draw_hist(FUN, MAXCV, MERIT, [4.0], [2.0], [9.0], ['a', 'b'], axes, False, 'n', 2,
                       np.full((2, 1), 3), options(), 2.0)
    sizes = {ax.yaxis.label.get_fontsize() for ax in axes}
    assert len(sizes) == 1
    longest = 'Cumulative minimum of maximum constraint violations'
    assert sizes.pop() == pytest.approx(1.2 * 2.0 * matplotlib.rcParams['figure.dpi'] / len(longest))


@pytest.mark.parametrize('mode, problem_type, panels', [('combined', 'u', 2), ('combined', 'n', 6), ('raw', 'n', 3), ('cummin', 'u', 1)])
def test_the_title_of_a_page_stands_above_the_middle_panel_of_the_first_row(mode, problem_type, panels, tmp_path, monkeypatch):
    # The title of the two-row page was a title of the figure: centred on the page, whose left part
    # holds the labels of the y-axes, and far above the panels.
    monkeypatch.setattr(plotting, 'set_profile_context', lambda _: {'text.usetex': False})
    seen = {}

    def keep(figure, *args, **kwargs):
        seen['suptitle'] = figure._suptitle
        seen['titles'] = [ax.get_title() for ax in figure.axes]
        seen['gids'] = [ax.title.get_gid() for ax in figure.axes]

    monkeypatch.setattr(Figure, 'savefig', keep)
    profiles._save_problem_history_pdf(
        tmp_path / 'page.pdf', mode, 'P', problem_type, 2, ['a', 'b'], FUN, MAXCV, MERIT, [4.0], [2.0], [9.0],
        np.full((2, 1), 3), options(), 6.4, 4.8, 6.4, {'text.usetex': False})
    assert seen['suptitle'] is None
    columns = 1 if problem_type == 'u' else 3
    expected = [''] * panels
    expected[columns // 2] = 'Solving "P" with "plain" feature'
    assert seen['titles'] == expected
    assert seen['gids'][columns // 2] == 'optiprofiler-title'
