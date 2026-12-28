"""Tests for the plotting module."""
import matplotlib
matplotlib.use('Agg')

import numpy as np
import pytest
import io
import shutil
from matplotlib import pyplot as plt

from optiprofiler.plotting import (
    _draw_perf_detail,
    _draw_data_detail,
    _draw_log_ratio_profiles,
    _get_extended_performances_data_profile_axes,
    _get_log_ratio_profile_axes,
    _get_performance_data_profile_axes,
    _place_solver_legend,
    data_ticks,
    draw_profiles,
    format_profile_text,
    format_float_scientific_latex,
    latex_escape_text,
    perf_ticks,
    set_profile_context,
    summary_legend_extra_width,
    compute_y_shift,
    process_hist_y_axes,
)
from optiprofiler.utils import ProfileOption


def _missing_usetex_tools():
    """The tools that the Agg backend needs to draw usetex text here and that are not installed."""
    # Agg always rasterized TeX through dvipng before text.latex.engine existed.
    tools = ['latex']
    if matplotlib.rcParams.get('text.latex.engine', 'latex+dvipng') == 'latex+dvipng':
        tools.append('dvipng')
    return [tool for tool in tools if shutil.which(tool) is None]


def _legend_column_count(legend):
    # Matplotlib 3.5 stores the same column count as _ncol; later releases
    # renamed it _ncols. Keep the exact layout assertions on both versions.
    return legend._ncols if hasattr(legend, '_ncols') else legend._ncol


class TestPerfTicks:

    def test_semilogx_large(self):
        ticks, labels = perf_ticks(10.0, True)
        assert len(ticks) > 0
        assert len(labels) == len(ticks)
        assert ticks[0] == 0
        assert labels[0] == '1'

    def test_semilogx_medium(self):
        ticks, labels = perf_ticks(3.0, True)
        assert len(ticks) > 0
        assert ticks[0] == 0

    def test_semilogx_small(self):
        ticks, labels = perf_ticks(0.5, True)
        assert len(ticks) == 2
        assert ticks[0] == 0
        assert labels == ['1', '1.41']

    def test_semilogx_very_small(self):
        ticks, labels = perf_ticks(1e-4, True)
        assert len(ticks) == 1
        assert ticks[0] == 0

    def test_linear_large(self):
        ticks, labels = perf_ticks(10.0, False)
        assert len(ticks) > 0
        assert ticks[0] == 1

    def test_linear_medium(self):
        ticks, labels = perf_ticks(3.0, False)
        assert len(ticks) > 0

    def test_linear_small(self):
        ticks, labels = perf_ticks(1.5, False)
        assert len(ticks) == 2

    def test_linear_very_small(self):
        ticks, labels = perf_ticks(1.0, False)
        assert len(ticks) == 1


class TestDataTicks:

    def test_semilogx_large(self):
        ticks, labels = data_ticks(10.0, True)
        assert len(ticks) > 0
        assert len(ticks) <= 6
        assert ticks[0] == 0
        assert labels[0] == '0'
        assert labels[1] == '1'
        assert labels == ['0', '1', '2', '8', '64', '512']

    def test_semilogx_medium(self):
        ticks, labels = data_ticks(3.0, True)
        assert len(ticks) > 0
        assert np.allclose(ticks, np.log2(1.0 + np.array([0.0, 1.0, 2.0, 4.0])))
        assert labels == ['0', '1', '2', '4']

    def test_semilogx_small(self):
        ticks, labels = data_ticks(0.5, True)
        assert len(ticks) == 2
        assert ticks[-1] == 0.5
        assert labels == ['0', '0.41']

    def test_semilogx_very_small(self):
        ticks, labels = data_ticks(0.05, True)
        assert len(ticks) == 1

    def test_linear_large(self):
        ticks, labels = data_ticks(10.0, False)
        assert len(ticks) > 0

    @pytest.mark.parametrize('last, step', [(5, 1), (6, 2), (10, 2), (11, 5), (25, 5), (37, 10), (74, 20), (250, 50), (366, 100), (12345, 5000)])
    def test_linear_ticks_are_round(self, last, step):
        # They were 18, 37, 56, 74 for 74. The same table as in MATLAB: TestRoundTicks.m.
        expected = list(range(0, last + 1, step))
        for function, first in ((data_ticks, []), (perf_ticks, [1])):
            ticks, labels = function(last + 0.7, False)
            wanted = first + [tick for tick in expected if tick > 1] if first else expected
            assert list(ticks) == wanted and labels == [str(tick) for tick in wanted]
            assert len(ticks) <= 7

    def test_linear_medium(self):
        ticks, labels = data_ticks(3.0, False)
        assert len(ticks) > 0

    def test_linear_small(self):
        ticks, labels = data_ticks(0.5, False)
        assert len(ticks) == 2

    def test_linear_very_small(self):
        ticks, labels = data_ticks(0.05, False)
        assert len(ticks) == 1


class TestSetProfileContext:

    def test_returns_dict(self):
        ctx = set_profile_context({})
        assert isinstance(ctx, dict)
        assert 'font.family' in ctx
        assert ctx['font.family'] == 'serif'
        assert ctx['font.size'] == 16
        assert 'text.usetex' in ctx


class TestFormatProfileText:

    def test_plain_text_backend_keeps_literal_text(self):
        assert format_profile_text('a_b#c', {'text.usetex': False}) == 'a_b#c'

    def test_latex_backend_escapes_literal_text(self):
        assert format_profile_text('a_b#c', {'text.usetex': True}) == r'a\_b\#c'


class TestLatexEscapeText:

    def test_escapes_solver_label_special_characters(self):
        assert latex_escape_text(r'a_b#c%d&e$f{g}h^i~j\k') == (
            r'a\_b\#c\%d\&e\$f\{g\}h\^{}i\~{}j\textbackslash{}k'
        )

    def test_escaped_solver_label_can_be_drawn_in_legend(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [0, 1], label=latex_escape_text(r'solver_b#1%'))
        ax.legend()
        fig.canvas.draw()
        plt.close(fig)

    @pytest.mark.skipif(bool(_missing_usetex_tools()),
                        reason=f'Matplotlib {matplotlib.__version__} draws usetex text on Agg with tools that '
                               f'are not installed: {", ".join(_missing_usetex_tools())}')
    def test_escaped_solver_label_can_be_drawn_with_usetex(self):
        with plt.rc_context({'text.usetex': True}):
            fig, ax = plt.subplots()
            ax.plot([0, 1], [0, 1], label=latex_escape_text(r'solver_b#1%'))
            ax.legend()
            # As the profiles are drawn: a raster canvas also needs dvipng on some Matplotlib versions.
            fig.savefig(io.BytesIO(), format='pdf')
            plt.close(fig)


class TestFormatFloatScientificLatex:

    def test_zero(self):
        raw, formatted = format_float_scientific_latex(0)
        assert raw == '0'
        assert formatted == '0'

    def test_one(self):
        raw, formatted = format_float_scientific_latex(1.0)
        assert '1' in raw

    def test_large_number(self):
        raw, formatted = format_float_scientific_latex(1e10)
        assert '10' in formatted

    def test_small_number(self):
        raw, formatted = format_float_scientific_latex(1e-5)
        assert '10' in formatted
        assert '-5' in formatted

    def test_negative(self):
        raw, formatted = format_float_scientific_latex(-3.14e5)
        assert '-' in raw
        assert '-' in formatted

    def test_custom_digits(self):
        raw, formatted = format_float_scientific_latex(1.23456e3, digits=2)
        assert isinstance(raw, str)
        assert isinstance(formatted, str)

    def test_coefficient_one(self):
        raw, formatted = format_float_scientific_latex(1e3)
        assert '10^{3}' in formatted

    def test_exponent_zero(self):
        raw, formatted = format_float_scientific_latex(5.0, digits=2)
        assert '10' not in formatted


class TestComputeYShift:

    def test_basic(self):
        history = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
        opts = {ProfileOption.ERRORBAR_TYPE: 'minmax'}
        shift = compute_y_shift(history, opts)
        assert isinstance(shift, (int, float, np.floating))

    def test_constant_history(self):
        history = np.array([3.0, 3.0, 3.0])
        opts = {ProfileOption.ERRORBAR_TYPE: 'minmax'}
        shift = compute_y_shift(history, opts)
        assert isinstance(shift, (int, float, np.floating))
        assert shift == 0

    def test_with_negative_values(self):
        history = np.array([-1.0, 0.0, 1.0])
        opts = {ProfileOption.ERRORBAR_TYPE: 'minmax'}
        shift = compute_y_shift(history, opts)
        assert shift > 0

    def test_meanstd_mode(self):
        history = np.array([[1.0, 2.0], [3.0, 4.0]])
        opts = {ProfileOption.ERRORBAR_TYPE: 'meanstd'}
        shift = compute_y_shift(history, opts)
        assert isinstance(shift, (int, float, np.floating))


class TestProcessHistYAxes:

    def test_basic(self):
        histories = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
        init = 0.5
        result = process_hist_y_axes(histories, init)
        assert isinstance(result, np.ndarray)

    def test_with_nan(self):
        histories = np.array([[1.0, np.nan, 3.0], [4.0, 5.0, 6.0]])
        init = 0.5
        result = process_hist_y_axes(histories, init)
        assert isinstance(result, np.ndarray)


class TestGetPerformanceDataProfileAxes:

    def test_basic(self):
        work = np.array([[[10.0], [20.0]], [[5.0], [15.0]]])
        denominator = lambda i_problem, i_run: np.nanmin(work[i_problem, :, i_run])
        x, y, ratio_max = _get_performance_data_profile_axes(work, denominator)
        assert np.isfinite(ratio_max)
        assert ratio_max > 0

    def test_all_nan(self):
        work = np.full((3, 2, 1), np.nan)
        denominator = lambda i_problem, i_run: np.nanmin(work[i_problem, :, i_run], initial=np.inf)
        x, y, ratio_max = _get_performance_data_profile_axes(work, denominator)
        assert ratio_max == np.finfo(float).eps

    def test_single_problem(self):
        work = np.array([[[5.0], [10.0]]])
        denominator = lambda i_problem, i_run: np.nanmin(work[i_problem, :, i_run])
        x, y, ratio_max = _get_performance_data_profile_axes(work, denominator)
        assert ratio_max == 2.0


class TestGetExtendedPerformancesDataProfileAxes:

    def _make_profile_options(self):
        return {ProfileOption.SEMILOGX: True}

    def _make_curves(self, n_solvers, n_runs):
        return {
            'perf': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'data': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'log_ratio': [None] * n_solvers,
        }

    def test_basic(self):
        work = np.array([[[10.0], [20.0]], [[5.0], [15.0]]])
        problem_dims = np.array([2, 3])
        curves = self._make_curves(2, 1)
        x_perf, y_perf, ratio_max_perf, x_data, y_data, ratio_max_data, curves = \
            _get_extended_performances_data_profile_axes(work, problem_dims, self._make_profile_options(), curves)
        assert np.isfinite(ratio_max_perf)
        assert np.isfinite(ratio_max_data)
        assert x_perf.shape[1] == 2
        assert x_data.shape[1] == 2

    def test_semilogx_false(self):
        work = np.array([[[10.0], [20.0]]])
        problem_dims = np.array([2])
        opts = {ProfileOption.SEMILOGX: False}
        curves = self._make_curves(2, 1)
        x_perf, y_perf, ratio_max_perf, x_data, y_data, ratio_max_data, curves = \
            _get_extended_performances_data_profile_axes(work, problem_dims, opts, curves)
        assert np.isfinite(ratio_max_perf)


class TestGetLogRatioProfileAxes:

    def _make_curves(self):
        return {
            'perf': [[None], [None]],
            'data': [[None], [None]],
            'log_ratio': [None, None],
        }

    def test_zero_and_nonfinite_work_are_treated_as_failures(self):
        work = np.array([
            [[0.0], [2.0]],
            [[np.nan], [0.0]],
            [[np.inf], [3.0]],
        ])
        x, y, ratio_max, n_solvers_fail, curves = _get_log_ratio_profile_axes(work, self._make_curves())
        assert np.isfinite(ratio_max)
        assert ratio_max > 0
        assert np.all(np.isfinite(y))
        assert n_solvers_fail == 1
        assert curves['log_ratio'][0] is not None
        assert curves['log_ratio'][1] is not None

    def test_draw_log_ratio_profiles_with_zero_work_axis_limit(self):
        work = np.array([[[0.0], [0.0]]])
        x, y, ratio_max, n_solvers_fail, _ = _get_log_ratio_profile_axes(work, self._make_curves())
        fig, ax = plt.subplots()
        _draw_log_ratio_profiles(
            ax,
            x,
            y,
            ratio_max,
            n_solvers_fail,
            ['s1', 's2'],
            {ProfileOption.BAR_COLORS: ['#1f77b4', '#ff7f0e']},
        )
        ylim = ax.get_ylim()
        assert np.all(np.isfinite(ylim))
        plt.close(fig)

    def test_one_bar_color_serves_both_solvers(self):
        # Problem 1 favours the first solver, problem 2 the second, and both
        # fail problem 3, so every bar group is drawn.
        work = np.array([[[1.0], [4.0]], [[4.0], [1.0]], [[np.nan], [np.nan]]])
        x, y, ratio_max, n_solvers_fail, _ = _get_log_ratio_profile_axes(work, self._make_curves())
        fig, ax = plt.subplots()
        _draw_log_ratio_profiles(ax, x, y, ratio_max, n_solvers_fail, ['s1', 's2'],
                                 {ProfileOption.BAR_COLORS: ['r']})
        colors = {tuple(patch.get_facecolor()[:3]) for patch in ax.patches if patch.get_height() != 0}
        assert colors == {(1.0, 0.0, 0.0)}
        assert sum(1 for patch in ax.patches if patch.get_height() > 0) >= 1
        plt.close(fig)


class TestFormatToleranceLabel:

    @pytest.mark.parametrize('template, plain, latex', [
        ('Data profiles ($\\mathrm{tol} = %s$)', 'Data profiles ($\\mathrm{tol} = T$)',
         'Data profiles ($\\mathrm{tol} = T$)'),
        ('50% solved at $%s$', '50% solved at $T$', '50\\% solved at $T$'),
        ('100%% at $%s$', '100% at $T$', '100\\% at $T$'),
        ('$50%$ at $%s$', '$50\\%$ at $T$', '$50\\%$ at $T$'),
        ('kept \\% and \\$ at %s', 'kept \\% and \\$ at T', 'kept \\% and \\$ at T'),
        ('Fraction (%) %d', 'Fraction (%) %d', 'Fraction (\\%) \\%d'),
        ('no placeholder', 'no placeholder', 'no placeholder'),
    ])
    def test_only_the_placeholder_is_substituted(self, template, plain, latex):
        from optiprofiler.plotting import format_tolerance_label
        assert format_tolerance_label(template, 'T', False) == plain
        assert format_tolerance_label(template, 'T', True) == latex

    @pytest.mark.parametrize('usetex', [False, pytest.param(True, marks=pytest.mark.skipif(
        not shutil.which('latex'), reason='LaTeX rendering needs a latex executable'))])
    def test_formatted_labels_render(self, tmp_path, usetex):
        from matplotlib.figure import Figure
        from optiprofiler.plotting import format_tolerance_label
        templates = ['50% solved at $%s$', '100%% at $%s$', '$50%$ at $%s$', 'Fraction (%)']
        with matplotlib.rc_context({'text.usetex': usetex}):
            for template in templates:
                figure = Figure()
                figure.subplots().set_ylabel(format_tolerance_label(template, '10^{-1}', usetex))
                figure.savefig(tmp_path / 'label.pdf')


def test_percent_in_ylabel_templates_reaches_the_saved_profiles(tmp_path):
    from optiprofiler import benchmark
    benchmark([_palette_first, _palette_second], plibs=['custom'], problem_names=['custom1'],
              n_jobs=1, max_eval_factor=2, max_tol_order=1, savepath=str(tmp_path), silent=True,
              draw_hist_plots='none', summarize_log_ratio_profiles=True,
              ylabel_performance_profile='50% solved at $%s$',
              ylabel_data_profile='Solved (%%) at $%s$', ylabel_log_ratio_profile='$100%$ ratio')
    assert len(list(tmp_path.rglob('summary_*.pdf'))) == 1
    assert len(list(tmp_path.rglob('perf_hist_1.pdf'))) == 1


_PALETTE_LIBRARY = '''from optiprofiler import Problem
def palette_select(options): return ['FIRST', 'SECOND']
def palette_load(name):
    return Problem(lambda x: float(x @ x), [1.0, 1.0] if name == 'FIRST' else [-1.0, -1.0], name=name)
'''


def _palette_first(fun, x0):
    fun(x0)
    if x0[0] > 0:
        fun(np.zeros_like(x0))
        return np.zeros_like(x0)
    return x0


def _palette_second(fun, x0):
    fun(x0)
    if x0[0] < 0:
        fun(np.zeros_like(x0))
        return np.zeros_like(x0)
    return x0


@pytest.mark.parametrize('palette', [{'line_colors': ['k'], 'line_styles': ['-', '--']},
                                     {'bar_colors': 'r'}])
def test_one_colour_palette_draws_two_solver_log_ratio_profiles(tmp_path, palette):
    from optiprofiler import benchmark
    library = tmp_path / 'libraries' / 'palette'
    library.mkdir(parents=True)
    (library / 'palette_tools.py').write_text(_PALETTE_LIBRARY)
    benchmark([_palette_first, _palette_second], plibs=['palette'],
              custom_problem_libs_path=str(tmp_path / 'libraries'), n_jobs=1, max_eval_factor=2,
              max_tol_order=1, savepath=str(tmp_path), silent=True, draw_hist_plots='none',
              summarize_log_ratio_profiles=True, **palette)
    assert len(list(tmp_path.rglob('log-ratio_hist_1.pdf'))) == 1
    assert len(list(tmp_path.rglob('log-ratio_out_1.pdf'))) == 1


class TestDrawProfiles:

    def _make_profile_options(self):
        return {
            ProfileOption.SEMILOGX: True,
            ProfileOption.SCORE_ONLY: True,
            ProfileOption.LINE_COLORS: ['#1f77b4', '#ff7f0e'],
            ProfileOption.LINE_STYLES: ['-', '--'],
            ProfileOption.LINE_WIDTHS: [1.5],
            ProfileOption.ERRORBAR_TYPE: 'minmax',
            ProfileOption.XLABEL_PERFORMANCE_PROFILE: '',
            ProfileOption.YLABEL_PERFORMANCE_PROFILE: '',
            ProfileOption.XLABEL_DATA_PROFILE: '',
            ProfileOption.YLABEL_DATA_PROFILE: '',
            ProfileOption.XLABEL_LOG_RATIO_PROFILE: '',
            ProfileOption.YLABEL_LOG_RATIO_PROFILE: '',
        }

    def test_score_only(self):
        n_problems, n_solvers, n_runs = 3, 2, 1
        work = np.random.rand(n_problems, n_solvers, n_runs) * 100 + 1
        problem_dims = np.array([2, 3, 5])
        curves = {
            'perf': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'data': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'log_ratio': [None] * n_solvers,
        }
        fig_perf, fig_data, fig_log_ratio, curves = draw_profiles(
            work, problem_dims, ['s1', 's2'], '0.1', 0,
            None, None, None, False, True, True, False,
            self._make_profile_options(), curves,
        )
        assert fig_perf is None
        assert fig_data is None
        assert fig_log_ratio is None
        assert curves['perf'][0][0] is not None
        assert curves['data'][0][0] is not None
        plt.close('all')

    def test_with_nan_work(self):
        n_problems, n_solvers, n_runs = 2, 2, 1
        work = np.full((n_problems, n_solvers, n_runs), np.nan)
        work[0, 0, 0] = 5.0
        problem_dims = np.array([2, 3])
        curves = {
            'perf': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'data': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'log_ratio': [None] * n_solvers,
        }
        fig_perf, fig_data, fig_log_ratio, curves = draw_profiles(
            work, problem_dims, ['s1', 's2'], '0.1', 0,
            None, None, None, False, True, True, False,
            self._make_profile_options(), curves,
        )
        assert fig_perf is None
        assert fig_data is None
        assert fig_log_ratio is None
        assert curves['perf'][0][0] is not None
        assert curves['data'][0][0] is not None

    def test_many_solver_summary_axes_keep_own_outside_legend(self):
        n_problems, n_solvers, n_runs = 3, 11, 1
        work = np.arange(1, n_problems * n_solvers * n_runs + 1, dtype=float).reshape(n_problems, n_solvers, n_runs)
        problem_dims = np.array([2, 3, 5])
        solver_names = [f's{i_solver}' for i_solver in range(n_solvers)]
        curves = {
            'perf': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'data': [[None] * (n_runs + 1) for _ in range(n_solvers)],
            'log_ratio': [None] * n_solvers,
        }
        profile_options = self._make_profile_options()
        profile_options[ProfileOption.SCORE_ONLY] = False
        profile_options[ProfileOption.LINE_COLORS] = [f'C{i_solver % 10}' for i_solver in range(n_solvers)]
        fig_summary, ax_summary = plt.subplots()
        fig_perf, fig_data, _, _ = draw_profiles(
            work, problem_dims, solver_names, '0.1', 0,
            np.array([ax_summary]), None, None, True, True, False, False,
            profile_options, curves,
        )
        legend = ax_summary.get_legend()
        assert legend is not None
        assert legend._loc == 6  # center left
        assert _legend_column_count(legend) == 1
        plt.close(fig_summary)
        plt.close(fig_perf)
        plt.close(fig_data)


class TestDrawPerfDataDetail:

    def _make_profile_options(self):
        return {
            ProfileOption.SEMILOGX: True,
            ProfileOption.LINE_COLORS: ['#1f77b4', '#ff7f0e'],
            ProfileOption.LINE_STYLES: ['-', '--'],
            ProfileOption.LINE_WIDTHS: [1.5],
            ProfileOption.ERRORBAR_TYPE: 'minmax',
            ProfileOption.XLABEL_PERFORMANCE_PROFILE: 'Perf ratio',
            ProfileOption.YLABEL_PERFORMANCE_PROFILE: 'Perf profiles (tol = %s)',
            ProfileOption.XLABEL_DATA_PROFILE: 'Simplex gradients',
            ProfileOption.YLABEL_DATA_PROFILE: 'Data profiles (tol = %s)',
        }

    def test_draw_perf_detail_finite(self):
        fig, ax = plt.subplots()
        x = np.array([[0, 1, 2, 3], [0, 1, 2, 3]], dtype=float).T
        y = np.array([[[0, 0.5, 0.8, 1.0]], [[0, 0.3, 0.6, 0.9]]], dtype=float).T
        y = y.reshape(4, 2, 1)
        _draw_perf_detail(ax, x, y, 3.0, ['s1', 's2'], self._make_profile_options(), '0.1')
        plt.close(fig)

    def test_draw_perf_detail_inf_ratio(self):
        fig, ax = plt.subplots()
        x = np.array([[0, np.inf], [0, np.inf]], dtype=float).T
        y = np.array([[[0, 0]], [[0, 0]]], dtype=float).T
        y = y.reshape(2, 2, 1)
        _draw_perf_detail(ax, x, y, np.inf, ['s1', 's2'], self._make_profile_options(), '0.1')
        plt.close(fig)

    def test_draw_data_detail_finite(self):
        fig, ax = plt.subplots()
        x = np.array([[0, 1, 2], [0, 1, 2]], dtype=float).T
        y = np.array([[[0, 0.5, 1.0]], [[0, 0.3, 0.8]]], dtype=float).T
        y = y.reshape(3, 2, 1)
        _draw_data_detail(ax, x, y, 2.0, ['s1', 's2'], self._make_profile_options(), '0.1')
        plt.close(fig)

    def test_draw_data_detail_inf_ratio(self):
        fig, ax = plt.subplots()
        x = np.array([[0, np.inf], [0, np.inf]], dtype=float).T
        y = np.array([[[0, 0]], [[0, 0]]], dtype=float).T
        y = y.reshape(2, 2, 1)
        _draw_data_detail(ax, x, y, np.inf, ['s1', 's2'], self._make_profile_options(), '0.1')
        plt.close(fig)

    def test_small_solver_legend_uses_empty_corner(self):
        fig, ax = plt.subplots()
        for i_solver in range(3):
            ax.plot([0.75, 0.85, 0.95], [0.05, 0.10, 0.15], label=f's{i_solver}')
        ax.set_xlim(0.0, 1.0)
        ax.set_ylim(0.0, 1.0)
        _place_solver_legend(ax, 3, default_loc='lower right')
        assert ax.get_legend()._loc == 2  # upper left
        plt.close(fig)

    def test_many_solver_legend_is_outside_and_single_column_for_eleven(self):
        fig, ax = plt.subplots()
        n_solvers = 11
        for i_solver in range(n_solvers):
            ax.plot([0, 1], [i_solver, i_solver + 1], label=f's{i_solver}')
        _place_solver_legend(ax, n_solvers, default_loc='lower right')
        legend = ax.get_legend()
        assert legend._loc == 6  # center left
        assert _legend_column_count(legend) == 1
        assert legend.get_bbox_to_anchor() is not None
        plt.close(fig)

    def test_many_solver_legend_keeps_one_column_until_twenty(self):
        fig, ax = plt.subplots()
        n_solvers = 17
        for i_solver in range(n_solvers):
            ax.plot([0, 1], [i_solver, i_solver + 1], label=f's{i_solver}')
        _place_solver_legend(ax, n_solvers, default_loc='lower right')
        assert _legend_column_count(ax.get_legend()) == 1
        plt.close(fig)

    def test_many_solver_legend_uses_multiple_columns_at_twenty(self):
        fig, ax = plt.subplots()
        n_solvers = 20
        for i_solver in range(n_solvers):
            ax.plot([0, 1], [i_solver, i_solver + 1], label=f's{i_solver}')
        _place_solver_legend(ax, n_solvers, default_loc='lower right')
        assert _legend_column_count(ax.get_legend()) == 2
        plt.close(fig)

    def test_summary_extra_width_only_for_many_solvers(self):
        assert summary_legend_extra_width(10, 6.0) == 0.0
        assert summary_legend_extra_width(11, 6.0) > 0.0
