"""Legends of long solver names stay inside their panels."""
import matplotlib
import numpy as np
import pytest
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from optiprofiler import benchmark, plotting

LONG_NAMES = ['a_rather_long_solver_name_with_many_parts_number_one', 'another long solver name, with spaces and a comma', 'short']


def drawn_legend(names, figsize=(6.4, 4.8), grid=(1, 1), legend_options=None):
    """The legend of the first panel of a drawn figure, the panel, and the renderer."""
    figure = Figure(figsize=figsize, constrained_layout=True)
    axes = np.atleast_1d(figure.subplots(*grid)).ravel()
    for ax in axes:
        handles = [ax.plot([1, 2, 4], [0.2 * (k + 1), 0.5, 1.0], label=name)[0] for k, name in enumerate(names)]
        legend = plotting._place_solver_legend(ax, len(names), handles=handles, legend_options=legend_options)
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    return axes[0].get_legend(), axes[0], canvas.get_renderer(), legend


def inside(legend, ax, renderer):
    box, panel = legend.get_window_extent(renderer), ax.get_window_extent(renderer)
    return panel.x0 - 1 <= box.x0 and box.x1 <= panel.x1 + 1 and panel.y0 - 1 <= box.y0 and box.y1 <= panel.y1 + 1


@pytest.mark.parametrize('grid, figsize', [((1, 1), (6.4, 4.8)), ((2, 4), (25.6, 9.6)), ((3, 2), (6.4, 7.0))])
def test_legend_of_long_names_stays_inside_the_panel(grid, figsize):
    with matplotlib.rc_context({'text.usetex': False, 'legend.fontsize': 14}):
        legend, ax, renderer, _ = drawn_legend(LONG_NAMES, figsize=figsize, grid=grid)
        assert inside(legend, ax, renderer)
        assert [text.get_text() for text in legend.get_texts()] == LONG_NAMES
        assert max(text.get_fontsize() for text in legend.get_texts()) < 14


def test_legend_of_very_long_names_still_fits():
    names = ['x' * 150, 'y' * 120]
    with matplotlib.rc_context({'text.usetex': False, 'legend.fontsize': 14}):
        legend, ax, renderer, _ = drawn_legend(names)
        assert inside(legend, ax, renderer)
        assert max(text.get_fontsize() for text in legend.get_texts()) < plotting._LEGEND_COMFORTABLE_FONTSIZE


def test_legend_of_ordinary_names_is_unchanged():
    with matplotlib.rc_context({'text.usetex': False, 'legend.fontsize': 14}):
        for names in (['solver_one', 'solver_two'], ['name_%d' % k for k in range(10)]):
            legend, ax, renderer, _ = drawn_legend(names)
            assert {text.get_fontsize() for text in legend.get_texts()} == {14.0}
            assert inside(legend, ax, renderer)


def test_font_size_of_the_user_is_kept():
    with matplotlib.rc_context({'text.usetex': False, 'legend.fontsize': 14}):
        legend, _, _, _ = drawn_legend(LONG_NAMES, legend_options={'fontsize': 12})
        assert {text.get_fontsize() for text in legend.get_texts()} == {12.0}


def test_benchmark_figures_keep_long_names_inside(tmp_path, monkeypatch):
    def stay(fun, x0):
        fun(x0)
        return x0

    def half(fun, x0):
        fun(np.asarray(x0) / 2)
        return np.asarray(x0) / 2

    def zero(fun, x0):
        fun(np.zeros_like(x0))
        return np.zeros_like(x0)

    library = tmp_path / 'legend_library'
    library.mkdir()
    (library / 'legend_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def legend_library_select(options): return ["P", "Q"]\n'
        'def legend_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    checked = []
    original = Figure.savefig

    def savefig(figure, *args, **kwargs):
        result = original(figure, *args, **kwargs)
        # Measure what was saved on a canvas of its own, and give the figure its canvas back.
        saved_canvas = figure.canvas
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        for ax in figure.axes:
            legend = ax.get_legend()
            if legend is not None:
                checked.append(inside(legend, ax, canvas.get_renderer()))
        figure.set_canvas(saved_canvas)
        return result

    monkeypatch.setattr(Figure, 'savefig', savefig)
    benchmark([stay, half, zero], solver_names=LONG_NAMES, plibs=['legend_library'], custom_problem_libs_path=library,
              n_jobs=1, max_tol_order=1, max_eval_factor=2, draw_hist_plots='sequential', silent=True,
              savepath=str(tmp_path), plot_options={'rc': {'text.usetex': False}})
    assert len(checked) >= 4 and all(checked)
