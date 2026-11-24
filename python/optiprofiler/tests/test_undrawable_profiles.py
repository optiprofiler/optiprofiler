"""A profile branch in which no solver meets the convergence test scores 0, as in MATLAB."""
import numpy as np
import pytest

from optiprofiler import benchmark

HISTORY, OUTPUT = 0, 1


def explores_but_returns_the_start(fun, x0):
    fun(x0)
    fun(0.5 * np.asarray(x0))
    return x0


def explores_less(fun, x0):
    fun(x0)
    fun(0.9 * np.asarray(x0))
    return x0


def crash_before_evaluating(fun, x0):
    raise RuntimeError('crashes before its first evaluation')


@pytest.fixture
def options(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    library = tmp_path / 'undrawable_library'
    library.mkdir()
    (library / 'undrawable_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def undrawable_library_select(options): return ["A", "B"]\n'
        'def undrawable_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "A" else [3., 1.], name=name)\n')
    return dict(plibs=['undrawable_library'], custom_problem_libs_path=library, n_jobs=1, max_eval_factor=2,
                max_tol_order=2, score_only=True, silent=True, solver_verbose=0)


def test_output_profiles_that_no_solver_meets_score_zero(options):
    # Both solvers return the initial point, whose value never meets the output-based test, while the
    # first one meets the history-based test at every tolerance.
    _, profiles, curves = benchmark([explores_but_returns_the_start, explores_less], **options)
    assert np.all(profiles[0, :, HISTORY, :2] > 0)
    # The log-ratio score of such a branch was 1 for each solver.
    np.testing.assert_array_equal(profiles[:, :, OUTPUT, :], 0.0)
    for curve in curves:
        for kind in ('perf', 'data'):
            assert all(c is None for row in curve['out'][kind] for c in row)
            assert all(row[-1] is not None for row in curve['hist'][kind])
        assert curve['out']['log_ratio'] == [None, None]
        assert all(c is not None for c in curve['hist']['log_ratio'])


def test_history_profiles_of_solvers_that_all_crash_score_zero(options):
    # No solver evaluates anything, so no history meets the test at any tolerance. (The initial point,
    # which is recorded as the output of a failed run, is the best point known and meets the
    # output-based test: that branch is drawn.)
    _, profiles, curves = benchmark([crash_before_evaluating, crash_before_evaluating], **options)
    np.testing.assert_array_equal(profiles[:, :, HISTORY, :], 0.0)
    for curve in curves:
        for kind in ('perf', 'data'):
            assert all(c is None for row in curve['hist'][kind] for c in row)
        assert curve['hist']['log_ratio'] == [None, None]


def test_no_figure_is_saved_for_a_branch_without_profiles(options, tmp_path):
    options.update(score_only=False, draw_hist_plots='none', savepath=str(tmp_path / 'saved'))
    benchmark([explores_but_returns_the_start, explores_less], **options)
    experiment = next((tmp_path / 'saved' / 'out').iterdir())
    names = sorted(path.name for path in experiment.rglob('*.pdf'))
    assert any(name.startswith('perf_hist') for name in names)
    # Neither a figure of one tolerance nor the summary of all of them (older Matplotlib would
    # leave a summary PDF without pages).
    assert not [name for name in names if name.startswith(('perf_out', 'data_out', 'log-ratio_out'))]
    assert {'perf_hist.pdf', 'data_hist.pdf', 'log-ratio_hist.pdf'} <= set(names)
