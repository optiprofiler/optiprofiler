"""The report lists the runs stopped at two times the budget apart from the failures of a solver."""
import h5py
import numpy as np
import pytest

from optiprofiler import benchmark

ABNORMAL = '## Solver runs that terminated abnormally'
STOPPED = '## Solver runs stopped by OptiProfiler at two times the maximum number of evaluations'
FALLBACK = '## Solver runs using the initial point as output fallback'
NOT_RECORDED = 'The loaded experiment does not record these runs apart'


def never_stops(fun, x0):
    point = np.asarray(x0, dtype=float)
    while True:
        point = 0.9 * point
        fun(point)


def breaks(fun, x0):
    fun(x0)
    raise RuntimeError('the solver broke down')


def handles_the_stop(fun, x0):
    point = np.asarray(x0, dtype=float)
    try:
        while True:
            point = 0.9 * point
            fun(point)
    except StopIteration:
        return point


def halves(fun, x0):
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'limit_library'
    path.mkdir()
    (path / 'limit_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def limit_library_select(options): return ["P", "Q"]\n'
        'def limit_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def sections(experiment):
    """The solvers named in each section of the report that lists runs."""
    text = (experiment / 'test_log' / 'report.txt').read_text()
    listed = {}
    for block in text.split('\n## ')[1:]:
        title, _, body = block.partition('\n')
        listed['## ' + title.split(' (')[0]] = (
            sorted({line.split()[2] for line in body.splitlines() if line.startswith('solver = ')}), body)
    return listed


def test_report_separates_stopped_runs_from_failed_solvers(tmp_path, monkeypatch, library):
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', silent=True, plot_options={'rc': {'text.usetex': False}})
    solver_scores, profile_scores, _ = benchmark(
        [never_stops, breaks, handles_the_stop, halves], plibs=['limit_library'], custom_problem_libs_path=library,
        max_eval_factor=3, savepath=str(tmp_path), benchmark_id='saved', **options)
    experiment, = (path for path in (tmp_path / 'saved').iterdir() if path.is_dir())
    listed = sections(experiment)
    assert listed[ABNORMAL][0] == ['breaks']
    assert listed[STOPPED][0] == ['never_stops']
    assert 'P' in listed[STOPPED][1] and 'Q' in listed[STOPPED][1]
    # Both kinds of run have no output; a solver that handles the stop and returns a point has one.
    assert listed[FALLBACK][0] == ['breaks', 'never_stops']
    with h5py.File(experiment / 'test_log' / 'data_for_loading.h5', 'r') as file:
        stops = file['plib_0']['solver_evaluation_limit_stops'][...]
        abnormal = file['plib_0']['solver_abnormal_terminations'][...]
    np.testing.assert_array_equal(stops[:, :, 0], [[True, False, False, False]] * 2)
    np.testing.assert_array_equal(abnormal[:, :, 0], [[True, True, False, False]] * 2)

    # A load reports the same, and the scores do not depend on the new record.
    monkeypatch.chdir(tmp_path)
    loaded = benchmark(load='latest', benchmark_id='saved', savepath=str(tmp_path / 'loaded'), **options)
    np.testing.assert_array_equal(loaded[0], solver_scores)
    reloaded, = (path for path in (tmp_path / 'loaded' / 'saved').iterdir() if path.is_dir())
    assert {title: names for title, (names, _) in sections(reloaded).items()} == {
        title: names for title, (names, _) in listed.items()}

    # An experiment saved before the stops were recorded apart lists them with the failures, and says so.
    with h5py.File(experiment / 'test_log' / 'data_for_loading.h5', 'r+') as file:
        del file['plib_0']['solver_evaluation_limit_stops']
    older = benchmark(load='latest', benchmark_id='saved', savepath=str(tmp_path / 'older'), **options)
    np.testing.assert_array_equal(older[0], solver_scores)
    reloaded, = (path for path in (tmp_path / 'older' / 'saved').iterdir() if path.is_dir())
    listed = sections(reloaded)
    assert listed[ABNORMAL][0] == ['breaks', 'never_stops']
    assert listed[STOPPED][0] == [] and NOT_RECORDED in listed[STOPPED][1]


def test_report_has_an_empty_section_without_stopped_runs(tmp_path, library):
    benchmark([halves, breaks], plibs=['limit_library'], custom_problem_libs_path=library, max_eval_factor=3, n_jobs=1,
              max_tol_order=1, draw_hist_plots='none', silent=True, savepath=str(tmp_path), benchmark_id='saved',
              plot_options={'rc': {'text.usetex': False}})
    experiment, = (path for path in (tmp_path / 'saved').iterdir() if path.is_dir())
    listed = sections(experiment)
    assert listed[ABNORMAL][0] == ['breaks']
    assert listed[STOPPED][0] == [] and 'This part is empty.' in listed[STOPPED][1]


def test_a_run_ended_at_twice_the_budget_is_not_announced_as_an_error(tmp_path, capsys, library):
    # P has two variables and Q three: with max_eval_factor=3 the budgets are 6 and 9 evaluations.
    benchmark([never_stops, breaks, handles_the_stop, halves], plibs=['limit_library'], custom_problem_libs_path=library,
              max_eval_factor=3, n_jobs=1, max_tol_order=1, score_only=True, savepath=str(tmp_path))
    printed = ' '.join(capsys.readouterr().out.split())
    # Each such run is a line of information that says what happened ...
    assert ('[INFO ] never_stops did not stop within the budget on P (run 1/1): OptiProfiler ended the run after 12 '
            'evaluations, two times the budget of 6.') in printed
    assert 'never_stops did not stop within the budget on Q (run 1/1): OptiProfiler ended the run after 18 evaluations' in printed
    assert 'An error occurred while solving P with never_stops' not in printed
    # ... and the library gets one warning that says what it means and what to do.
    assert printed.count('solver runs on the problems of "limit_library" did not stop within the budget') == 1
    assert ('[WARNING] 2 of the 8 solver runs on the problems of "limit_library" did not stop within the budget of '
            'max_eval_factor * n = 3 * n evaluations and were ended by OptiProfiler at two times the budget.') in printed
    assert 'such a run has no output, so it never passes the output-based test' in printed
    # A solver that fails by itself is still reported as an error, and a solver that handles the stop is not concerned.
    assert 'An error occurred while solving P with breaks (run 1/1): the solver broke down' in printed
    assert 'handles_the_stop did not stop' not in printed


def test_no_warning_about_the_budget_without_a_run_ended_by_it(tmp_path, capsys, library):
    benchmark([halves, breaks], plibs=['limit_library'], custom_problem_libs_path=library, max_eval_factor=3, n_jobs=1,
              max_tol_order=1, score_only=True, savepath=str(tmp_path))
    assert 'did not stop within the budget' not in capsys.readouterr().out
