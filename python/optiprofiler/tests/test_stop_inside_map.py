"""A solver that evaluates its points with `map` is stopped at two times the budget like any other."""
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem, benchmark


def goes_on(fun, x0):
    for _ in range(1000):
        list(map(fun, [x0 * (1 - 0.1 * k) for k in range(10)]))
    raise AssertionError('the solver was not stopped')


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


def test_map_does_not_swallow_the_stop_for_ever():
    for names in ('plain', ['noisy', 'truncated']):
        featured = FeaturedProblem(Problem(lambda x: float(x @ x), [1.0, 2.0]), Feature(names), 10, 0)
        points = [featured.x0] * 30
        assert len(list(map(featured.fun, points))) == 20
        with pytest.raises(RuntimeError, match='two times the maximum function evaluations'):
            list(map(featured.fun, points))
        assert featured.n_eval_fun == 10


def test_each_function_is_refused_with_the_documented_exception_first():
    featured = FeaturedProblem(Problem(lambda x: float(x @ x), [1.0, 2.0], cub=lambda x: x), Feature('plain'), 1, 0)
    for function in (featured.fun, featured.cub):
        for _ in range(2):
            function(featured.x0)
        with pytest.raises(StopIteration):
            function(featured.x0)


def test_the_run_is_reported_as_stopped(tmp_path):
    benchmark([goes_on, half], plibs=['custom'], n_jobs=1, max_eval_factor=5, max_tol_order=1, draw_hist_plots='none', silent=True, savepath=str(tmp_path))
    report, = tmp_path.glob('out/*/test_log/report.txt')
    text = report.read_text(encoding='utf-8')
    stopped = text[text.index('## Solver runs stopped by OptiProfiler'):]
    assert 'goes_on' in stopped
    failed = text[text.index('## Solver runs that terminated abnormally'):text.index('## Solver runs stopped by OptiProfiler')]
    assert 'goes_on' not in failed
