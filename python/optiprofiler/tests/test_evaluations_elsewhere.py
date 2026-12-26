"""Evaluations in other processes, or through a copy, cannot be recorded: they are refused, and the run counts as failed."""
import copy
import multiprocessing
import pickle
import sys

import numpy as np
import pytest
import scipy
from scipy.optimize import minimize

from optiprofiler import Feature, FeaturedProblem, Problem, benchmark
from optiprofiler.recording import EvaluationElsewhereError, is_refused_evaluation, recorded_run

on_linux = pytest.mark.skipif(sys.platform != 'linux', reason='the solver forks its processes')
LIBRARY = """
from optiprofiler import Problem
class Distance:
    def __init__(self, k): self.k = k
    def __call__(self, x): return float(((x - self.k) ** 2).sum())
def grid_select(options): return ['P1', 'P2']
def grid_load(name): return Problem(Distance(int(name[1:])), [0.0, 0.0], name=name)
"""
shared = {}


def points(x0):
    return [x0 + np.array([i, j]) / 2.0 for i in range(6) for j in range(6)]


def call_shared(point):
    return shared['fun'](point)


def call_shared_and_catch(point):
    try:
        return shared['fun'](point)
    except Exception:
        return np.inf


def best(x0, values):
    return points(x0)[int(np.argmin(values))]


def serial(fun, x0):
    return best(x0, [fun(point) for point in points(x0)])


def pooled(fun, x0):
    # The function is pickled and works on a copy.
    with multiprocessing.get_context('fork').Pool(2) as pool:
        return best(x0, pool.map(fun, points(x0)))


def forked(fun, x0):
    # The function reaches the processes without being pickled.
    shared['fun'] = fun
    with multiprocessing.get_context('fork').Pool(2) as pool:
        return best(x0, pool.map(call_shared, points(x0)))


def copied(fun, x0):
    other = copy.deepcopy(fun)
    return best(x0, [other(point) for point in points(x0)])


def catches(fun, x0):
    shared['fun'] = fun
    with multiprocessing.get_context('fork').Pool(2) as pool:
        return best(x0, pool.map(call_shared_and_catch, points(x0)))


def bfgs(fun, x0):
    return minimize(fun, x0, method='BFGS').x


def bfgs_workers(fun, x0):
    # SciPy evaluates the finite differences in processes, and all other points in this one.
    return minimize(fun, x0, method='BFGS', options={'workers': 2}).x


@pytest.fixture
def options(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'grid').mkdir()
    (tmp_path / 'grid' / 'grid_tools.py').write_text(LIBRARY, encoding='utf-8')
    return dict(plibs=['grid'], custom_problem_libs_path=str(tmp_path), max_eval_factor=50, max_tol_order=2, n_jobs=1,
                draw_hist_plots='none', normalized_scores=False)


def printed(capfd):
    return ' '.join(capfd.readouterr().out.replace('[WARNING]', '').split())


@pytest.mark.parametrize('solver', [pytest.param(pooled, marks=on_linux), pytest.param(forked, marks=on_linux), copied])
def test_a_run_that_evaluates_elsewhere_fails(options, capfd, tmp_path, solver):
    scores, profile_scores, _ = benchmark([solver, serial], **options)
    text = printed(capfd)
    assert np.all(profile_scores[0] == 0.0) and np.all(profile_scores[1, :2] > 0.0)
    assert f'2 of the 4 solver runs on the problems of "grid" called the functions of a problem in another process, or through a copy of them ({solver.__name__})' in text
    assert 'An error occurred while solving P1 with ' + solver.__name__ in text
    report, = tmp_path.glob('out/*/test_log/report.txt')
    failed = report.read_text(encoding='utf-8').split('## Solver runs that terminated abnormally')[1].split('\n## ')[0]
    assert solver.__name__ in failed and 'serial' not in failed


@pytest.mark.skipif(tuple(int(part) for part in scipy.__version__.split('.')[:2]) < (1, 16), reason='SciPy 1.16 introduced the option workers')
def test_a_solver_that_evaluates_partly_elsewhere_fails(options, capfd):
    # Only a part of the evaluations was missing, so that the history-based scores were too good as well. The
    # processes of SciPy cannot import the module of the library.
    _, profile_scores, _ = benchmark([bfgs_workers, bfgs], **options)
    assert np.all(profile_scores[0] == 0.0) and np.all(profile_scores[1, :2] > 0.0)
    assert '(bfgs_workers)' in printed(capfd)


@on_linux
def test_a_solver_that_catches_has_learned_nothing(options, capfd):
    _, profile_scores, _ = benchmark([catches, serial], silent=True, **options)
    assert np.all(profile_scores[0] == 0.0)
    text = printed(capfd)
    assert '2 of the 4 solver runs' in text and 'no evaluation of the objective function was recorded (catches)' in text


@on_linux
def test_the_warning_is_given_once_and_also_with_silent(options, capfd):
    benchmark([forked, serial], silent=True, run_plain=True, feature_name='noisy', n_runs=2, **options)
    text = printed(capfd)
    assert text.count('called the functions of a problem in another process') == 1
    assert '4 of the 8 solver runs' in text


@on_linux
def test_in_the_workers_of_a_parallel_benchmark(options, capfd):
    _, profile_scores, _ = benchmark([forked, serial], **{**options, 'n_jobs': 2})
    assert np.all(profile_scores[0] == 0.0)
    assert '2 of the 4 solver runs' in printed(capfd)


@on_linux
def test_a_problem_given_by_the_caller(options, capfd):
    problem = Problem(lambda x: float(np.sum((x - 2.0) ** 2)), [1.0, 1.0], name='NEAR')
    scores, _, _ = benchmark([forked, serial], problem=problem, max_eval_factor=50, silent=True)
    assert scores[0] == 0.0 < scores[1]
    assert '1 of the 2 solver runs on the problem "NEAR" called the functions of a problem in another process' in printed(capfd)


@pytest.mark.parametrize('method', multiprocessing.get_all_start_methods())
def test_the_error_comes_back_from_every_kind_of_process(method):
    featured = FeaturedProblem(Problem(np.sum, [1.0, 2.0]), Feature('plain'), 10, 0)
    with recorded_run(featured), multiprocessing.get_context(method).Pool(1) as pool:
        with pytest.raises(EvaluationElsewhereError, match='n_jobs'):
            pool.apply(featured.fun, ([3.0, 4.0],))
        assert featured.fun([3.0, 4.0]) == 7.0
    assert featured.n_eval_fun == 1


@pytest.mark.parametrize('names', ['plain', ['permuted', 'noisy']])
def test_the_functions_answer_only_during_the_run(names):
    # The functions cannot be pickled, as those of S2MPJ.
    featured = FeaturedProblem(Problem(lambda x: x[0], [1.0, 2.0], cub=lambda x: x, ceq=lambda x: x), Feature(names), 10, 0)
    with recorded_run(featured):
        others = copy.copy(featured), copy.deepcopy(featured), pickle.loads(pickle.dumps(featured))
        for channel in ('fun', 'cub', 'ceq'):
            getattr(featured, channel)([3.0, 4.0])
            for other in others:
                with pytest.raises(EvaluationElsewhereError, match='copy'):
                    getattr(other, channel)([3.0, 4.0])
    for channel in ('fun', 'cub', 'ceq'):
        with pytest.raises(EvaluationElsewhereError, match='has returned'):
            getattr(featured, channel)([3.0, 4.0])
    assert featured.n_eval_fun == 1


def test_two_runs_have_different_pickles():
    # A solver may cache values under a hash of its function, which is made from a pickle.
    featured = FeaturedProblem(Problem(np.sum, [1.0, 2.0]), Feature('plain'), 10, 0)
    pickles = []
    for _ in range(2):
        with recorded_run(featured):
            pickles.append(pickle.dumps(featured.fun))
    assert pickles[0] != pickles[1]


def test_a_featured_problem_of_the_user_can_be_copied():
    featured = FeaturedProblem(Problem(np.sum, [1.0, 2.0]), Feature('plain'), 10, 0)
    for other in (copy.copy(featured), copy.deepcopy(featured), pickle.loads(pickle.dumps(featured))):
        assert other.fun([3.0, 4.0]) == 7.0


def test_the_cause_of_an_error_is_found():
    try:
        try:
            raise EvaluationElsewhereError('refused')
        except EvaluationElsewhereError as error:
            raise ValueError('the solver failed') from error
    except ValueError as error:
        assert is_refused_evaluation(error)
    assert not is_refused_evaluation(ValueError('the solver failed'))
