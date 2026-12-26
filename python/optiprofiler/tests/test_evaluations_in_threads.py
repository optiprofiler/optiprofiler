"""A solver may evaluate its points in several threads: every evaluation is counted and recorded with its own violation."""
import contextlib
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem, benchmark
from optiprofiler import recording
from optiprofiler.recording import EvaluationElsewhereError, recorded_run


def objective(x):
    time.sleep(0.001)  # Another thread runs meanwhile, as with any function that does not hold the interpreter.
    return float(x[0])


def constraint(x):
    time.sleep(0.001)
    return np.array([2.0 * x[0]])


@pytest.fixture
def frequent_switches():
    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    yield
    sys.setswitchinterval(interval)


@pytest.mark.parametrize('names', ['plain', 'noisy', ['permuted', 'truncated']])
def test_each_evaluation_is_recorded_with_its_violation(names):
    featured = FeaturedProblem(Problem(objective, [1.0], cub=constraint), Feature(names), 100, 0)
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(featured.fun, [np.array([float(k)]) for k in range(1, 41)]))
    assert featured.n_eval_fun == 40 and len(featured.maxcv_hist) == 40
    assert sorted(featured.fun_hist) == [float(k) for k in range(1, 41)]
    np.testing.assert_array_equal(featured.maxcv_hist, 2.0 * featured.fun_hist)


@pytest.mark.parametrize('names', ['plain', ['permuted', 'truncated']])
def test_the_budget_holds_for_all_threads_together(names):
    featured = FeaturedProblem(Problem(objective, [1.0], cub=constraint), Feature(names), 10, 0)
    with ThreadPoolExecutor(8) as pool:
        calls = [pool.submit(featured.fun, np.array([float(k)])) for k in range(1, 31)]
    assert featured.n_eval_fun == 10
    assert sum(call.exception() is None for call in calls) == 20


def search_in_threads(fun, x0):
    # More points than the budget of 50 n, in a pool that waits for all of them.
    rng = np.random.default_rng(0)
    best = np.inf, x0
    with ThreadPoolExecutor(8) as pool:
        for _ in range(20):
            points = [x0 + rng.standard_normal(x0.size) for _ in range(8)]
            values = list(pool.map(fun, points))
            best = min(best, (min(values), points[int(np.argmin(values))]), key=lambda pair: pair[0])
    return best[1]


def leaves_threads(fun, x0):
    def go_on():
        with contextlib.suppress(EvaluationElsewhereError, StopIteration, RuntimeError):
            while True:
                fun(0.9 * x0)

    for _ in range(3):
        threading.Thread(target=go_on, daemon=True).start()
    fun(x0 / 2)
    return x0 / 2


def one_step(fun, x0):
    fun(x0 / 2)
    return x0 / 2


@pytest.mark.parametrize('solver', [search_in_threads, leaves_threads])
def test_a_benchmark_with_a_solver_that_uses_threads(solver, frequent_switches, tmp_path, monkeypatch):
    # The benchmark ended with "could not broadcast input array from shape (101,) into shape (100,)"
    # or with histories that were not aligned, and the standard output was replaced for good: a function
    # of S2MPJ redirects it while it is evaluated.
    monkeypatch.chdir(tmp_path)
    before, outputs = sys.stdout, []
    for _ in range(3):
        scores, _, _ = benchmark([solver, one_step], plibs=['s2mpj'], problem_names=['ROSENBR', 'BEALE', 'CUBE'],
                                 max_eval_factor=50, max_tol_order=1, n_jobs=1, score_only=True, silent=True)
        assert np.all(np.isfinite(scores))
        outputs.append(sys.stdout)
    assert all(output is before for output in outputs)


def test_the_functions_are_closed_when_the_solver_returns():
    featured = FeaturedProblem(Problem(objective, [1.0], cub=constraint), Feature('plain'), 1000, 0)
    errors = []

    def go_on():
        try:
            while True:
                featured.fun([1.0])
        except Exception as error:
            errors.append(error)

    with recorded_run(featured):
        threads = [threading.Thread(target=go_on) for _ in range(4)]
        for thread in threads:
            thread.start()
        time.sleep(0.05)
    recorded = featured.n_eval_fun
    for thread in threads:
        thread.join()
    assert featured.n_eval_fun == recorded == len(featured.maxcv_hist) and not np.any(np.isnan(featured.maxcv_hist))
    assert [type(error) for error in errors] == 4 * [EvaluationElsewhereError]


def test_an_evaluation_that_does_not_end_does_not_hold_up_the_benchmark(monkeypatch):
    monkeypatch.setattr(recording, '_LAST_EVALUATION_SECONDS', 0.1)
    go = threading.Event()
    go.set()
    featured = FeaturedProblem(Problem(lambda x: float(go.wait(30)), [1.0]), Feature('plain'), 10, 0)
    go.clear()
    results = []

    def evaluate():
        try:
            results.append(featured.fun([1.0]))
        except EvaluationElsewhereError as error:
            results.append(error)

    thread = threading.Thread(target=evaluate)
    start = time.monotonic()
    with recorded_run(featured):
        thread.start()
        time.sleep(0.05)
    assert time.monotonic() - start < 5.0
    go.set()
    thread.join()
    assert isinstance(results[0], EvaluationElsewhereError) and featured.n_eval_fun == 0


@pytest.mark.skipif(not hasattr(os, 'fork'), reason='the process is forked')
def test_a_forked_process_does_not_wait_for_a_lock_that_it_inherited():
    featured = FeaturedProblem(Problem(objective, [1.0]), Feature('plain'), 10, 0)
    with recorded_run(featured), featured._query_lock:
        child = os.fork()
        if child == 0:
            try:
                featured.fun([1.0])
            except EvaluationElsewhereError:
                os._exit(3)
            os._exit(4)
        assert os.waitpid(child, 0)[1] == 3 << 8
