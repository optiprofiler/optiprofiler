"""What a solver returns instead of a point is named in the warning."""
import numpy as np
import pytest
from scipy.optimize import OptimizeResult

from optiprofiler import Problem, benchmark


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


RETURNED = {
    'result': (lambda x: OptimizeResult(x=x, fun=1.0), 'an object of type OptimizeResult'),
    'pair': (lambda x: (x, 1.0), 'an object of type tuple'),
    'column': (lambda x: x[:, None], 'an array of shape (2, 1)'),
    'longer': (lambda x: np.append(x, 1.0), 'an array of shape (3,)'),
}


@pytest.mark.parametrize('kind', RETURNED)
def test_the_warning_says_what_was_returned(capfd, kind):
    wrap, what = RETURNED[kind]

    def solver(fun, x0):
        return wrap(half(fun, x0))

    benchmark([solver, half], plibs=['custom'], mindim=2, maxdim=2, n_jobs=1, max_eval_factor=5, max_tol_order=1, score_only=True)
    text = ' '.join(capfd.readouterr().out.split())
    assert f'the solver returned {what} instead of its point, a vector of 2 numbers.' in text


@pytest.mark.parametrize('wrap', [list, tuple, np.float32, lambda x: x])
def test_vectors_are_accepted(capfd, wrap):
    def solver(fun, x0):
        return wrap(half(fun, x0))

    scores = benchmark([solver, half], plibs=['custom'], maxdim=2, n_jobs=1, max_eval_factor=5, max_tol_order=1, score_only=True)[0]
    assert scores[0] == pytest.approx(scores[1], rel=1e-3) and 'the solver returned' not in capfd.readouterr().out


def test_a_column_of_one_number_is_still_a_point(capfd):
    def solver(fun, x0):
        return half(fun, x0)[:, None]

    problem = Problem(lambda x: float(x @ x), [1.0])
    scores = benchmark([solver, half], problem=problem, n_jobs=1, max_eval_factor=5, score_only=True)[0]
    assert scores[0] == scores[1] and 'the solver returned' not in capfd.readouterr().out
