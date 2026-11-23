"""Invalid values of max_tol_order, max_eval_factor and score_fun are rejected with a clear error."""
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


@pytest.fixture
def options(tmp_path):
    library = tmp_path / 'valid_library'
    library.mkdir()
    (library / 'valid_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def valid_library_select(options): return ["P"]\n'
        'def valid_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
    return dict(plibs=['valid_library'], custom_problem_libs_path=library, n_jobs=1, score_only=True, silent=True)


def test_max_tol_order_must_be_positive(options):
    with pytest.raises(ValueError, match='positive integer not larger than 16'):
        benchmark([stay, zero], max_tol_order=0, **options)


@pytest.mark.parametrize('factor', [np.inf, np.nan])
def test_max_eval_factor_must_be_finite(options, factor):
    with pytest.raises(ValueError, match='positive and finite'):
        benchmark([stay, zero], max_tol_order=1, max_eval_factor=factor, **options)


def test_score_fun_must_return_one_score_per_solver(options):
    with pytest.raises(ValueError, match='one score per solver'):
        benchmark([stay, zero], max_tol_order=1, score_fun=lambda scores: np.ones(5), **options)
    with pytest.raises(TypeError, match='real numeric scores'):
        benchmark([stay, zero], max_tol_order=1, score_fun=lambda scores: ['a', 'b'], **options)
    # A column with one entry per solver is a valid answer.
    scores = benchmark([stay, zero], max_tol_order=1, score_fun=lambda scores: np.mean(scores[:, :, 0, 0], axis=1, keepdims=True), **options)[0]
    assert np.shape(scores) == (2,)
