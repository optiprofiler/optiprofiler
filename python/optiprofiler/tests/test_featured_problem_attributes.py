"""The attributes that the documentation of FeaturedProblem lists exist and hold what the constructor received."""
import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem

DOCUMENTED = ('problem', 'feature', 'max_eval', 'seed', 'fun_hist', 'cub_hist', 'ceq_hist', 'maxcv_hist', 'n_eval_fun', 'n_eval_cub',
              'n_eval_ceq', 'fun_init', 'maxcv_init')


def _sum_of_squares(x):
    return float(np.sum(np.asarray(x) ** 2))


def _featured(feature_name):
    problem = Problem(_sum_of_squares, [1.0, 2.0])
    feature = Feature(feature_name)
    return problem, feature, FeaturedProblem(problem, feature, 25, 7)


@pytest.mark.parametrize('feature_name', ['plain', 'noisy', 'permuted'])
def test_constructor_arguments_are_readable(feature_name):
    problem, feature, featured = _featured(feature_name)
    assert featured.problem is problem
    assert featured.feature is feature
    assert featured.max_eval == 25
    assert featured.seed == 7


def test_documented_attributes_exist():
    featured = _featured('plain')[2]
    for name in DOCUMENTED:
        getattr(featured, name)


def test_constructor_arguments_are_read_only():
    featured = _featured('plain')[2]
    for name in ('problem', 'feature', 'max_eval', 'seed'):
        with pytest.raises(AttributeError):
            setattr(featured, name, None)
