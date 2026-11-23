"""The attributes that the docstring of FeaturedProblem lists exist and hold what the constructor received."""
import pickle

import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem

DOCUMENTED = ('problem', 'feature', 'max_eval', 'seed', 'fun_hist', 'cub_hist', 'ceq_hist', 'maxcv_hist', 'n_eval_fun', 'n_eval_cub',
              'n_eval_ceq', 'fun_init', 'maxcv_init', 'reference')


def _sum_of_squares(x):
    return float(np.sum(np.asarray(x) ** 2))


def _featured(feature_name):
    problem = Problem(_sum_of_squares, [1.0, 2.0])
    feature = Feature(feature_name)
    return problem, feature, FeaturedProblem(problem, feature, 25, 7)


@pytest.mark.parametrize('feature_name', ['plain', 'noisy', 'permuted', 'noisy+truncated'])
def test_constructor_arguments_are_readable(feature_name):
    problem, feature, featured = _featured(feature_name)
    assert featured.problem is problem
    assert featured.feature is feature
    assert featured.max_eval == 25
    assert featured.seed == 7


@pytest.mark.parametrize('feature_name', ['plain', 'noisy+truncated'])
def test_documented_attributes_exist(feature_name):
    featured = _featured(feature_name)[2]
    for name in DOCUMENTED:
        getattr(featured, name)


@pytest.mark.parametrize('feature_name', ['plain', 'noisy+truncated'])
def test_constructor_arguments_are_read_only(feature_name):
    featured = _featured(feature_name)[2]
    for name in ('problem', 'feature', 'max_eval', 'seed'):
        with pytest.raises(AttributeError):
            setattr(featured, name, None)


@pytest.mark.parametrize('feature_name', ['plain', 'noisy+truncated'])
def test_constructor_arguments_survive_pickling(feature_name):
    featured = _featured(feature_name)[2]
    copy = pickle.loads(pickle.dumps(featured))
    assert copy.max_eval == 25
    assert copy.seed == 7
    assert copy.feature.name == featured.feature.name
    assert copy.problem.fun(np.array([3.0, 4.0])) == 25.0
