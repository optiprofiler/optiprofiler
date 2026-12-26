"""The scaling of the linearly_transformed feature on a problem of one variable, the same in Python and MATLAB."""
import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem

# The same table as in MATLAB: TestOneDimensionalScaling.m. The factor is 2**sqrt(condition_factor / 8).
FACTORS = {0.0: 1.0, 2.0: 1.4142135623730951, 8.0: 2.0, 50.0: 5.656854249492381, 72.0: 8.0}


def objective(x):
    return float((x[0] - 1.0) ** 2)


@pytest.mark.parametrize('condition_factor', FACTORS)
def test_the_variable_is_multiplied_by_the_largest_factor(condition_factor):
    factor = FACTORS[condition_factor]
    problem = Problem(objective, [3.0], xl=[-1.0], xu=[5.0], aub=[[2.0]], bub=[7.0])
    featured = FeaturedProblem(problem, Feature('linearly_transformed', rotated=False, condition_factor=condition_factor), 10, 0)
    np.testing.assert_allclose(featured.x0, [3.0 / factor], rtol=1e-15)
    np.testing.assert_allclose(np.concatenate([featured.xl, featured.xu]), [-1.0 / factor, 5.0 / factor], rtol=1e-15)
    np.testing.assert_allclose(featured.aub, [[2.0 * factor]], rtol=1e-15)
    np.testing.assert_allclose(featured.fun([4.0]), (4.0 * factor - 1.0) ** 2, rtol=1e-14)


def test_the_rotation_of_one_variable_is_a_random_sign():
    feature = Feature('linearly_transformed', condition_factor=8.0)
    starts = [FeaturedProblem(Problem(objective, [3.0]), feature, 10, seed).x0[0] for seed in range(10)]
    assert set(np.round(starts, 12)) == {-1.5, 1.5}


def test_more_variables_are_scaled_as_before():
    featured = FeaturedProblem(Problem(lambda x: float(x @ x), [1.0, 1.0, 1.0]), Feature('linearly_transformed', rotated=False, condition_factor=2.0), 10, 0)
    scale = 1 / featured.x0
    np.testing.assert_allclose(scale, 2.0 ** np.array([-np.sqrt(3) / 2, 0.0, np.sqrt(3) / 2]))
