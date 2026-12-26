"""In a composition too, an evaluation asked by a solver costs one call of the function at each point that is read."""
import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem
from optiprofiler.tests.test_single_evaluation import Counted


COMPOSITIONS = [['permuted', 'noisy'], ['linearly_transformed', 'truncated'], ['noisy', 'random_nan'], ['noisy', 'nonquantifiable_constraints'],
                ['perturbed_x0', 'permuted', 'noisy', 'truncated']]


@pytest.mark.parametrize('names', COMPOSITIONS)
def test_one_call_for_one_evaluation_in_a_composition(names):
    counted = Counted()
    featured = FeaturedProblem(counted.problem(), Feature(names), 100, 3)
    x = featured.x0
    for channel in ('fun', 'cub', 'ceq'):
        counted.calls.update(fun=0, cub=0, ceq=0)
        for k in range(10):
            getattr(featured, channel)(x + 0.1 * k)
        assert counted.calls[channel] == 10


def test_a_composition_records_the_value_behind_the_observation():
    # The composition changes the coordinates only, so the solver sees exactly what is recorded.
    featured = FeaturedProblem(Counted(fresh=True).problem(), Feature(['permuted', 'perturbed_x0']), 100, 3)
    seen = [featured.fun(featured.x0 + 0.1 * k) for k in range(10)]
    assert seen == list(featured.fun_hist)
    # A value is used for one query only: the same point asked again is evaluated again.
    x = featured.x0
    assert featured.fun(x) != featured.fun(x)


def test_a_composition_records_constraints_that_the_features_did_not_change():
    featured = FeaturedProblem(Counted().problem(), Feature(['noisy', 'nonquantifiable_constraints']), 100, 3)
    point = np.array([3.0, 1.0])
    np.testing.assert_array_equal(featured.cub(point), [1.0, 0.0])
    np.testing.assert_array_equal(featured.cub_hist, [[2.0, -1.0]])


def test_a_mesh_in_a_composition_reads_the_point_and_its_image():
    counted = Counted()
    featured = FeaturedProblem(counted.problem(), Feature(['permuted', {'name': 'quantized', 'options': {'mesh_size': 0.5, 'ground_truth': False}}]), 100, 3)
    counted.calls['fun'] = 0
    featured.fun([0.9, 0.9])
    assert featured.fun_hist[0] == pytest.approx(1.62) and counted.calls['fun'] == 2
