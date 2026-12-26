"""An evaluation asked by a solver costs one call of the objective, and the history records the value it is based on."""
import itertools

import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem


class Counted:
    """A problem whose functions count their calls and never return the same value twice."""

    def __init__(self, fresh=False):
        self.calls = {'fun': 0, 'cub': 0, 'ceq': 0}
        self.fresh = itertools.count() if fresh else None

    def _shift(self):
        return 0.0 if self.fresh is None else 1e-3 * next(self.fresh)

    def fun(self, x):
        self.calls['fun'] += 1
        return float(x @ x) + self._shift()

    def cub(self, x):
        self.calls['cub'] += 1
        return np.array([x[0] - 1.0, x[1] - 2.0])

    def ceq(self, x):
        self.calls['ceq'] += 1
        return np.array([x[0] * x[1] - 0.3])

    def problem(self):
        return Problem(self.fun, [0.7, 1.9], cub=self.cub, ceq=self.ceq)


def shifted(x, rng, problem):
    return problem.fun(x) + 1.0


FEATURES = [('plain', {}), ('perturbed_x0', {}), ('noisy', {}), ('noisy', {'noise_mode': 'deterministic'}), ('truncated', {'significant_digits': 2}),
            ('truncated', {'perturbed_trailing_digits': True}), ('permuted', {}), ('linearly_transformed', {}), ('random_nan', {'nan_rate': 0.5}),
            ('nonquantifiable_constraints', {}), ('unrelaxable_constraints', {}), ('custom', {}), ('quantized', {'ground_truth': True})]


@pytest.mark.parametrize('name, options', FEATURES)
def test_one_call_of_the_objective_for_one_evaluation(name, options):
    counted = Counted()
    if name == 'custom':
        options = {'mod_x0': lambda rng, problem: problem.x0}
    featured = FeaturedProblem(counted.problem(), Feature(name, **options), 100, 3)
    x = featured.x0
    counted.calls.update(fun=0, cub=0, ceq=0)
    for k in range(10):
        featured.fun(x + 0.1 * k)
    assert counted.calls['fun'] == 10
    # The constraints are read once for the solver; the violation that the history records
    # beside the objective needs one more call at each evaluation of the objective.
    before = dict(counted.calls)
    for k in range(10):
        featured.cub(x + 0.1 * k)
        featured.ceq(x + 0.1 * k)
    assert counted.calls['cub'] - before['cub'] == 10
    assert counted.calls['ceq'] - before['ceq'] == 10


@pytest.mark.parametrize('name, options', FEATURES[:3] + FEATURES[4:5] + FEATURES[6:8])
def test_the_history_records_the_value_behind_the_observation(name, options):
    # The objective gives another value at each call: only one of them can be the one that the solver saw.
    featured = FeaturedProblem(Counted(fresh=True).problem(), Feature(name, **options), 100, 3)
    seen = [featured.fun(featured.x0 + 0.1 * k) for k in range(10)]
    if name in ('plain', 'perturbed_x0', 'permuted', 'linearly_transformed'):
        assert seen == list(featured.fun_hist)
    elif name == 'truncated':
        np.testing.assert_allclose(seen, featured.fun_hist, rtol=0.06)


def test_a_modifier_of_the_objective_may_query_the_problem():
    counted = Counted()
    featured = FeaturedProblem(counted.problem(), Feature('custom', mod_fun=shifted), 100, 3)
    counted.calls['fun'] = 0
    assert featured.fun([1.0, 1.0]) == 3.0 and list(featured.fun_hist) == [2.0]
    # One call for the value that is recorded, one asked by the modifier itself.
    assert counted.calls['fun'] == 2


def test_the_mesh_without_ground_truth_reads_the_point_and_its_image():
    counted = Counted()
    featured = FeaturedProblem(counted.problem(), Feature('quantized', mesh_size=0.5, ground_truth=False), 100, 3)
    counted.calls['fun'] = 0
    assert featured.fun([0.9, 0.9]) == 2.0 and featured.fun_hist[0] == pytest.approx(1.62)
    assert counted.calls['fun'] == 2


def test_recorded_constraints_are_not_the_observed_ones():
    featured = FeaturedProblem(Counted().problem(), Feature('nonquantifiable_constraints'), 100, 3)
    np.testing.assert_array_equal(featured.cub([3.0, 1.0]), [1.0, 0.0])
    np.testing.assert_array_equal(featured.cub_hist, [[2.0, -1.0]])
