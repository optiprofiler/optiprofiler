"""The derivative methods of a featured problem follow the variables the solver works in."""
import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem

DENSE = np.array([[2.0, 0.0, 1.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
SHIFT = np.array([0.5, -0.5, 1.0])
Y = np.array([0.2, -0.3, 0.4])


def smooth(x):
    return float(np.sum(x ** 4) + x[0] * x[1] + np.sin(x[2]))


def smooth_grad(x):
    return 4.0 * x ** 3 + np.array([x[1], x[0], np.cos(x[2])])


def smooth_hess(x):
    H = np.diag(12.0 * x ** 2)
    H[0, 1] = H[1, 0] = 1.0
    H[2, 2] -= np.sin(x[2])
    return H


def smooth_cub(x):
    return np.array([x[0] ** 2 + x[1] * x[2] - 1.0, np.exp(x[0]) - x[2]])


def smooth_jcub(x):
    return np.array([[2.0 * x[0], x[2], x[1]], [np.exp(x[0]), 0.0, -1.0]])


def smooth_hcub(x):
    first = np.zeros((3, 3))
    first[0, 0], first[1, 2], first[2, 1] = 2.0, 1.0, 1.0
    second = np.zeros((3, 3))
    second[0, 0] = np.exp(x[0])
    return [first, second]


def smooth_ceq(x):
    return np.array([x[0] * x[1] * x[2] - 0.5])


def smooth_jceq(x):
    return np.array([[x[1] * x[2], x[0] * x[2], x[0] * x[1]]])


def smooth_hceq(x):
    return [np.array([[0.0, x[2], x[1]], [x[2], 0.0, x[0]], [x[1], x[0], 0.0]])]


def smooth_problem():
    return Problem(smooth, [0.3, -0.4, 0.5], xl=[-2.0, -2.0, -2.0], xu=[2.0, 2.0, 2.0], grad=smooth_grad, hess=smooth_hess,
                   cub=smooth_cub, jcub=smooth_jcub, hcub=smooth_hcub, ceq=smooth_ceq, jceq=smooth_jceq, hceq=smooth_hceq)


def central_differences(function, y, h=1e-5):
    columns = [(np.atleast_1d(function(y + h * e)) - np.atleast_1d(function(y - h * e))) / (2.0 * h) for e in np.eye(y.size)]
    return np.array(columns).T  # one row per output, one column per variable


def dense_with_shift(rng, problem):
    return DENSE.copy(), SHIFT.copy(), np.linalg.inv(DENSE)


VARIABLE_CHANGES = {
    'custom': lambda: Feature('custom', mod_affine=dense_with_shift),
    'linearly_transformed': lambda: Feature('linearly_transformed', rotated=True, condition_factor=4),
    'permuted': lambda: Feature('permuted'),
}


def test_the_gradient_of_a_scaled_problem():
    # f(x) = ||x||**2, A = diag(2, 1), y = (1, 1): the function the solver sees is 4 * y1**2 + y2**2
    # with gradient (8, 2). The inherited method returned grad(y) = (2, 2), the gradient of another
    # function at another point.
    def scaling(rng, problem):
        return np.diag([2.0, 1.0]), np.zeros(2), np.diag([0.5, 1.0])

    problem = Problem(lambda x: float(np.sum(np.asarray(x) ** 2)), [1.0, 1.0], grad=lambda x: 2.0 * np.asarray(x, dtype=float),
                      hess=lambda x: 2.0 * np.eye(2))
    featured = FeaturedProblem(problem, Feature('custom', mod_affine=scaling), 100, 3)
    y = np.array([1.0, 1.0])
    np.testing.assert_array_equal(featured.grad(y), [8.0, 2.0])
    np.testing.assert_array_equal(featured.hess(y), [[8.0, 0.0], [0.0, 2.0]])
    np.testing.assert_allclose(featured.grad(y), central_differences(featured.fun, y)[0], rtol=1e-6)


@pytest.mark.parametrize('name', sorted(VARIABLE_CHANGES))
def test_every_derivative_follows_the_chain_rule(name):
    problem = smooth_problem()
    featured = FeaturedProblem(problem, VARIABLE_CHANGES[name](), 10000, 5)
    A, b = featured.feature.modifier_affine(featured.seed, problem)[:2]
    assert np.count_nonzero(A - np.eye(3)) > 0, 'the change of variables of this seed is the identity'
    x = A @ Y + b
    # Exactly the chain rule of x = A @ y + b ...
    np.testing.assert_allclose(featured.grad(Y), A.T @ smooth_grad(x), rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(featured.hess(Y), A.T @ smooth_hess(x) @ A, rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(featured.jcub(Y), smooth_jcub(x) @ A, rtol=1e-13, atol=1e-13)
    np.testing.assert_allclose(featured.jceq(Y), smooth_jceq(x) @ A, rtol=1e-13, atol=1e-13)
    for returned, original in ((featured.hcub(Y), smooth_hcub(x)), (featured.hceq(Y), smooth_hceq(x))):
        assert len(returned) == len(original)
        for kept, H in zip(returned, original):
            np.testing.assert_allclose(kept, A.T @ H @ A, rtol=1e-13, atol=1e-13)
    # ... which is what the functions the solver evaluates vary by.
    np.testing.assert_allclose(featured.grad(Y), central_differences(featured.fun, Y)[0], rtol=1e-6, atol=1e-7)
    np.testing.assert_allclose(featured.hess(Y), central_differences(featured.grad, Y), rtol=1e-6, atol=1e-6)
    np.testing.assert_allclose(featured.jcub(Y), central_differences(featured.cub, Y), rtol=1e-6, atol=1e-7)
    np.testing.assert_allclose(featured.jceq(Y), central_differences(featured.ceq, Y), rtol=1e-6, atol=1e-7)


@pytest.mark.parametrize('name', sorted(VARIABLE_CHANGES))
def test_derivatives_cost_nothing_and_absent_ones_stay_absent(name):
    featured = FeaturedProblem(smooth_problem(), VARIABLE_CHANGES[name](), 10, 5)
    for method in ('grad', 'hess', 'jcub', 'jceq', 'hcub', 'hceq'):
        getattr(featured, method)(Y)
        with pytest.raises(ValueError, match=f'`x` for method `{method}` in problem must have size 3'):
            getattr(featured, method)([0.1, 0.2])
    assert (featured.n_eval_fun, featured.n_eval_cub, featured.n_eval_ceq) == (0, 0, 0)
    assert featured.fun_hist.size == 0 and featured.maxcv_hist.size == 0
    bare = Problem(smooth, [0.3, -0.4, 0.5], cub=smooth_cub, ceq=smooth_ceq)
    featured = FeaturedProblem(bare, VARIABLE_CHANGES[name](), 10, 5)
    for method in ('grad', 'hess', 'jcub', 'jceq'):
        assert getattr(featured, method)(Y).size == 0 == getattr(bare, method)(Y).size, method
    assert featured.hcub(Y) == [] == bare.hcub(Y) and featured.hceq(Y) == []


@pytest.mark.parametrize('feature', ['plain', 'noisy', 'truncated', 'perturbed_x0', 'random_nan', 'quantized',
                                     'unrelaxable_constraints', 'nonquantifiable_constraints'])
def test_without_a_change_of_variables_the_derivatives_are_those_of_the_problem(feature):
    # These features change values or the initial point, never the variables: the derivative methods
    # describe the callbacks of the problem, as before.
    problem = smooth_problem()
    featured = FeaturedProblem(problem, Feature(feature), 10, 5)
    for method in ('grad', 'hess', 'jcub', 'jceq'):
        np.testing.assert_array_equal(getattr(featured, method)(Y), getattr(problem, method)(Y), err_msg=method)
    for method in ('hcub', 'hceq'):
        for kept, original in zip(getattr(featured, method)(Y), getattr(problem, method)(Y)):
            np.testing.assert_array_equal(kept, original, err_msg=method)
