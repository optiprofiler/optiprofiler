import numpy as np
from cobyqa import minimize as cobyqa_minimize
from optiprofiler import benchmark
from pdfo import pdfo as pdfo_minimize
from scipy.optimize import Bounds, LinearConstraint, NonlinearConstraint


def uobyqa(fun, x0):
    """
    Solve an unconstrained optimization problem using UOBYQA.
    """
    res = pdfo_minimize(fun, x0, method='uobyqa')
    return res.x


def newuoa(fun, x0):
    """
    Solve an unconstrained optimization problem using NEWUOA.
    """
    res = pdfo_minimize(fun, x0, method='newuoa')
    return res.x


def bobyqa(fun, x0, lb, ub):
    """
    Solve a bound-constrained optimization problem using BOBYQA.
    """
    bounds = _build_bounds(lb, ub)
    res = pdfo_minimize(fun, x0, method='bobyqa', bounds=bounds)
    return res.x


def lincoa(fun, x0, lb, ub, a_ub, b_ub, a_eq, b_eq):
    """
    Solve a linearly constrained optimization problem using LINCOA.
    """
    bounds = _build_bounds(lb, ub)
    constraints = _build_linear_constraints(a_ub, b_ub, a_eq, b_eq)
    res = pdfo_minimize(fun, x0, method='lincoa', bounds=bounds, constraints=constraints, options={'eliminate_lin_eq': False})
    return res.x


def cobyla(fun, x0, lb, ub, a_ub, b_ub, a_eq, b_eq, c_ub, c_eq):
    """
    Solve a nonlinearly constrained optimization problem using COBYLA.
    """
    bounds = _build_bounds(lb, ub)
    constraints = _build_linear_constraints(a_ub, b_ub, a_eq, b_eq)
    constraints += _build_nonlinear_constraints(c_ub, c_eq, x0)
    res = pdfo_minimize(fun, x0, method='cobyla', bounds=bounds, constraints=constraints, options={'eliminate_lin_eq': False})
    return res.x


def cobyqa(fun, x0, lb, ub, a_ub, b_ub, a_eq, b_eq, c_ub, c_eq):
    """
    Solve a nonlinearly constrained optimization problem using COBYQA.
    """
    bounds = _build_bounds(lb, ub)
    constraints = _build_linear_constraints(a_ub, b_ub, a_eq, b_eq)
    constraints += _build_nonlinear_constraints(c_ub, c_eq, x0)
    res = cobyqa_minimize(fun, x0, bounds=bounds, constraints=constraints)
    return res.x


def cobyqa_unconstrained(fun, x0):
    """
    Solve an unconstrained optimization problem using COBYQA.
    """
    res = cobyqa_minimize(fun, x0)
    return res.x


def _build_bounds(lb, ub):
    """
    Build the bound constraints.
    """
    return Bounds(lb, ub)


def _build_linear_constraints(a_ub, b_ub, a_eq, b_eq):
    """
    Convert OptiProfiler's linear constraints to SciPy constraint objects.
    """
    constraints = []
    if b_ub.size > 0:
        # OptiProfiler gives a_ub @ x <= b_ub; SciPy represents it with
        # lower bound -inf and upper bound b_ub.
        constraints.append(LinearConstraint(a_ub, -np.inf, b_ub))
    if b_eq.size > 0:
        # Equality constraints use identical lower and upper bounds.
        constraints.append(LinearConstraint(a_eq, b_eq, b_eq))
    return constraints


def _build_nonlinear_constraints(c_ub, c_eq, x0):
    """
    Convert OptiProfiler's nonlinear callbacks to SciPy constraint objects.
    """
    constraints = []
    c_ub_x0 = c_ub(x0)
    if c_ub_x0.size > 0:
        # Convert c_ub(x) <= 0 to SciPy's object-based constraint interface.
        constraints.append(NonlinearConstraint(c_ub, -np.inf, np.zeros_like(c_ub_x0)))
    c_eq_x0 = c_eq(x0)
    if c_eq_x0.size > 0:
        # Convert c_eq(x) = 0 by setting both bounds to zero.
        constraints.append(NonlinearConstraint(c_eq, np.zeros_like(c_eq_x0), np.zeros_like(c_eq_x0)))
    return constraints


if __name__ == '__main__':
    # ROSENBR is unconstrained, so each solver is called as solver(fun, x0).
    benchmark(
        [cobyqa_unconstrained, newuoa],
        solver_names=['COBYQA', 'NEWUOA'],
        problem_names=['ROSENBR'],
        feature_name='permuted',
    )
