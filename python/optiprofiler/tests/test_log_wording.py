"""Small points of the wording of the log: a run without an output, and options that are not applied."""
import numpy as np

from optiprofiler import Problem, benchmark


def raise_at_once(fun, x0, *constraints):
    raise RuntimeError('this solver cannot start')


def return_nothing(fun, x0, *constraints):
    fun(x0)


def halve(fun, x0, *constraints):
    fun(x0)
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


def printed_by(capsys, problem, **options):
    benchmark([raise_at_once, return_nothing, halve], problem=problem, solver_names=['raises', 'nothing', 'halves'],
              n_jobs=1, max_tol_order=1, score_only=True, **options)
    return ' '.join(capsys.readouterr().out.split())


def test_a_run_without_an_output_is_logged_as_recorded_at_the_initial_point(capsys):
    # A solver that raises an error or returns nothing has no output: the value of the initial point
    # is recorded for it, and the log says so. A run that never evaluated the objective function has
    # no best value. The same lines as in MATLAB.
    text = printed_by(capsys, Problem(lambda x: float(x @ x), [2.0, 1.0], name='P'))
    assert 'Output result for P with raises (run 1/ 1): none, the initial point is recorded instead: f = 5.0000e+00.' in text
    assert 'Best result for P with raises (run 1/ 1): none, no point was evaluated.' in text
    assert 'Output result for P with nothing (run 1/ 1): none, the initial point is recorded instead: f = 5.0000e+00.' in text
    assert 'Best result for P with nothing (run 1/ 1): f = 5.0000e+00.' in text
    assert 'Output result for P with halves (run 1/ 1): f = 1.2500e+00.' in text
    assert 'Best result for P with halves (run 1/ 1): f = 1.2500e+00.' in text
    # With constraints the violation is given as well.
    text = printed_by(capsys, Problem(lambda x: float(x @ x), [2.0, 1.0], xl=[-3.0, -3.0], xu=[3.0, 3.0], name='B'))
    assert ('Output result for B with raises (run 1/ 1): none, the initial point is recorded instead: '
            'f = 5.0000e+00, maxcv = 0.0000e+00.') in text
    assert 'Best result for B with raises (run 1/ 1): none, no point was evaluated.' in text
    assert 'Output result for B with halves (run 1/ 1): f = 1.2500e+00, maxcv = 0.0000e+00.' in text


def test_selection_options_given_with_a_problem_are_announced_as_not_applied(capsys):
    problem = Problem(lambda x: float(x @ x), [2.0, 1.0], name='P')
    text = printed_by(capsys, problem, plibs=['s2mpj'], maxdim=5, ptype='ub')
    assert ('[WARNING] The solvers are run on the problem given by the option `problem` only, so the following '
            'options, which select problems from libraries, are not applied: plibs, maxdim, ptype.') in text
    # Nothing is announced without such an option, or in a silent run.
    assert 'are not applied' not in printed_by(capsys, problem)
    assert printed_by(capsys, problem, plibs=['s2mpj'], silent=True) == ''
