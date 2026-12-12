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


LAZY_LIBRARY = '''
import numpy as np
from optiprofiler import Problem

def lazy_library_select(options):
    # A selector that returns every problem, whatever the options ask for.
    return ['QUAD1', 'QUAD2', 'QUAD3', 'BOX2']

def lazy_library_load(name):
    n = int(name[-1])
    if name.startswith('BOX'):
        return Problem(lambda x: float(x @ x), np.ones(n), xl=-2 * np.ones(n), xu=2 * np.ones(n), name=name)
    return Problem(lambda x: float(x @ x), np.ones(n), name=name)
'''


def run_lazy_library(tmp_path, capsys, **options):
    library = tmp_path / 'lazy_library'
    if not library.exists():
        library.mkdir()
        (library / 'lazy_library_tools.py').write_text(LAZY_LIBRARY)
    scores = benchmark([halve, halve], solver_names=['one', 'two'], plibs=['lazy_library'], custom_problem_libs_path=library,
                       n_jobs=1, max_tol_order=1, score_only=True, solver_verbose=0, **options)[0]
    assert scores.shape == (2,)
    return ' '.join(capsys.readouterr().out.split())


def test_problems_outside_the_selection_of_the_call_are_announced(tmp_path, capsys):
    # The selector of a library applies the selection options itself. One that does not gets one
    # warning that names the problems and what they do not satisfy; the problems are still solved.
    text = run_lazy_library(tmp_path, capsys, maxdim=2, ptype='u')
    assert ('[WARNING] 2 of the 4 problems that the problem library "lazy_library" selected do not satisfy the '
            "selection options of this call: QUAD3 (dimension 3 > maxdim = 2); BOX2 (type 'b' is not in ptype = 'u'). "
            'The selector of a problem library has to apply the options ptype, mindim, maxdim, minb, maxb, minlcon, '
            'maxlcon, minnlcon, maxnlcon, mincon and maxcon that it receives; OptiProfiler solves the problems that '
            'the selector returns, so these are in the results.') in text
    text = run_lazy_library(tmp_path, capsys, mindim=3, minb=1, silent=True)
    assert ('4 of the 4 problems that the problem library "lazy_library" selected do not satisfy the selection options '
            'of this call: QUAD1 (dimension 1 < mindim = 3, number of bound constraints 0 < minb = 1); QUAD2 (dimension 2 '
            '< mindim = 3, number of bound constraints 0 < minb = 1); QUAD3 (number of bound constraints 0 < minb = 1); '
            'BOX2 (dimension 2 < mindim = 3).') in text
    # The defaults are not held against a library, and options that every problem satisfies give no warning.
    assert 'do not satisfy' not in run_lazy_library(tmp_path, capsys)
    assert 'do not satisfy' not in run_lazy_library(tmp_path, capsys, mindim=1, maxdim=3, ptype='ub', maxcon=0)
