"""Unusual values of the options are rejected by the option checks, before any solver runs."""
import os

import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem, benchmark
from optiprofiler import plot_options as plot_options_module
from optiprofiler import profiles
from optiprofiler.profile_utils import check_validity_problem_options, check_validity_profile_options
from optiprofiler.scoring import _reject_negative_weights

CALLS = []


def stay(fun, x0):
    CALLS.append('stay')
    fun(x0)
    return x0


def zero(fun, x0):
    CALLS.append('zero')
    point = np.zeros_like(x0)
    fun(point)
    return point


def run(tmp_path, **options):
    problem = Problem(lambda x: float(x @ x), [2.0, 1.0], name='P')
    base = dict(problem=problem, n_jobs=1, max_tol_order=1, max_eval_factor=2, score_only=True, silent=True,
                savepath=str(tmp_path / 'out'))
    base.update(options)
    del CALLS[:]
    return benchmark([stay, zero], **base)


def run_library(tmp_path, **options):
    """The same run on a library of one problem: profiles are built and the score functions are applied."""
    library = tmp_path / 'checks_library'
    if not library.exists():
        library.mkdir()
        (library / 'checks_library_tools.py').write_text(
            'from optiprofiler import Problem\n'
            'def checks_library_select(options): return ["P"]\n'
            'def checks_library_load(name):\n'
            '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
    return run(tmp_path, problem=None, plibs=['checks_library'], custom_problem_libs_path=library, **options)


INTEGER_PROFILE_OPTIONS = ['n_jobs', 'seed', 'max_tol_order', 'solver_verbose']
INTEGER_PROBLEM_OPTIONS = ['mindim', 'maxdim', 'minb', 'maxb', 'minlcon', 'maxlcon', 'minnlcon', 'maxnlcon', 'mincon', 'maxcon']


@pytest.mark.parametrize('name', INTEGER_PROFILE_OPTIONS)
@pytest.mark.parametrize('value', [True, False, np.True_])
def test_a_boolean_is_not_an_integer_profile_option(name, value):
    with pytest.raises(TypeError, match=name):
        check_validity_profile_options([stay, zero], {name: value})


@pytest.mark.parametrize('name', INTEGER_PROBLEM_OPTIONS)
@pytest.mark.parametrize('value', [True, False, np.True_])
def test_a_boolean_is_not_an_integer_problem_option(name, value):
    with pytest.raises(TypeError, match=f'{name} must be an integer.*not a boolean'):
        check_validity_problem_options({name: value})


def test_integer_options_keep_accepting_integers_in_other_types():
    options = check_validity_profile_options([stay, zero], dict(n_jobs=np.int64(2), seed=3.0, max_tol_order=np.float64(4.0),
                                                              solver_verbose=np.int32(2)))
    assert [options[name] for name in INTEGER_PROFILE_OPTIONS] == [2, 3, 4, 2]
    assert all(type(options[name]) is int for name in INTEGER_PROFILE_OPTIONS)
    options = check_validity_problem_options(dict(mindim=np.int64(2), maxdim=np.inf, minb=1.0, maxb=np.float64(5.0)))
    assert (options['mindim'], options['maxdim'], options['minb'], options['maxb']) == (2, np.inf, 1, 5)
    with pytest.raises(ValueError, match='mindim cannot be larger than option maxdim'):
        check_validity_problem_options(dict(mindim=3, maxdim=2))
    with pytest.raises(ValueError, match='maxdim must be at least 1 or positive np.inf'):
        check_validity_problem_options(dict(maxdim=0))
    with pytest.raises(TypeError, match='maxb must be an integer or positive np.inf'):
        check_validity_problem_options(dict(maxb=-np.inf))


def test_a_boolean_max_tol_order_is_rejected_before_any_solver_runs(tmp_path):
    with pytest.raises(TypeError, match='max_tol_order must be an integer, not a boolean'):
        run(tmp_path, max_tol_order=True)
    assert not CALLS
    assert not (tmp_path / 'out').exists()


def test_solvers_to_load_takes_no_booleans():
    with pytest.raises(TypeError, match='solvers_to_load must be integers'):
        check_validity_profile_options(None, dict(load='latest', solvers_to_load=[True, 0]))


def test_max_eval_factor_takes_any_finite_positive_real_number():
    for value, expected in ((np.int64(20), 20), (np.float32(2.5), 2.5), (3, 3), (0.5, 0.5)):
        options = check_validity_profile_options([stay, zero], dict(max_eval_factor=value))
        assert options['max_eval_factor'] == expected
        assert type(options['max_eval_factor']) in (int, float)
    for value in (True, np.False_, 'x', None, [1]):
        with pytest.raises(TypeError, match='max_eval_factor must be a float or an integer'):
            check_validity_profile_options([stay, zero], dict(max_eval_factor=value))
    for value in (0, -1.0, np.nan, np.inf, -np.inf, 10 ** 400):
        with pytest.raises(ValueError, match='max_eval_factor must be finite and positive'):
            check_validity_profile_options([stay, zero], dict(max_eval_factor=value))


def test_line_widths_are_finite_positive_numbers():
    options = check_validity_profile_options([stay, zero], dict(line_widths=[1, np.float32(2.5)]))
    assert options['line_widths'] == [1, np.float32(2.5)]
    for value in (True, 'thick', None):
        with pytest.raises(TypeError, match='line_widths must be floats or integers'):
            check_validity_profile_options([stay, zero], dict(line_widths=[value]))
    for value in (np.nan, np.inf, 0, -1.0):
        with pytest.raises(ValueError, match='line_widths must be positive and finite'):
            check_validity_profile_options([stay, zero], dict(line_widths=[1.5, value]))


def test_benchmark_id_is_a_folder_name_of_at_most_255_characters():
    with pytest.raises(ValueError, match='cannot have more than 255 characters .it has 256.'):
        check_validity_profile_options([stay, zero], dict(benchmark_id='b' * 256))
    # "." stays what it was: the results go into `savepath` itself.
    for value in ('a.b-c_1', '.'):
        assert check_validity_profile_options([stay, zero], dict(benchmark_id=value))['benchmark_id'] == value
    assert len(check_validity_profile_options([stay, zero], dict(benchmark_id='b' * 255))['benchmark_id']) == 255


def test_savepath_is_checked_but_not_created_by_the_option_check(tmp_path):
    new = tmp_path / 'new' / 'deeper'
    assert check_validity_profile_options([stay, zero], dict(savepath=str(new)))['savepath'] == str(new.resolve())
    assert not (tmp_path / 'new').exists()
    # A call that a later check rejects leaves nothing behind.
    with pytest.raises(ValueError, match='errorbar_type'):
        run(tmp_path, savepath=str(new), errorbar_type='x')
    assert not (tmp_path / 'new').exists()
    a_file = tmp_path / 'file.txt'
    a_file.write_text('x')
    with pytest.raises(ValueError, match='savepath is not a folder'):
        check_validity_profile_options([stay, zero], dict(savepath=str(a_file)))
    with pytest.raises(ValueError, match='savepath cannot be created, because .*file.txt is not a folder'):
        check_validity_profile_options([stay, zero], dict(savepath=str(a_file / 'below')))
    if os.name != 'nt':
        # The home folder of a user who does not exist cannot be found (Windows derives a path for it).
        with pytest.raises(ValueError, match='savepath is not a valid path'):
            check_validity_profile_options([stay, zero], dict(savepath='~no_such_user_of_optiprofiler/x'))


def test_a_run_creates_the_savepath_it_needs(tmp_path):
    new = tmp_path / 'new' / 'deeper'
    run(tmp_path, savepath=str(new), score_only=False, draw_hist_plots='none', plot_options={'rc': {'text.usetex': False}})
    assert [path.name for path in new.iterdir()] == ['out']


def test_solvers_to_load_needs_a_load():
    for options in (dict(solvers_to_load=[0, 1]), dict(load=None, solvers_to_load=[0, 1])):
        with pytest.raises(ValueError, match='solvers_to_load cannot be used if option load is not set or is None'):
            check_validity_profile_options([stay, zero], options)


@pytest.mark.parametrize('load', [None, ''])
def test_a_load_that_is_not_one_needs_solvers(load, tmp_path):
    with pytest.raises(ValueError, match="Either solvers or the 'load' option must be given"):
        benchmark(None, load=load, savepath=str(tmp_path))
    with pytest.raises(ValueError, match="Either solvers or the 'load' option must be given"):
        benchmark(load=load, savepath=str(tmp_path))


def test_the_problem_argument_is_a_problem_or_none(tmp_path):
    for value in ('ROSENBR', 3, lambda x: 0.0, [Problem(lambda x: float(x @ x), [1.0])]):
        with pytest.raises(TypeError, match='`problem` must be an instance of the class Problem'):
            run(tmp_path, problem=value)
        assert not CALLS
    assert not (tmp_path / 'out').exists()
    # `problem=None` means that no problem is given: the libraries are used, as without the option.
    scores = run_library(tmp_path)[0]
    assert scores.shape == (2,)
    assert CALLS == ['stay', 'zero']


def test_a_problem_library_is_listed_once():
    with pytest.raises(ValueError, match=r"plibs must list each problem library once, but 's2mpj' is given more than once"):
        check_validity_problem_options(dict(plibs=['s2mpj', 's2mpj']), require_available=False)
    assert check_validity_problem_options(dict(plibs=['s2mpj']), require_available=False)['plibs'] == ['s2mpj']


def test_the_folder_of_custom_libraries_is_a_path_for_the_listing_too(tmp_path):
    from optiprofiler import list_problem_libraries
    for value in (3, True, ['a'], b'x'):
        with pytest.raises(TypeError, match='custom_problem_libs_path must be a string or a path, not '):
            list_problem_libraries(value)
    assert list_problem_libraries(tmp_path) == list_problem_libraries(str(tmp_path)) == list_problem_libraries()


def test_a_solver_name_has_a_visible_character():
    for names in (['', 'b'], ['a', '   '], ['\t', 'b']):
        with pytest.raises(ValueError, match='solver_names must give each solver a name that is not empty'):
            check_validity_profile_options([stay, zero], dict(solver_names=names))
    assert check_validity_profile_options([stay, zero], dict(solver_names=[' a', 'b ']))['solver_names'] == [' a', 'b ']


def test_histories_that_cannot_fit_in_memory_are_refused_before_solving(tmp_path, monkeypatch):
    # 2e15 evaluations of two solvers: histories far larger than any memory.
    with pytest.raises(ValueError, match='do not fit in memory.*max_eval_factor = 1e\\+15.*problem P .dimension 2.*Reduce') as caught:
        run(tmp_path, max_eval_factor=1e15)
    assert 'GiB of memory of this machine' in str(caught.value)
    assert not CALLS
    with pytest.raises(ValueError, match='do not fit in memory.*4 evaluations.*2 solvers and 1180591620717411303424 run'):
        run(tmp_path, n_runs=2 ** 70)
    assert not CALLS
    # Where the memory of the machine is not known, what no array can hold is refused all the same.
    monkeypatch.setattr(profiles, '_physical_memory', lambda: None)
    with pytest.raises(ValueError, match='do not fit in memory.*more than what an array can hold'):
        run(tmp_path, max_eval_factor=1e300)
    assert not CALLS
    # An ordinary run is not concerned.
    assert run(tmp_path)[0].shape == (2,)
    assert profiles._check_history_memory(Problem(lambda x: 0.0, [1.0]), 'Q', 2, 5, 500, {'max_eval_factor': 500}) is None


def test_the_memory_of_the_machine_is_known_here():
    memory = profiles._physical_memory()
    assert memory is None or memory > 2 ** 20


BAD_FUNCTIONS = [
    ('score_weight_fun', lambda x: 'x', 'score_weight_fun must accept an array and return real numbers'),
    ('score_weight_fun', lambda x: None, 'score_weight_fun must accept an array and return real numbers'),
    ('score_weight_fun', lambda x: 1j * x, 'score_weight_fun must accept an array and return real numbers'),
    ('score_weight_fun', lambda x: np.ones((2, 2)), r'for an array of the shape \(\d+,\) it returned array'),
    ('score_fun', lambda p: 1.0, 'score_fun must return one score per solver'),
    ('score_fun', lambda p: np.ones(5), 'score_fun must return one score per solver'),
    ('score_fun', lambda p: 'x', 'score_fun must return real numeric scores'),
    ('score_fun', lambda p: None, 'score_fun must return real numeric scores'),
]


@pytest.mark.parametrize('name, function, message', BAD_FUNCTIONS)
def test_a_score_function_whose_result_cannot_be_used_is_named(tmp_path, name, function, message):
    # The weight function failed in NumPy ("could not convert string to float", "operands could not
    # be broadcast"), which named neither the option nor what it returned.
    with pytest.raises((TypeError, ValueError), match=message):
        run_library(tmp_path, **{name: function})
    # The functions of the user are applied to the results of the solvers.
    assert CALLS == ['stay', 'zero']
    # The run of a single problem builds no profile, so the score functions are not looked at.
    assert run(tmp_path, **{name: function})[0].shape == (2,)


@pytest.mark.parametrize('name', ['merit_fun', 'score_weight_fun', 'score_fun'])
def test_the_functions_of_the_user_are_first_called_after_the_solvers(tmp_path, name):
    # An experiment whose merit or score function fails keeps the results of its solvers, to be
    # loaded with a corrected function; so none of them is tried on a sample before the run.
    seen = []

    def merit(fun_value, maxcv_value, maxcv_init):
        seen.append(list(CALLS))
        return fun_value

    def weight(x):
        seen.append(list(CALLS))
        return 1.0 + 0.0 * np.asarray(x)

    def score(profile_scores):
        seen.append(list(CALLS))
        return np.mean(profile_scores[:, :, 0, 0], axis=1)

    run_library(tmp_path, **{name: {'merit_fun': merit, 'score_weight_fun': weight, 'score_fun': score}[name]})
    assert seen and all(calls == ['stay', 'zero'] for calls in seen)


def fail(*args):
    raise ArithmeticError('deliberate failure')


@pytest.mark.parametrize('name', ['merit_fun', 'score_weight_fun', 'score_fun'])
def test_a_function_of_the_user_that_raises_is_left_to_the_run(tmp_path, name):
    # Such a function may work on the data of the run; if it does not, the run fails as before,
    # after the solvers, so that their results are saved first where results are saved.
    with pytest.raises(ArithmeticError, match='deliberate failure'):
        run_library(tmp_path, **{name: fail})
    assert CALLS == ['stay', 'zero']


def test_functions_of_the_user_that_work_are_used_as_before(tmp_path):
    plain = run_library(tmp_path)
    assert CALLS == ['stay', 'zero']
    custom = run_library(tmp_path, merit_fun=lambda f, v, v0: f + 100.0 * v, score_weight_fun=lambda x: 1.0 / (1.0 + x),
                         score_fun=lambda p: np.mean(p[:, :, 0, 0], axis=1))
    assert CALLS == ['stay', 'zero']
    assert custom[0].shape == plain[0].shape == (2,)
    # A constant weight and the default score function give the default scores, bit for bit.
    constant = run_library(tmp_path, score_weight_fun=lambda x: 1.0 + 0.0 * x, score_fun=lambda p: np.mean(p[:, :, 0, 0], axis=1))
    assert np.array_equal(constant[0], plain[0])
    assert np.array_equal(constant[1], plain[1])


def test_a_weight_function_may_return_one_value_for_all_points():
    from optiprofiler.scoring import _weights_at
    nodes = np.array([0.0, 0.5, 2.0])
    for function in (lambda x: 2, lambda x: 2.0, lambda x: np.float32(2), lambda x: [2.0], lambda x: True + 1,
                     lambda x: np.full(3, 2.0), lambda x: [2, 2, 2]):
        values = _weights_at(function, nodes)
        assert values.dtype == float and values.tolist() == [2.0, 2.0, 2.0]
    assert _weights_at(lambda x: True, nodes).tolist() == [1.0, 1.0, 1.0]
    with pytest.raises(TypeError, match=r"for an array of the shape \(3,\) it returned \[1.0, 2.0\]"):
        _weights_at(lambda x: [1.0, 2.0], nodes)


def test_a_weight_that_is_not_finite_is_refused_at_the_points_that_are_used():
    _reject_negative_weights(np.array([0.0, 1.0]), np.array([1.0, 0.0]))
    with pytest.raises(ValueError, match='finite nonnegative values, but it returned nan at 1.0'):
        _reject_negative_weights(np.array([0.0, 1.0]), np.array([1.0, np.nan]))
    with pytest.raises(ValueError, match='finite nonnegative values, but it returned inf at 0.0'):
        _reject_negative_weights(np.array([0.0, 1.0]), np.array([np.inf, 1.0]))
    # The value at an end that is itself infinite is not used.
    _reject_negative_weights(np.array([0.0, np.inf]), np.array([1.0, np.nan]))


@pytest.mark.parametrize('method', ['fun', 'cub', 'ceq'])
def test_a_point_of_the_wrong_size_is_named_by_a_featured_problem(method):
    # A solver that asked for a value at a point of another size got an error of the matrix product
    # of NumPy ("matmul: Input operand 1 has a mismatch in its core dimension 0, ...").
    problem = Problem(lambda x: float(np.sum(np.asarray(x) ** 2)), np.array([2.0, 1.0]),
                      cub=lambda x: np.array([x[0] - 1.0]), ceq=lambda x: np.array([x[1] - 1.0]))
    for name in ['plain', 'noisy']:
        for point in [[], np.zeros(3), [1.0, 2.0, 3.0], 4.0]:
            featured = FeaturedProblem(problem, Feature(name), 10, 1)
            with pytest.raises(ValueError, match=f'`x` for method `{method}` in problem must have size 2'):
                getattr(featured, method)(point)
        with pytest.raises(ValueError, match=f'`x` for method `{method}` in problem must be a one-dimensional array'):
            getattr(FeaturedProblem(problem, Feature(name), 10, 1), method)(np.zeros((2, 2)))
    # A list is a point as before, and the values are those of the array.
    values = [getattr(FeaturedProblem(problem, Feature('plain'), 10, 1), method)(point)
              for point in ([2.0, 1.0], np.array([2.0, 1.0]), (2, 1))]
    assert np.array_equal(values[0], values[1]) and np.array_equal(values[0], values[2])
    assert np.array_equal(values[0], getattr(problem, method)([2.0, 1.0]))


def test_plot_options_are_checked_for_what_fails_when_a_figure_is_drawn(monkeypatch):
    # Matplotlib 3.8 and later quote the name of the parameter; earlier versions do not.
    with pytest.raises(ValueError, match=r"Invalid native property in plot_options: '?no\.such\.key'? is not a valid"):
        check_validity_profile_options([stay, zero], dict(plot_options={'rc': {'no.such.key': 1}}))
    monkeypatch.setattr(plot_options_module.shutil, 'which', lambda name: None)
    with pytest.raises(ValueError, match="sets 'text.usetex' to True, but no latex executable was found"):
        check_validity_profile_options([stay, zero], dict(plot_options={'rc': {'text.usetex': True}}))
    options = check_validity_profile_options([stay, zero], dict(plot_options={'rc': {'text.usetex': False}}))
    assert options['plot_options'] == {'rc': {'text.usetex': False}}


def test_a_folder_of_results_that_cannot_be_created_is_reported_before_solving(tmp_path, monkeypatch):
    def refuse(self, *args, **kwargs):
        raise PermissionError(13, 'Permission denied', str(self))

    monkeypatch.setattr(profiles.Path, 'mkdir', refuse)
    with pytest.raises(ValueError, match='The folder of the results cannot be created .options savepath and benchmark_id.: .*Permission denied'):
        run(tmp_path, score_only=False, draw_hist_plots='none')
    assert not CALLS


def test_a_merit_function_that_returns_no_number_is_named_in_the_error(tmp_path):
    # The merit function is first called after the solvers; NumPy reported a text that it returned as
    # "could not convert string to float", which named neither the option nor the function.
    with pytest.raises(TypeError, match="Option merit_fun must return a real number; for fun_value = .* it returned 'bad'"):
        run_library(tmp_path, merit_fun=lambda fun_value, maxcv_value, maxcv_init: 'bad')
    assert CALLS == ['stay', 'zero']
    with pytest.raises(TypeError, match='Option merit_fun must return a real number; .* it returned 1j'):
        run_library(tmp_path, merit_fun=lambda fun_value, maxcv_value, maxcv_init: 1j)
    # An error that the function raises itself is not replaced.
    with pytest.raises(ArithmeticError, match='deliberate failure'):
        run_library(tmp_path, merit_fun=fail)


CUSTOM_MISTAKES = [
    ('mod_x0', lambda rng, problem: np.ones(4), ValueError,
     'Option `mod_x0` of the custom feature must return the initial point of the modified problem, a vector of 2 real '
     'numbers .the dimension of the problem.; it returned an array of the shape .4,.'),
    ('mod_x0', lambda rng, problem: 1.0, ValueError, 'Option `mod_x0` of the custom feature must return .* it returned 1.0'),
    ('mod_x0', lambda rng, problem: 'here', ValueError, "Option `mod_x0` of the custom feature must return .* it returned 'here'"),
    ('mod_affine', lambda rng, problem: 1.0, TypeError,
     'Option `mod_affine` of the custom feature must return the 3 values .A, b, inv.; it returned 1.0'),
    ('mod_affine', lambda rng, problem: (np.eye(2), np.zeros(2)), TypeError,
     'Option `mod_affine` of the custom feature must return the 3 values'),
    ('mod_bounds', lambda rng, problem: 1.0, TypeError,
     'Option `mod_bounds` of the custom feature must return the 2 values .xl, xu.; it returned 1.0'),
    ('mod_linear_ub', lambda rng, problem: None, TypeError,
     'Option `mod_linear_ub` of the custom feature must return the 2 values .aub, bub.; it returned None'),
    ('mod_linear_eq', lambda rng, problem: 1.0, TypeError,
     'Option `mod_linear_eq` of the custom feature must return the 2 values .aeq, beq.; it returned 1.0'),
]


@pytest.mark.parametrize('name, function, error, message', CUSTOM_MISTAKES)
def test_a_modifier_of_the_custom_feature_that_returns_the_wrong_thing_is_named(tmp_path, name, function, error, message):
    with pytest.raises(error, match=message):
        run(tmp_path, feature_name='custom', **{name: function})
    assert not CALLS


def test_modifiers_of_the_custom_feature_that_return_the_right_things_work(tmp_path):
    scores = run(tmp_path, feature_name='custom', mod_x0=lambda rng, problem: problem.x0 + 1.0,
                 mod_affine=lambda rng, problem: (2.0 * np.eye(problem.n), np.zeros(problem.n), 0.5 * np.eye(problem.n)))[0]
    assert scores.shape == (2,)
    assert CALLS == ['stay', 'zero']
    # A pair of bounds is taken as it is returned (the solvers of this file take no bounds, so
    # the modified problem is only built here).
    featured = FeaturedProblem(Problem(lambda x: float(x @ x), [2.0, 1.0]),
                               Feature('custom', mod_bounds=lambda rng, problem: [np.full(2, -10.0), np.full(2, 10.0)]), 10, 0)
    assert featured.xl.tolist() == [-10.0, -10.0] and featured.xu.tolist() == [10.0, 10.0]


def test_a_condition_factor_that_overflows_is_named(tmp_path):
    with pytest.raises(ValueError, match=r'Option `condition_factor` = 1.18059e\+21 is too large for a problem of dimension 2: '
                                         r'the entries of the transformation must be finite, but its condition number, '
                                         r'2\*\*sqrt\(condition_factor \* n / 2\) = 2\*\*3.43597e\+10, overflows'):
        run(tmp_path, feature_name='linearly_transformed', condition_factor=2.0 ** 70)
    assert not CALLS
    assert run(tmp_path, feature_name='linearly_transformed', condition_factor=4)[0].shape == (2,)



TEXT_MISTAKES = [
    (dict(solver_names=['$x_{k$', 'b']), r"Option solver_names\[0\] = '\$x_\{k\$' cannot be written on the figures: Matplotlib cannot draw it"),
    (dict(ylabel_data_profile='Data profiles $\\frac{1}{$ (%s)'), 'Option ylabel_data_profile = .* cannot be written on the figures: Matplotlib cannot draw it'),
    (dict(xlabel_performance_profile='$\\undefined{x}$'), 'Option xlabel_performance_profile = .* cannot be written on the figures'),
]


@pytest.mark.parametrize('options, message', TEXT_MISTAKES)
def test_a_text_that_cannot_be_drawn_is_refused_before_solving(tmp_path, options, message):
    # The names of the solvers and the labels are written on the figures after the runs; a formula
    # that does not close failed when the first figure was drawn.
    with pytest.raises(ValueError, match=message):
        run(tmp_path, score_only=False, plot_options={'rc': {'text.usetex': False}}, **options)
    assert not CALLS
    assert not (tmp_path / 'out').exists()
    # A run that draws nothing does not look at the texts.
    assert run(tmp_path, plot_options={'rc': {'text.usetex': False}}, **options)[0].shape == (2,)


def test_texts_that_can_be_drawn_are_accepted_as_before(tmp_path):
    scores = run(tmp_path, score_only=False, draw_hist_plots='none', plot_options={'rc': {'text.usetex': False}},
                 solver_names=['GD-fd $x_k$', '50% \\alpha_{k}^2 $ & #1 ~ {a}'],
                 xlabel_data_profile='Simplex gradients, $N_f / (n + 1)$', ylabel_data_profile='Data (%s), 100%%')[0]
    assert scores.shape == (2,)
    assert CALLS == ['stay', 'zero']
    # A character that the font lacks is drawn as an empty box, with a warning of Matplotlib, as before.
    scores = run(tmp_path, score_only=False, draw_hist_plots='none', plot_options={'rc': {'text.usetex': False}},
                 solver_names=['\u6c42\u89e3\u5668', 'solver \u00e9'])[0]
    assert scores.shape == (2,)


def test_with_latex_only_the_texts_that_can_fail_are_drawn(monkeypatch):
    # Each text costs a run of latex, so the check draws a name only if it has a character that is
    # not ASCII (the name is escaped otherwise) and a label only if it is not a default.
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    from optiprofiler import plotting
    from optiprofiler.profile_utils import get_default_profile_options

    drawn = []

    def draw(canvas):
        text = canvas.figure.texts[0].get_text()
        drawn.append(text)
        if any(ord(character) > 255 for character in text):
            raise RuntimeError('latex was not able to process the following string: ' + repr(text.encode('unicode_escape')))

    monkeypatch.setattr(FigureCanvasAgg, 'draw', draw)
    monkeypatch.setattr(plotting, 'set_profile_context', lambda options: {'text.usetex': True})
    options = get_default_profile_options([stay, zero], Feature('plain'), {'solver_names': ['a_b', '50%']})
    plotting.check_texts_can_be_drawn(options['solver_names'], options)
    assert drawn == []
    options['xlabel_data_profile'] = 'Gradients $N$'
    options['ylabel_data_profile'] = 'Data (%s), 100%'
    plotting.check_texts_can_be_drawn(['solver \u00e9', 'b'], options)
    assert drawn == ['solver \u00e9', 'Gradients $N$', 'Data (10^{-1}), 100\\%']
    with pytest.raises(ValueError, match="Option solver_names\\[1\\] = '\u6c42\u89e3\u5668' cannot be written on the figures: LaTeX, which "
                                         'writes the text of the figures because a latex executable was found, cannot typeset it '
                                         ".latex was not able to process .*. Give a text that LaTeX can typeset, or turn LaTeX off "
                                         "with plot_options=.'rc': .'text.usetex': False"):
        plotting.check_texts_can_be_drawn(['a', '\u6c42\u89e3\u5668'], options)


@pytest.mark.skipif(__import__('shutil').which('latex') is None, reason='no latex executable')
def test_a_name_that_latex_cannot_typeset_is_refused_before_solving(tmp_path):
    with pytest.raises(ValueError, match='Option solver_names\\[0\\] = .* cannot be written on the figures: LaTeX'):
        run(tmp_path, score_only=False, solver_names=['\u6c42\u89e3\u5668', 'b'])
    assert not CALLS
    assert not (tmp_path / 'out').exists()
    assert run(tmp_path, score_only=False, draw_hist_plots='none', solver_names=['solver \u00e9', 'a_b 50% $ #'])[0].shape == (2,)
