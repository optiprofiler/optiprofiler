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
