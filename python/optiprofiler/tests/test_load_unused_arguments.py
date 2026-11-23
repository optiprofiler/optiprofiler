"""A load names the arguments that it cannot apply."""
import numpy as np
import pytest

from optiprofiler import benchmark

UNUSED = 'A load runs no solver, so the following arguments are not applied:'
NO_PLAIN = 'the loaded experiment has no run with the "plain" feature'


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


@pytest.fixture
def saved(tmp_path, monkeypatch):
    library = tmp_path / 'unused_library'
    library.mkdir()
    (library / 'unused_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def unused_library_select(options): return ["P"]\n'
        'def unused_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
    benchmark([stay, zero], plibs=['unused_library'], custom_problem_libs_path=library, n_jobs=1, max_tol_order=1,
              max_eval_factor=2, draw_hist_plots='none', silent=True, savepath=str(tmp_path), benchmark_id='saved',
              plot_options={'rc': {'text.usetex': False}})
    monkeypatch.chdir(tmp_path)
    return tmp_path


def load(saved, name, *solvers, **options):
    return benchmark(*solvers, load='latest', benchmark_id='saved', savepath=str(saved / name), max_tol_order=1, n_jobs=1,
                     draw_hist_plots='none', silent=True, plot_options={'rc': {'text.usetex': False}}, **options)[0]


def printed(capsys):
    return ' '.join(capsys.readouterr().out.split())


def test_load_without_unused_arguments_is_quiet(saved, capsys):
    scores = load(saved, 'plain')
    assert UNUSED not in printed(capsys)
    np.testing.assert_array_equal(load(saved, 'again'), scores)


def test_load_names_the_arguments_it_cannot_apply(saved, capsys):
    scores = load(saved, 'reference')
    capsys.readouterr()
    np.testing.assert_array_equal(load(saved, 'unused', n_runs=7, seed=5, project_x0=True, solver_isrand=[True, False],
                                       max_eval_factor=9, solver_verbose=0, custom_problem_libs_path=saved / 'unused_library'), scores)
    assert (UNUSED + ' n_runs, seed, project_x0, solver_isrand, max_eval_factor, solver_verbose, custom_problem_libs_path. '
            'The results are those of the loaded experiment.') in printed(capsys)
    # The options of a feature belong to the runs too; `feature_name` alone labels a load.
    np.testing.assert_array_equal(load(saved, 'feature', feature_name='noisy', noise_level=0.5), scores)
    assert UNUSED + ' noise_level.' in printed(capsys)
    np.testing.assert_array_equal(load(saved, 'solvers', [stay, zero]), scores)
    assert UNUSED + ' solvers.' in printed(capsys)


def test_load_says_when_there_is_no_plain_run_to_use(saved, capsys):
    scores = load(saved, 'reference')
    capsys.readouterr()
    np.testing.assert_array_equal(load(saved, 'plain_requested', run_plain=True), scores)
    assert NO_PLAIN in printed(capsys)


def test_report_of_a_load_names_its_selection(tmp_path, monkeypatch):
    # Options that select problems are applied by a load, and the report of the new experiment says so.
    library = tmp_path / 'pair_library'
    library.mkdir()
    (library / 'pair_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def pair_library_select(options): return ["P", "Q", "R"]\n'
        'def pair_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', silent=True, plot_options={'rc': {'text.usetex': False}})
    benchmark([stay, zero], plibs=['pair_library'], custom_problem_libs_path=library, max_eval_factor=2,
              savepath=str(tmp_path), benchmark_id='saved', **options)
    monkeypatch.chdir(tmp_path)

    def header(name, **selection):
        benchmark(load='latest', benchmark_id='saved', savepath=str(tmp_path / name), **selection, **options)
        report, = (tmp_path / name / 'saved').glob('*/test_log/report.txt')
        return report.read_text()

    text = header('names', problem_names=['P', 'Q'])
    assert 'Problem names from user: P, Q\n' in text
    assert 'Exclude list from user:  This part is empty.\n' in text
    text = header('excluded', excludelist=['Q'])
    assert 'Problem names from user: This part is empty.\n' in text
    assert 'Exclude list from user:  Q\n' in text
