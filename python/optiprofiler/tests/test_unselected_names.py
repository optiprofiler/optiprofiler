"""Names of the option problem_names that select no problem are named in a warning."""
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


OPTIONS = dict(n_jobs=1, max_eval_factor=2, max_tol_order=1, draw_hist_plots='none')


@pytest.fixture
def libraries(tmp_path, monkeypatch):
    for library, names in (('first', ['A', 'B']), ('second', ['C', 'LARGE'])):
        folder = tmp_path / 'libraries' / library
        folder.mkdir(parents=True)
        (folder / f'{library}_tools.py').write_text(
            'import numpy as np\n'
            'from optiprofiler import Problem\n'
            f'SIZES = {{name: 9 if name == "LARGE" else 2 for name in {names}}}\n'
            f'def {library}_select(options): return [name for name, n in SIZES.items() if options["mindim"] <= n <= options["maxdim"]]\n'
            f'def {library}_load(name): return Problem(lambda x: float(x @ x), np.ones(SIZES[name]), name=name)\n')
    monkeypatch.chdir(tmp_path)
    return dict(plibs=['first', 'second'], custom_problem_libs_path=tmp_path / 'libraries')


def warning(text):
    return ' '.join(' '.join(line for line in text.splitlines() if not line.startswith('[INFO')).split())


@pytest.mark.parametrize('silent', [False, True])
def test_names_that_select_nothing_are_named(libraries, capsys, silent):
    benchmark([stay, half], problem_names=['A', 'C', 'Bee', 'LARGE'], silent=silent, **libraries, **OPTIONS)
    text = warning(capsys.readouterr().out)
    assert text.count('option problem_names') == 1
    assert '2 of the 4 names given by the option problem_names are not among' in text and 'call: Bee, LARGE.' in text


@pytest.mark.parametrize('names, options', [(['A', 'C'], {}), (['A', 'LARGE'], {'maxdim': 9}), (['A', 'B'], {'excludelist': ['B']}), ([], {})])
def test_no_warning_when_every_name_selects_a_problem(libraries, capsys, names, options):
    benchmark([stay, half], problem_names=names, **libraries, **OPTIONS, **options)
    assert 'option problem_names' not in capsys.readouterr().out


def test_a_load_names_them_too(libraries, capsys):
    benchmark([stay, half], silent=True, **libraries, **OPTIONS)
    benchmark(load='latest', problem_names=['A', 'Bee'], max_tol_order=1, draw_hist_plots='none', silent=True)
    text = warning(capsys.readouterr().out)
    assert '1 of the 2 names given by the option problem_names is not among the problems that the loaded experiment has' in text
