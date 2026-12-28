"""The README files of a run on one problem list what exists beside them."""
import pytest

from optiprofiler import Problem, benchmark


def objective(x):
    return float(x @ x)


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


def listed(readme):
    """The names in the first column of the table (a long name stands on a line of its own)."""
    table = readme.read_text(encoding='utf-8').split('\n# Notes\n')[0].splitlines()[4:]
    return sorted(line.split('  ')[0].strip() for line in table if line and not line.startswith(' '))


@pytest.mark.parametrize('mode', ['parallel', 'sequential', 'none'])
@pytest.mark.parametrize('name', ['MYPROBLEM', None, 'a problem with a name that is much longer than the column of the table'])
def test_readme_of_a_run_on_one_problem(name, mode, tmp_path):
    problem = Problem(objective, [1.0, 2.0], name=name)
    benchmark([stay, half], problem=problem, savepath=str(tmp_path), draw_hist_plots=mode, n_jobs=1, silent=True)
    experiment, = (tmp_path / 'out').iterdir()
    for folder in (experiment, experiment / 'test_log'):
        assert listed(folder / 'README.txt') == sorted(path.name for path in folder.iterdir() if path.name != 'README.txt')
    assert not (experiment / 'history_plots').exists()
