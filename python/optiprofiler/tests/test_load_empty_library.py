"""A load whose filters leave one of several libraries without a problem uses the others."""
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0, *args):
    fun(x0)
    return x0


def half(fun, x0, *args):
    fun(x0 / 2)
    return x0 / 2


@pytest.fixture
def saved(tmp_path, monkeypatch):
    folder = tmp_path / 'libraries' / 'mine'
    folder.mkdir(parents=True)
    (folder / 'mine_tools.py').write_text(
        'import numpy as np\n'
        'from optiprofiler import Problem\n'
        'def mine_select(options): return ["MINE"]\n'
        'def mine_load(name): return Problem(lambda x: float(x @ x), np.ones(2), name=name)\n')
    monkeypatch.chdir(tmp_path)
    benchmark([stay, half], plibs=['mine', 'custom'], custom_problem_libs_path=tmp_path / 'libraries', n_jobs=1, max_eval_factor=2,
              max_tol_order=1, draw_hist_plots='none', silent=True)
    return dict(load='latest', benchmark_id='out', savepath=str(tmp_path / 'loaded'), max_tol_order=1, draw_hist_plots='none', silent=True)


def test_one_library_without_a_problem(saved):
    scores, profile_scores, curves = benchmark(problem_names=['MINE'], **saved)
    np.testing.assert_array_equal(scores, [0.0, 1.0])
    assert profile_scores.shape[0] == 2 and len(curves) == 1


def test_no_library_with_a_problem(saved, capsys):
    assert benchmark(problem_names=['ABSENT'], **saved)[1:] == (None, None)
    assert 'No problem is selected to load' in capsys.readouterr().out
