"""The option solver_names gives each solver a different name."""
import numpy as np
import pytest

from optiprofiler import Problem, benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


def test_repeated_solver_names_are_rejected(tmp_path):
    problem = Problem(lambda x: float(x @ x), [2.0, 1.0], name='P')
    options = dict(problem=problem, n_jobs=1, max_tol_order=1, max_eval_factor=2, score_only=True, silent=True,
                   savepath=str(tmp_path))
    with pytest.raises(ValueError, match=r"solver_names must give each solver a different name, but 'same' is given more than once"):
        benchmark([stay, zero], solver_names=['same', 'same'], **options)
    with pytest.raises(ValueError, match=r"but 'a', 'b' are given more than once"):
        benchmark([stay, zero, stay, zero, stay], solver_names=['a', 'b', 'a', 'c', 'b'], **options)
    assert not list(tmp_path.iterdir())
    # Different names are accepted as before, also when they differ in case only.
    scores = benchmark([stay, zero], solver_names=['same', 'Same'], **options)[0]
    assert scores.shape == (2,)


def test_repeated_solver_names_are_rejected_by_a_load(tmp_path, monkeypatch):
    library = tmp_path / 'unique_library'
    library.mkdir()
    (library / 'unique_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def unique_library_select(options): return ["P"]\n'
        'def unique_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.], name=name)\n')
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', silent=True, plot_options={'rc': {'text.usetex': False}})
    benchmark([stay, zero], plibs=['unique_library'], custom_problem_libs_path=library, max_eval_factor=2,
              savepath=str(tmp_path), benchmark_id='saved', **options)
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match='given more than once'):
        benchmark(load='latest', benchmark_id='saved', solver_names=['one', 'one'], savepath=str(tmp_path / 'loaded'), **options)
    assert not (tmp_path / 'loaded').exists()
