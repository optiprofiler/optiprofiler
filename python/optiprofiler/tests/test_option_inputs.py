"""Inputs that the documentation allows, or that deserve an error of their own."""
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


OPTIONS = dict(plibs=['custom'], n_jobs=1, max_eval_factor=2, max_tol_order=1, draw_hist_plots='none', silent=True)


@pytest.mark.parametrize('key', ['bar_colors', 'line_colors'])
def test_colors_as_an_array_of_rgb_triplets(tmp_path, key):
    # The docstring of bar_colors offers "a 2-by-3 array with each row being a RGB triplet".
    colors = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    benchmark([stay, half], savepath=str(tmp_path), summarize_log_ratio_profiles=True, **{key: colors}, **OPTIONS)
    assert list((tmp_path / 'out').glob('*/log-ratio_hist.pdf'))
    with pytest.raises(ValueError, match=key):
        benchmark([stay, half], savepath=str(tmp_path), **{key: np.array([[1.0, 0.0, 7.0]])}, **OPTIONS)


@pytest.mark.parametrize('key', ['benchmark_id', 'feature_stamp'])
def test_a_name_of_a_folder_does_not_end_in_a_newline(tmp_path, key):
    with pytest.raises(ValueError, match='strict file name requirements'):
        benchmark([stay, half], savepath=str(tmp_path), **{key: 'name\n'}, **OPTIONS)
    assert not list(tmp_path.iterdir())


def test_solvers_given_by_keyword():
    with pytest.raises(TypeError, match='first positional argument'):
        benchmark(solvers=[stay, half], **OPTIONS)


def test_the_lists_of_the_caller_are_not_changed(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    benchmark([stay, half], **OPTIONS)
    chosen = [1.0, 0.0]
    benchmark(load='latest', benchmark_id='out', solvers_to_load=chosen, max_tol_order=1, draw_hist_plots='none', silent=True)
    assert [type(index) for index in chosen] == [float, float]


@pytest.mark.parametrize('path', [3, True, ['report.json']])
def test_a_report_path_that_is_not_a_path(tmp_path, monkeypatch, path):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(TypeError, match='report_path'):
        benchmark([stay, half], report_path=path, **OPTIONS)
    assert not list(tmp_path.iterdir())
