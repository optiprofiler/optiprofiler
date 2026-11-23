"""With silent=True no progress information is printed."""
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0)
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'quiet_library'
    path.mkdir()
    (path / 'quiet_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def quiet_library_select(options): return ["P", "Q"]\n'
        'def quiet_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def test_silent_run_prints_nothing(tmp_path, monkeypatch, capsys, library):
    options = dict(plibs=['quiet_library'], custom_problem_libs_path=library, max_tol_order=1, max_eval_factor=2,
                   draw_hist_plots='none', silent=True)
    # The parallel section used to print that it starts and ends.
    benchmark([stay, half], n_jobs=2, savepath=str(tmp_path), **options)
    # A lambda cannot be sent to a worker: the run falls back to sequential mode.
    benchmark([lambda fun, x0: stay(fun, x0), half], n_jobs=2, savepath=str(tmp_path / 'fallback'), **options)
    # score_only sets the history-plot mode when the caller does not.
    del options['draw_hist_plots']
    benchmark([stay, half], n_jobs=1, score_only=True, **options)
    # A load describes the loaded experiment and chooses the history-plot mode.
    monkeypatch.chdir(tmp_path)
    benchmark(None, load='latest', benchmark_id='out', n_jobs=1, silent=True, max_tol_order=1,
              savepath=str(tmp_path / 'loaded'))
    captured = capsys.readouterr()
    assert captured.out == ''
    assert captured.err == ''
