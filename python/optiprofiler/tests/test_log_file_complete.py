"""The log file of an experiment records what the screen showed, also before the file existed."""
from collections import Counter

import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


def half(fun, x0):
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'log_library'
    path.mkdir()
    (path / 'log_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def log_library_select(options): return ["P", "Q"]\n'
        'def log_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def lines(text):
    return [line.rstrip() for line in text.splitlines() if line.strip()]


def log_of(folder):
    log, = folder.glob('*/test_log/log.txt')
    return lines(log.read_text(encoding='utf-8'))


def test_log_file_holds_the_messages_printed_before_it_was_opened(tmp_path, monkeypatch, capsys, library):
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none')
    # Three solvers and log-ratio profiles: a warning while the options are checked. A randomized
    # solver without n_runs: a notice. Both are printed before the folder of the experiment exists.
    benchmark([stay, zero, half], plibs=['log_library'], custom_problem_libs_path=library, max_eval_factor=2,
              summarize_log_ratio_profiles=True, solver_isrand=[True, False, False], savepath=str(tmp_path),
              benchmark_id='saved', **options)
    screen = lines(capsys.readouterr().out)
    log = log_of(tmp_path / 'saved')
    printed = ' '.join(' '.join(screen).split())
    assert 'The log-ratio profiles are available only when there are exactly two solvers' in printed
    assert 'to 5 since it is not specified and at least one solver is randomized' in printed
    assert Counter(screen) - Counter(log) == Counter()
    # The file starts as the screen did.
    assert log[:2] == screen[:2]

    # A load prints the description of the loaded experiment, and its warnings, before its log file exists.
    monkeypatch.chdir(tmp_path)
    benchmark(load='latest', benchmark_id='saved', savepath=str(tmp_path / 'loaded'), seed=3, **options)
    screen = lines(capsys.readouterr().out)
    log = log_of(tmp_path / 'loaded' / 'saved')
    printed = ' '.join(screen)
    assert 'Information about the loaded experiment' in printed
    assert 'the following arguments are not applied: seed.' in ' '.join(printed.split())
    assert Counter(screen) - Counter(log) == Counter()
    assert log[:2] == screen[:2]


def test_score_only_run_writes_no_log_file(tmp_path, capsys, library):
    scores = benchmark([stay, zero, half], plibs=['log_library'], custom_problem_libs_path=library, max_eval_factor=2,
                       n_jobs=1, max_tol_order=1, summarize_log_ratio_profiles=True, score_only=True, savepath=str(tmp_path))[0]
    assert scores.shape == (3,)
    assert 'The log-ratio profiles are available only' in ' '.join(capsys.readouterr().out.split())
    assert not list(tmp_path.rglob('log.txt'))
