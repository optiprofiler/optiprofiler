"""A solver that calls sys.exit() is a failed run, not the end of the script that runs the benchmark."""
import sys

import numpy as np
import pytest

from optiprofiler import benchmark


def leaves(fun, x0):
    fun(x0 / 2)
    sys.exit(3)


def stay(fun, x0):
    fun(x0)
    return x0


def interrupted(fun, x0):
    raise KeyboardInterrupt


OPTIONS = dict(plibs=['custom'], max_eval_factor=2, max_tol_order=1, draw_hist_plots='none')


@pytest.mark.parametrize('n_jobs', [1, 2])
def test_a_solver_that_leaves_is_a_failed_run(tmp_path, capsys, n_jobs):
    scores, profile_scores, _ = benchmark([leaves, stay], savepath=str(tmp_path), n_jobs=n_jobs, **OPTIONS)
    # Its evaluations count in the history-based profiles; it has no output.
    assert scores[0] == 1.0 and np.all(profile_scores[0, :, 1, :] == 0)
    report = next((tmp_path / 'out').glob('*/test_log/report.txt')).read_text(encoding='utf-8')
    section = report.split('## Solver runs that terminated abnormally')[1].split('##')[0]
    assert 'solver = leaves' in section and 'solver = stay' not in section
    assert 'The solver called sys.exit(3).' in capsys.readouterr().out


def test_an_interruption_still_ends_the_benchmark(tmp_path):
    with pytest.raises(KeyboardInterrupt):
        benchmark([interrupted, stay], savepath=str(tmp_path), n_jobs=1, **OPTIONS)
