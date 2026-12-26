"""The console and log.txt hold the messages of the benchmark, not the INFO records of other libraries."""
import logging

import pytest

from optiprofiler import benchmark


def talkative(fun, x0):
    logging.getLogger('some_solver').info('iteration 1 of some solver')
    logging.getLogger('some_solver').warning('a warning of some solver')
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


OPTIONS = dict(plibs=['custom'], max_eval_factor=2, max_tol_order=1, draw_hist_plots='none')


@pytest.mark.parametrize('silent', [False, True])
@pytest.mark.parametrize('n_jobs', [1, 2])
def test_info_records_of_a_solver_are_not_printed(tmp_path, capsys, n_jobs, silent):
    benchmark([talkative, half], savepath=str(tmp_path), n_jobs=n_jobs, silent=silent, **OPTIONS)
    printed = capsys.readouterr().out
    log = next((tmp_path / 'out').glob('*/test_log/log.txt')).read_text(encoding='utf-8')
    for text in (printed, log):
        assert 'iteration 1' not in text
        # A warning is no progress information: it is shown as before.
        assert 'a warning of some solver' in text
        assert ('Start testing with the following options' in text) is not silent


def test_the_level_that_the_caller_has_chosen_is_kept(tmp_path, capsys):
    root = logging.getLogger()
    level = root.level
    root.setLevel(logging.INFO)
    try:
        benchmark([talkative, half], savepath=str(tmp_path), n_jobs=1, silent=True, **OPTIONS)
        assert root.level == logging.INFO
    finally:
        root.setLevel(level)
    assert 'iteration 1' in capsys.readouterr().out


def test_the_logging_of_the_caller_is_restored(tmp_path):
    # The handlers of the caller were removed for good, and the level of the root logger stayed at INFO.
    root = logging.getLogger()
    handler = logging.NullHandler()
    before = list(root.handlers), root.level
    root.addHandler(handler)
    root.setLevel(logging.ERROR)
    try:
        benchmark([talkative, half], savepath=str(tmp_path), n_jobs=1, silent=True, **OPTIONS)
        assert handler in root.handlers and root.level == logging.ERROR
    finally:
        root.handlers[:], level = before
        root.setLevel(level)
