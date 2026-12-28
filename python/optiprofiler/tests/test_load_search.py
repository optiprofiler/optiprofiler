"""The search for a saved experiment: folder names with brackets, unreadable folders, symbolic links."""
import os

import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2


OPTIONS = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', silent=True)


def save(folder, monkeypatch):
    """Run a small benchmark in a new folder, make it the current one, and return the time stamp of the experiment."""
    folder.mkdir()
    monkeypatch.chdir(folder)
    benchmark([stay, half], plibs=['custom'], max_eval_factor=2, **OPTIONS)
    marker, = (folder / 'out').glob('*/test_log/time_stamp_*.txt')
    return marker.stem[len('time_stamp_'):], marker.parent.parent


@pytest.mark.parametrize('name', ['results [v1]', '[2026]', 'a[!b]c'])
def test_a_folder_name_with_brackets_is_searched(name, tmp_path, monkeypatch):
    stamp, _ = save(tmp_path / name, monkeypatch)
    for value in ('latest', stamp):
        assert benchmark(load=value, benchmark_id='out', savepath=str(tmp_path / 'new'), **OPTIONS)[1] is not None


@pytest.mark.skipif(os.name == 'nt' or getattr(os, 'geteuid', lambda: 1)() == 0, reason='needs file permissions that bind the user')
def test_a_folder_that_cannot_be_read_does_not_end_the_search(tmp_path, monkeypatch):
    save(tmp_path / 'work', monkeypatch)
    private = tmp_path / 'work' / 'private'
    private.mkdir()
    private.chmod(0)
    try:
        assert benchmark(load='latest', savepath=str(tmp_path / 'new'), **OPTIONS)[1] is not None
    finally:
        private.chmod(0o700)


def test_a_link_to_an_experiment_is_the_same_experiment(tmp_path, monkeypatch):
    stamp, experiment = save(tmp_path / 'work', monkeypatch)
    try:
        os.symlink(experiment, tmp_path / 'work' / 'newest', target_is_directory=True)
    except (OSError, NotImplementedError):
        pytest.skip('no symbolic links here')
    assert benchmark(load=stamp, savepath=str(tmp_path / 'new'), **OPTIONS)[1] is not None
    # A copy is another experiment with the same time stamp: still ambiguous.
    import shutil
    shutil.copytree(experiment, tmp_path / 'work' / 'copy')
    with pytest.raises(ValueError, match='matches multiple saved experiments'):
        benchmark(load=stamp, savepath=str(tmp_path / 'new'), **OPTIONS)
