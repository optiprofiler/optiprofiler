"""An experiment that cannot be saved, because the disk is full or a limit is reached, ends in an error that says so."""
import subprocess
import sys

import pytest

SCRIPT = """
import resource
import numpy as np
from optiprofiler import benchmark


def random_search(fun, x0):
    rng = np.random.default_rng(1)
    for _ in range(3000):
        fun(x0 + rng.standard_normal(x0.size))
    return x0


def stay(fun, x0):
    return x0


if __name__ == '__main__':
    # No file may grow beyond 40 kB: the logs are smaller, the archive with the histories is not.
    resource.setrlimit(resource.RLIMIT_FSIZE, (40000, 40000))
    try:
        benchmark([random_search, stay], plibs=['custom'], max_eval_factor=3000, max_tol_order=1, n_jobs=1, draw_hist_plots='none')
    except RuntimeError as error:
        print('ERROR', error)
"""


@pytest.mark.skipif(sys.platform == 'win32', reason='no limit of the file size')
def test_the_error_is_reported_and_the_process_goes_on(tmp_path):
    # HDF5 ended the process with a segmentation fault here (h5py 3.16, HDF5 2.0).
    script = tmp_path / 'script.py'
    script.write_text(SCRIPT, encoding='utf-8')
    run = subprocess.run([sys.executable, str(script)], cwd=tmp_path, capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stderr[-2000:]
    error = run.stdout[run.stdout.index('ERROR'):]
    assert 'Failed to save the experiment' in error and 'File too large' in error
    logs, = tmp_path.glob('out/*/test_log')
    assert not [path.name for path in logs.iterdir() if 'data_for_loading' in path.name or 'time_stamp' in path.name]
