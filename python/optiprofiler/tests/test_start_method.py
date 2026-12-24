"""A script without a main guard, as in the user guide, runs in parallel on Linux with every version of Python."""
import multiprocessing
import os
from pathlib import Path
import subprocess
import sys

import pytest

import optiprofiler

SCRIPT = '''
import multiprocessing, sys
if len(sys.argv) > 2 and __name__ == '__main__':
    multiprocessing.set_start_method(sys.argv[2])
from optiprofiler import benchmark
from optiprofiler.utils import worker_context

def stay(fun, x0):
    fun(x0)
    return x0

def half(fun, x0):
    fun(x0 / 2)
    return x0 / 2

def run():
    print("METHOD", worker_context().get_start_method())
    scores = benchmark([stay, half], plibs=['custom'], n_jobs=2, max_tol_order=1, max_eval_factor=2, draw_hist_plots='none', savepath=sys.argv[1])[0]
    print("SCORES", list(scores))

if len(sys.argv) == 2 or __name__ == '__main__':
    run()
'''


def run_script(tmp_path, *arguments):
    script = tmp_path / 'script.py'
    script.write_text(SCRIPT, encoding='utf-8')
    env = dict(os.environ, MPLBACKEND='Agg')
    env['PYTHONPATH'] = os.pathsep.join(filter(None, [str(Path(optiprofiler.__file__).parents[1]), env.get('PYTHONPATH')]))
    return subprocess.run([sys.executable, str(script), str(tmp_path), *arguments], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=300)


@pytest.mark.skipif(not sys.platform.startswith('linux'), reason='the workers are forked on Linux only')
def test_script_without_a_guard(tmp_path):
    run = run_script(tmp_path)
    assert run.returncode == 0, run.stdout[-3000:]
    assert run.stdout.count('SCORES') == 1 and 'METHOD fork\n' in run.stdout
    assert len(list((tmp_path / 'out').iterdir())) == 1


@pytest.mark.skipif('spawn' not in multiprocessing.get_all_start_methods(), reason='no spawn')
def test_start_method_of_the_application_is_kept(tmp_path):
    run = run_script(tmp_path, 'spawn')
    assert run.returncode == 0, run.stdout[-3000:]
    assert 'METHOD spawn\n' in run.stdout and run.stdout.count('SCORES') == 1
