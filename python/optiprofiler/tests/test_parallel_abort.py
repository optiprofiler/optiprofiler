"""A parallel run that cannot finish stops with an error or an interruption instead of waiting forever."""
import faulthandler
import logging
import logging.handlers
import multiprocessing
import os
from pathlib import Path
import signal
import subprocess
import sys
import time
import warnings

import pytest


def quiet(fun, x0):
    fun(x0)
    return x0


def ends_the_interpreter(fun, x0):
    fun(x0)
    os._exit(71)


def chatty_for_a_while(fun, x0):
    fun(x0)
    # Long records keep the worker writing to the log queue: an interruption finds it there. The
    # first call interrupts the benchmark, as Ctrl-C would, once the parallel section is running.
    try:
        os.close(os.open(os.environ['OPTIPROFILER_TEST_INTERRUPTED'], os.O_CREAT | os.O_EXCL))
        os.kill(os.getppid(), signal.SIGINT)
    except FileExistsError:
        pass
    deadline = time.monotonic() + 20
    while time.monotonic() < deadline:
        logging.getLogger('chatty').warning('x' * 2_000_000)
    return x0


def hold_writer(queue, ready, seconds):
    # A real feeder holds this lock while it writes a record. Pin that window so that terminating
    # the worker inside it is repeatable.
    queue._wlock.acquire()
    ready.set()
    time.sleep(seconds)
    queue._wlock.release()


def check_child(case, folder):
    from optiprofiler import benchmark
    from optiprofiler.profiles import _close_logging_resources

    faulthandler.dump_traceback_later(50, exit=True)
    options = dict(plibs=['custom'], ptype='u', mindim=1, maxdim=5, n_jobs=2, max_tol_order=1, draw_hist_plots='none',
                   savepath=str(folder / 'output'))
    if case in ('control', 'abort'):
        queue = multiprocessing.Queue(-1)
        listener = logging.handlers.QueueListener(queue, logging.NullHandler())
        listener.start()
        ready = multiprocessing.Event()
        child = multiprocessing.Process(target=hold_writer, args=(queue, ready, 30 if case == 'abort' else 1))
        child.start()
        assert ready.wait(20), 'the worker never held the write lock'
        if case == 'abort':
            child.terminate()
        child.join(10)
        assert child.exitcode == (-signal.SIGTERM if case == 'abort' else 0), child.exitcode
        started = time.monotonic()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter('always')
            _close_logging_resources({'listener': listener, 'log_queue': queue}, aborting=True)
        elapsed = time.monotonic() - started
        messages = [str(item.message) for item in caught]
        if case == 'abort':
            assert elapsed < 15, elapsed
            assert any('did not stop within' in message for message in messages), messages
        else:
            # A healthy queue stops promptly: no abandoned listener.
            assert elapsed < 5 and not messages, (elapsed, messages)
    elif case == 'worker_death':
        started = time.monotonic()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            with pytest.raises(RuntimeError, match=r'A worker process ended unexpectedly \(exit code 71\)'):
                benchmark([quiet, ends_the_interpreter], silent=True, **options)
        assert time.monotonic() - started < 40
    else:
        assert case == 'interrupt'
        # A process started in the background of a shell without job control inherits an ignored
        # SIGINT, and Python then leaves it ignored. Ask for the interruption that Ctrl-C gives.
        signal.signal(signal.SIGINT, signal.default_int_handler)
        os.environ['OPTIPROFILER_TEST_INTERRUPTED'] = str(folder / 'interrupted')
        started = time.monotonic()
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            with pytest.raises(KeyboardInterrupt):
                benchmark([quiet, chatty_for_a_while], **options)
        assert time.monotonic() - started < 40
    faulthandler.cancel_dump_traceback_later()
    print('PARALLEL_ABORT_RETURNED', case, flush=True)


@pytest.mark.skipif(os.name == 'nt', reason='the workers are forked, and Windows queues have no cross-process writer lock')
@pytest.mark.parametrize('case', ['control', 'abort', 'worker_death', 'interrupt'])
def test_parallel_run_that_cannot_finish_returns(case, tmp_path):
    command = [sys.executable, str(Path(__file__).resolve()), case, str(tmp_path)]
    package_root = str(Path(__file__).resolve().parents[2])
    env = dict(os.environ, MPLBACKEND='Agg')
    env['PYTHONPATH'] = os.pathsep.join(filter(None, [package_root, env.get('PYTHONPATH')]))
    proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, start_new_session=True, env=env)
    try:
        output, _ = proc.communicate(timeout=80)
    except subprocess.TimeoutExpired:
        os.killpg(proc.pid, signal.SIGKILL)
        output, _ = proc.communicate()
        pytest.fail('the run did not return:\n' + output[-3000:])
    assert proc.returncode == 0, output[-3000:]
    assert f'PARALLEL_ABORT_RETURNED {case}' in output, output[-3000:]


if __name__ == '__main__':
    check_child(sys.argv[1], Path(sys.argv[2]))
