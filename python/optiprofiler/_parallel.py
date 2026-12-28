"""Ordered benchmark tasks with explicit worker-loss and abort cleanup."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from concurrent.futures import process as futures_process
import multiprocessing as mp
from multiprocessing.reduction import ForkingPickler
import os
from pathlib import Path
import pickle
import sys
import threading
import time


def worker_context():
    """Use fresh workers without changing the caller's global start method.

    Saved benchmarks already have logging threads when workers start. Forking
    then can inherit locked output buffers and hang during the child's final
    flush, even after its task has returned. The log queue uses this context too.
    """
    return mp.get_context('spawn')


class UnguardedScriptError(RuntimeError):
    """The script that calls benchmark is not protected by ``if __name__ == '__main__':``."""


# Exit status of a worker of this package that finds benchmark called again while it imports
# the main script, and the environment variable by which such a worker knows its parent.
UNGUARDED_SCRIPT_EXIT = 77
_WORKER_PARENT = 'OPTIPROFILER_WORKER_PARENT'


def reject_worker_bootstrap_call():
    """Refuse a benchmark started while a spawned worker imports ``__main__``."""
    # CPython sets this flag while a spawn child prepares and imports the main
    # module; it drives the interpreter's own refusal to start a process then.
    if getattr(mp.current_process(), '_inheriting', False):
        if os.environ.get(_WORKER_PARENT) == str(os.getppid()):
            # A worker of this package. Its parent reports the mistake, once and without the
            # traceback of every worker (see run_tasks): leave with the status that it knows.
            sys.exit(UNGUARDED_SCRIPT_EXIT)
        raise RuntimeError(
            'benchmark was called while a worker process was importing the main script. Parallel '
            'workers (n_jobs > 1) are started with the spawn method and import the script again, so '
            'an unprotected call would rerun the whole benchmark in every worker. Protect the call '
            "with `if __name__ == '__main__':`.")


def worker_main_available():
    """Whether fresh workers can start from this entry point (unlike stdin)."""
    main = sys.modules.get('__main__')
    spec = getattr(main, '__spec__', None)
    if spec is not None:
        return True
    filename = getattr(main, '__file__', None)
    return bool(filename and Path(filename).stem != 'ipython' and Path(filename).is_file())


class WorkerArgumentPickler(ForkingPickler):
    """Use executor reducers and reject globals that spawn cannot restore."""

    def persistent_id(self, obj):
        spec = getattr(sys.modules.get('__main__'), '__spec__', None)
        if (spec is not None and (spec.name == '__main__' or spec.name.endswith('.__main__'))
                and getattr(obj, '__module__', None) in {'__main__', '__mp_main__'}):
            # Spawn skips rebuilding package __main__.py. Imported module-level
            # callables still work (including under pytest); only globals from
            # the skipped entry point need the pre-execution serial fallback.
            raise pickle.PicklingError('A callable or type belongs to an unavailable package entry point.')
        return None


MANAGER_STOP_SECONDS = 5
# Windows cannot wait for more than 63 processes at once, and a pool refuses to start more than
# these. The default number of jobs exceeds it on a machine with more than 123 processors.
MAX_WINDOWS_WORKERS = 61


def install_close_once(connection):
    """Install a hook so only the first thread closes this pipe end."""
    lock = threading.Lock()
    close = connection._close
    closed = False

    def close_first():
        nonlocal closed
        with lock:
            if not closed:
                closed = True
                close()
    connection._close = close_first


def shutdown_after_failure(executor):
    """Shut down an executor whose workers were already terminated."""
    # A worker killed while writing its result leaves part of a message in the
    # result pipe, and the manager thread then waits in recv() for the rest.
    # Once the workers are dead, closing the parent's write end turns that wait
    # into EOF (unless another process still holds a copy). Only this thread
    # closes that end, here and in shutdown().
    executor._result_queue._writer.close()
    # Closing the parent's read end of the call queue makes a feeder thread
    # blocked on a full call pipe fail; Python 3.9 and 3.10 would otherwise
    # hang in the manager's broken-pool exit (gh-94777). CPython also closes
    # this end from the manager or the feeder thread, so run_tasks made the
    # close single-shot.
    executor._call_queue._reader.close()
    # Python 3.8's manager is a daemon thread that interpreter exit joins: if
    # it still cannot finish, abandon it rather than leave benchmark hanging.
    # Python 3.9+ cannot abandon its non-daemon manager, so shutdown waits.
    thread = getattr(executor, '_queue_management_thread', None)
    if thread is not None:
        with executor._shutdown_lock:
            executor._shutdown_thread = True
        executor._queue_management_thread_wakeup.wakeup()
        thread.join(MANAGER_STOP_SECONDS)
        if thread.is_alive():
            futures_process._threads_wakeups.pop(thread, None)
            return
    executor.shutdown(wait=True)


def run_tasks(function, args, n_jobs, initializer, initargs):
    if not args:
        return []
    # Eager startup must not create idle interpreters for a small selection.
    n_workers = min(n_jobs, len(args))
    if sys.platform == 'win32':
        n_workers = min(n_workers, MAX_WINDOWS_WORKERS)
    executor = ProcessPoolExecutor(max_workers=n_workers, mp_context=worker_context(),
                                   initializer=initializer, initargs=initargs)
    # Eager startup lets the manager observe every worker sentinel before a
    # task can kill a newly spawned worker. Python 3.8 already starts eagerly.
    if hasattr(executor, '_safe_to_dynamically_spawn_children'):
        executor._safe_to_dynamically_spawn_children = False
    # Before any thread can close it; Connection.close is not safe against a
    # concurrent close, which could hit a reused descriptor.
    install_close_once(executor._call_queue._reader)
    futures = {}
    owned = set()
    results = [None] * len(args)
    # The workers are started by the first submission. They know by this variable that they
    # are workers of this call (see reject_worker_bootstrap_call).
    previous_parent = os.environ.get(_WORKER_PARENT)
    os.environ[_WORKER_PARENT] = str(os.getpid())
    try:
        try:
            for index, arg in enumerate(args):
                future = executor.submit(function, *arg)
                futures[future] = index
                # Python 3.8 has no public executor termination API. Retain only
                # this executor's process handles, even if its manager later exits.
                owned.update((executor._processes or {}).values())
        finally:
            if previous_parent is None:
                os.environ.pop(_WORKER_PARENT, None)
            else:
                os.environ[_WORKER_PARENT] = previous_parent
        for future in as_completed(futures):
            results[futures[future]] = future.result()
    except BaseException:
        unguarded = False
        try:
            owned.update((executor._processes or {}).values())
            # Terminating the workers breaks the pool, and the manager then fails
            # every pending future. Cancelling them first would make CPython 3.8
            # to 3.11 raise InvalidStateError in the manager thread, which then
            # dies with a traceback. Never enumerate caller-owned children.
            for process in owned:
                if process.is_alive():
                    process.terminate()
            deadline = time.monotonic() + 5
            for process in owned:
                process.join(max(0, deadline - time.monotonic()))
            for process in owned:
                if process.is_alive():
                    process.kill()
            # The manager thread of the executor reaps the workers too: for a moment the status
            # of a worker that has ended can be unknown here (None) although it is being recorded.
            deadline = time.monotonic() + 2
            while any(process.exitcode is None for process in owned) and time.monotonic() < deadline:
                time.sleep(0.01)
            unguarded = any(process.exitcode == UNGUARDED_SCRIPT_EXIT for process in owned)
        finally:
            shutdown_after_failure(executor)
        if unguarded:
            # The workers stopped while they were importing the main script, because it calls
            # benchmark again. One error in the parent says so; the broken pool is its effect.
            raise UnguardedScriptError(
                'The script that calls benchmark runs the call again when it is imported. The problems are '
                'solved by worker processes (n_jobs > 1), which are started with the spawn method and import '
                'the script; without a guard every worker would run the whole benchmark again, so the workers '
                "stopped and nothing was solved. Protect the call with `if __name__ == '__main__':` (or use "
                'n_jobs=1).') from None
        raise
    executor.shutdown(wait=True)
    return results
