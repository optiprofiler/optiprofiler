"""The evaluations that a solver of a benchmark asks for: where they are answered, and when they are refused."""

import contextlib
import functools
import itertools
import os
import threading


class EvaluationElsewhereError(RuntimeError):
    """The functions that `benchmark` gives to a solver were called where an evaluation cannot be recorded."""


# The mark of a featured problem after its run.
_RUN_IS_OVER = ()
_RUN_NUMBERS = itertools.count()
# How long the end of a run waits for an evaluation that a thread of the solver has begun, in seconds.
_LAST_EVALUATION_SECONDS = 10.0


class QueryLock:
    """The lock of one problem. A copy, or a problem read from a pickle, gets a lock of its own."""

    def __init__(self):
        self._lock = threading.RLock()

    def __enter__(self):
        return self._lock.__enter__()

    def __exit__(self, *exception):
        return self._lock.__exit__(*exception)

    def __reduce__(self):
        return QueryLock, ()

    def wait_until_free(self, seconds):
        if self._lock.acquire(timeout=seconds):
            self._lock.release()


@contextlib.contextmanager
def recorded_run(owner):
    """
    Let the functions of `owner` answer the solver that is called in this context, and nobody else.

    The history and the budget belong to one object in one process. A solver that evaluates in
    other processes (`multiprocessing`, an option such as ``workers=2``) works on copies of it, so
    that all or a part of its evaluations would be missing and the run would look much
    better than it is. The object is therefore marked with its process and its identity, and a call
    that finds another process or another object is refused. A featured problem without a mark, as
    a user builds it, can be copied and evaluated anywhere.
    """
    # The number makes the mark unique: a solver may cache values under a hash of its function, which
    # is made from a pickle, and the next problem can have the same address.
    owner._home = (os.getpid(), id(owner), next(_RUN_NUMBERS))
    interrupted = False
    try:
        yield
    except (Exception, SystemExit):
        raise
    except BaseException:
        interrupted = True
        raise
    finally:
        # Threads that the solver leaves behind can evaluate no more. An evaluation that one of them
        # has begun is given time to end, so that the history does not change while it is read, and
        # so that a function that redirects the standard output (as those of S2MPJ do) restores it
        # now and not in the middle of a later run. Ctrl-C does not wait.
        owner._home = _RUN_IS_OVER
        if not interrupted:
            owner._query_lock.wait_until_free(_LAST_EVALUATION_SECONDS)


def refuse_unrecorded_evaluation(owner):
    # A problem from a pickle of an earlier version has no mark.
    home = owner.__dict__.get('_home')
    if home is None or home[:2] == (os.getpid(), id(owner)):
        return
    if home == _RUN_IS_OVER:
        raise EvaluationElsewhereError('The solver has returned, so its run is over and the functions of the problem '
                                       'are no longer evaluated.')
    raise EvaluationElsewhereError(
        'The functions that OptiProfiler gives to a solver were called in another process, or through a copy of '
        'them, where the evaluation cannot be recorded. Let the solver evaluate in the process in which it was '
        'called, and use the option n_jobs to use several processors.')


def recorded_query(method):
    """
    An evaluation that a solver asks for: refused where it could not be recorded (see `recorded_run`).

    The budget, the paired histories, the index of the random streams and the last values belong
    to the problem, and evaluations at the same time would mix them. Those that a solver asks for in
    several threads are therefore served one after the other.
    """
    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        # First without the lock: a forked process can inherit it locked.
        refuse_unrecorded_evaluation(self)
        with self.__dict__.setdefault('_query_lock', QueryLock()):
            # The run may have ended while this call was waiting.
            refuse_unrecorded_evaluation(self)
            return method(self, *args, **kwargs)
    return wrapper


def is_refused_evaluation(error):
    """Whether `error`, or an error that caused it, is the refusal of an evaluation."""
    seen = set()
    while error is not None and id(error) not in seen:
        if isinstance(error, EvaluationElsewhereError):
            return True
        seen.add(id(error))
        error = error.__cause__ or error.__context__
    return False
