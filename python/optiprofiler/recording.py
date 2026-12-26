"""The evaluations that a solver of a benchmark asks for: where they are answered, and when they are refused."""

import contextlib
import functools
import itertools
import os


class EvaluationElsewhereError(RuntimeError):
    """The functions that `benchmark` gives to a solver were called where an evaluation cannot be recorded."""


# The mark of a featured problem after its run.
_RUN_IS_OVER = ()
_RUN_NUMBERS = itertools.count()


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
    try:
        yield
    finally:
        owner._home = _RUN_IS_OVER


def _refuse_unrecorded_evaluation(owner):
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
    """An evaluation that a solver asks for: refused where it could not be recorded (see `recorded_run`)."""
    @functools.wraps(method)
    def wrapper(self, *args, **kwargs):
        _refuse_unrecorded_evaluation(self)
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
