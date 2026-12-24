import os
import re
import textwrap
from pathlib import Path
import numpy as np
from matplotlib.colors import is_color_like
from matplotlib.lines import Line2D
from pypdf import PdfWriter


from ._resources import available_memory, usable_processors
from .utils import FeatureName, ProfileOption, FeatureOption, ProblemOption, get_logger, print_log_message, shorten_log_message


def _is_positive_infinity(value):
    """Return whether *value* is a scalar positive infinity."""
    return (
        isinstance(value, (float, np.floating))
        and np.isinf(value)
        and value > 0
    )


def _custom_problem_library_names(custom_libs_path):
    """
    Return custom problem library names available under ``custom_libs_path``.

    ``custom_libs_path`` may be either a parent directory containing one or more
    library subdirectories, or the directory of a single custom library. Each
    library directory must contain ``<library_name>_tools.py``; OptiProfiler does
    not infer the library name from other ``*_tools.py`` files.
    """
    custom_libs_path = Path(custom_libs_path)
    if (custom_libs_path / f'{custom_libs_path.name}_tools.py').is_file():
        return [custom_libs_path.name]

    custom_libs_names = []
    for p in custom_libs_path.iterdir():
        if p.is_dir() and not p.name.startswith('.') and p.name != '__pycache__':
            if (p / f'{p.name}_tools.py').is_file():
                custom_libs_names.append(p.name)
    return custom_libs_names


def _custom_problem_library_dir(custom_libs_path, plib):
    """
    Return the explicit custom directory for ``plib`` if one is present.

    ``custom_libs_path`` may point either to a parent directory containing a
    ``plib`` subdirectory, or directly to the ``plib`` directory.  The function
    deliberately does not inspect tools files; callers can use this to reject a
    malformed custom directory before falling back to a built-in library with the
    same name.
    """
    custom_libs_path = Path(custom_libs_path)
    candidates = []
    if custom_libs_path.name == plib and custom_libs_path.is_dir():
        candidates.append(custom_libs_path)
    parent_candidate = custom_libs_path / plib
    if parent_candidate.is_dir():
        candidates.append(parent_candidate)

    resolved = []
    for candidate in candidates:
        candidate = candidate.resolve()
        if candidate not in resolved:
            resolved.append(candidate)
    if len(resolved) > 1:
        raise ValueError(
            f'The option {ProblemOption.CUSTOM_PROBLEM_LIBS_PATH} is ambiguous for '
            f'problem library "{plib}". It can point to either the parent directory '
            f'containing "{plib}" or the "{plib}" directory itself, but not both.'
        )
    return resolved[0] if resolved else None


# What a worker takes on small problems is about 0.2 GB; this leaves room for larger ones.
_MEMORY_OF_A_WORKER = 0.5e9


def _get_conservative_default_n_jobs():
    """
    Get a conservative default number of parallel jobs.
    """
    return default_n_jobs()[0]


def default_n_jobs():
    """
    The default number of parallel jobs, and what has made it smaller than usual (None if nothing).

    It is about half of the processors that this process may use: a batch system or a container
    often gives it a few processors of a large machine, and a worker for half of the machine
    would then share each of them with many others. Where the system tells the available memory,
    there is at most one worker for each 0.5 GB of it, so that the default does not exhaust the
    memory of a small container or of a shared machine.
    """
    def conservative(n_processors):
        return 1 if n_processors <= 1 else max(2, n_processors // 2)

    n_machine = os.cpu_count() or 1
    n_processors = usable_processors()
    n_jobs = conservative(n_processors)
    reasons = []
    if n_jobs < conservative(n_machine):
        reasons.append(f'this process may use {n_processors} of the {n_machine} processors')
    memory = available_memory()
    if memory is not None and memory // _MEMORY_OF_A_WORKER < n_jobs:
        n_jobs = max(1, int(memory // _MEMORY_OF_A_WORKER))
        reasons.append(f'{memory / 1e9:.1f} GB of memory are available')
    return n_jobs, ' and '.join(reasons) or None


def check_validity_problem_options(problem_options):
    """
    Check the validity of the problem options.
    """
    # Check custom_problem_libs_path first, as it affects plibs validation.
    custom_libs_path = None
    custom_libs_names = []
    if ProblemOption.CUSTOM_PROBLEM_LIBS_PATH in problem_options:
        custom_libs_path = problem_options[ProblemOption.CUSTOM_PROBLEM_LIBS_PATH]
        if custom_libs_path is not None:
            if not isinstance(custom_libs_path, (str, Path)):
                raise TypeError(f'Option {ProblemOption.CUSTOM_PROBLEM_LIBS_PATH} must be a string or a Path.')
            # Expand ~ to user's home directory before resolving.
            custom_libs_path = Path(custom_libs_path).expanduser().resolve()
            if not custom_libs_path.exists():
                raise ValueError(f'Option {ProblemOption.CUSTOM_PROBLEM_LIBS_PATH} path does not exist: {custom_libs_path}')
            if not custom_libs_path.is_dir():
                raise ValueError(f'Option {ProblemOption.CUSTOM_PROBLEM_LIBS_PATH} must be a directory: {custom_libs_path}')
            custom_libs_names = _custom_problem_library_names(custom_libs_path)
            # Store the resolved path back.
            problem_options[ProblemOption.CUSTOM_PROBLEM_LIBS_PATH] = custom_libs_path

    if ProblemOption.PLIBS in problem_options:
        if not isinstance(problem_options[ProblemOption.PLIBS], list):
            problem_options[ProblemOption.PLIBS] = [problem_options[ProblemOption.PLIBS]]
        mydir = Path(__file__).parent.resolve()
        problem_dir = Path(mydir, 'problem_libs').resolve()
        # Get built-in libraries (subdirectories that contain {name}_tools.py).
        builtin_libs_names = []
        for p in problem_dir.iterdir():
            if p.is_dir() and not p.name.startswith('.') and p.name != '__pycache__':
                tools_file = p / f'{p.name}_tools.py'
                if tools_file.exists():
                    builtin_libs_names.append(p.name)
        # All available libraries = builtin + custom.  If a custom path
        # explicitly contains a directory named like the requested library, that
        # directory must contain the strict tools filename; do not silently fall
        # back to a built-in library with the same name.
        all_available_libs = builtin_libs_names + custom_libs_names
        # Check if plibs is empty or any element is not str or not in available libraries
        if len(problem_options[ProblemOption.PLIBS]) == 0:
            raise ValueError(f'Option {ProblemOption.PLIBS} cannot be an empty list.')
        elif any(not isinstance(plib, str) for plib in problem_options[ProblemOption.PLIBS]):
            raise TypeError(f'Option {ProblemOption.PLIBS} must be a string or a list of strings.')
        if custom_libs_path is not None:
            for plib in problem_options[ProblemOption.PLIBS]:
                custom_library_dir = _custom_problem_library_dir(custom_libs_path, plib)
                if custom_library_dir is not None and not (custom_library_dir / f'{plib}_tools.py').is_file():
                    raise ValueError(
                        f'Option {ProblemOption.PLIBS} contains invalid problem libraries. '
                        f'The custom problem library "{plib}" at {custom_library_dir} must '
                        f'contain "{plib}_tools.py".'
                    )
        if any(plib not in all_available_libs for plib in problem_options[ProblemOption.PLIBS]):
            raise ValueError(
                f'Option {ProblemOption.PLIBS} contains invalid problem libraries. '
                f'Available libraries: {all_available_libs}. Note: custom problem libraries '
                'may be supplied by a parent directory or a direct library directory. Each '
                'library directory must contain "<library_name>_tools.py", where '
                '"<library_name>" is the name used in the option "plibs".'
            )

    if ProblemOption.PTYPE in problem_options:
        if not isinstance(problem_options[ProblemOption.PTYPE], str):
            raise TypeError(f'Option {ProblemOption.PTYPE} must be a string.')
        if len(problem_options[ProblemOption.PTYPE]) == 0:
            raise ValueError(f'Option {ProblemOption.PTYPE} cannot be an empty string.')
        if any(t not in 'ubln' for t in problem_options[ProblemOption.PTYPE]):
            raise ValueError(f"Option {ProblemOption.PTYPE} should be a string containing only the characters 'u', 'b', 'l', and 'n'.")

    if ProblemOption.MINDIM in problem_options:
        if isinstance(problem_options[ProblemOption.MINDIM], (float, np.floating)) and float(problem_options[ProblemOption.MINDIM]).is_integer():
            problem_options[ProblemOption.MINDIM] = int(problem_options[ProblemOption.MINDIM])
        if isinstance(problem_options[ProblemOption.MINDIM], np.integer):
            problem_options[ProblemOption.MINDIM] = int(problem_options[ProblemOption.MINDIM])
        if not isinstance(problem_options[ProblemOption.MINDIM], int):
            raise TypeError(f'Option {ProblemOption.MINDIM} must be an integer.')
        if problem_options[ProblemOption.MINDIM] < 1:
            raise ValueError(f'Option {ProblemOption.MINDIM} must be at least 1.')
    if ProblemOption.MAXDIM in problem_options:
        if not _is_positive_infinity(problem_options[ProblemOption.MAXDIM]):
            if isinstance(problem_options[ProblemOption.MAXDIM], (float, np.floating)) and float(problem_options[ProblemOption.MAXDIM]).is_integer():
                problem_options[ProblemOption.MAXDIM] = int(problem_options[ProblemOption.MAXDIM])
            if isinstance(problem_options[ProblemOption.MAXDIM], np.integer):
                problem_options[ProblemOption.MAXDIM] = int(problem_options[ProblemOption.MAXDIM])
            if not isinstance(problem_options[ProblemOption.MAXDIM], int):
                raise TypeError(f'Option {ProblemOption.MAXDIM} must be an integer or positive np.inf.')
            if problem_options[ProblemOption.MAXDIM] < 1:
                raise ValueError(f'Option {ProblemOption.MAXDIM} must be at least 1 or positive np.inf.')
    if ProblemOption.MINDIM in problem_options and ProblemOption.MAXDIM in problem_options:
        if problem_options[ProblemOption.MINDIM] > problem_options[ProblemOption.MAXDIM]:
            raise ValueError(f'Option {ProblemOption.MINDIM} cannot be larger than option {ProblemOption.MAXDIM}.')

    if ProblemOption.MINB in problem_options:
        if isinstance(problem_options[ProblemOption.MINB], (float, np.floating)) and float(problem_options[ProblemOption.MINB]).is_integer():
            problem_options[ProblemOption.MINB] = int(problem_options[ProblemOption.MINB])
        if isinstance(problem_options[ProblemOption.MINB], np.integer):
            problem_options[ProblemOption.MINB] = int(problem_options[ProblemOption.MINB])
        if not isinstance(problem_options[ProblemOption.MINB], int):
            raise TypeError(f'Option {ProblemOption.MINB} must be an integer.')
        if problem_options[ProblemOption.MINB] < 0:
            raise ValueError(f'Option {ProblemOption.MINB} must be nonnegative.')
    if ProblemOption.MAXB in problem_options:
        if not _is_positive_infinity(problem_options[ProblemOption.MAXB]):
            if isinstance(problem_options[ProblemOption.MAXB], (float, np.floating)) and float(problem_options[ProblemOption.MAXB]).is_integer():
                problem_options[ProblemOption.MAXB] = int(problem_options[ProblemOption.MAXB])
            if isinstance(problem_options[ProblemOption.MAXB], np.integer):
                problem_options[ProblemOption.MAXB] = int(problem_options[ProblemOption.MAXB])
            if not isinstance(problem_options[ProblemOption.MAXB], int):
                raise TypeError(f'Option {ProblemOption.MAXB} must be an integer or positive np.inf.')
            if problem_options[ProblemOption.MAXB] < 0:
                raise ValueError(f'Option {ProblemOption.MAXB} must be nonnegative or positive np.inf.')
    if ProblemOption.MINB in problem_options and ProblemOption.MAXB in problem_options:
        if problem_options[ProblemOption.MINB] > problem_options[ProblemOption.MAXB]:
            raise ValueError(f'Option {ProblemOption.MINB} cannot be larger than option {ProblemOption.MAXB}.')

    if ProblemOption.MINLCON in problem_options:
        if isinstance(problem_options[ProblemOption.MINLCON], (float, np.floating)) and float(problem_options[ProblemOption.MINLCON]).is_integer():
            problem_options[ProblemOption.MINLCON] = int(problem_options[ProblemOption.MINLCON])
        if isinstance(problem_options[ProblemOption.MINLCON], np.integer):
            problem_options[ProblemOption.MINLCON] = int(problem_options[ProblemOption.MINLCON])
        if not isinstance(problem_options[ProblemOption.MINLCON], int):
            raise TypeError(f'Option {ProblemOption.MINLCON} must be an integer.')
        if problem_options[ProblemOption.MINLCON] < 0:
            raise ValueError(f'Option {ProblemOption.MINLCON} must be nonnegative.')
    if ProblemOption.MAXLCON in problem_options:
        if not _is_positive_infinity(problem_options[ProblemOption.MAXLCON]):
            if isinstance(problem_options[ProblemOption.MAXLCON], (float, np.floating)) and float(problem_options[ProblemOption.MAXLCON]).is_integer():
                problem_options[ProblemOption.MAXLCON] = int(problem_options[ProblemOption.MAXLCON])
            if isinstance(problem_options[ProblemOption.MAXLCON], np.integer):
                problem_options[ProblemOption.MAXLCON] = int(problem_options[ProblemOption.MAXLCON])
            if not isinstance(problem_options[ProblemOption.MAXLCON], int):
                raise TypeError(f'Option {ProblemOption.MAXLCON} must be an integer or positive np.inf.')
            if problem_options[ProblemOption.MAXLCON] < 0:
                raise ValueError(f'Option {ProblemOption.MAXLCON} must be nonnegative or positive np.inf.')
    if ProblemOption.MINLCON in problem_options and ProblemOption.MAXLCON in problem_options:
        if problem_options[ProblemOption.MINLCON] > problem_options[ProblemOption.MAXLCON]:
            raise ValueError(f'Option {ProblemOption.MINLCON} cannot be larger than option {ProblemOption.MAXLCON}.')

    if ProblemOption.MINNLCON in problem_options:
        if isinstance(problem_options[ProblemOption.MINNLCON], (float, np.floating)) and float(problem_options[ProblemOption.MINNLCON]).is_integer():
            problem_options[ProblemOption.MINNLCON] = int(problem_options[ProblemOption.MINNLCON])
        if isinstance(problem_options[ProblemOption.MINNLCON], np.integer):
            problem_options[ProblemOption.MINNLCON] = int(problem_options[ProblemOption.MINNLCON])
        if not isinstance(problem_options[ProblemOption.MINNLCON], int):
            raise TypeError(f'Option {ProblemOption.MINNLCON} must be an integer.')
        if problem_options[ProblemOption.MINNLCON] < 0:
            raise ValueError(f'Option {ProblemOption.MINNLCON} must be nonnegative.')
    if ProblemOption.MAXNLCON in problem_options:
        if not _is_positive_infinity(problem_options[ProblemOption.MAXNLCON]):
            if isinstance(problem_options[ProblemOption.MAXNLCON], (float, np.floating)) and float(problem_options[ProblemOption.MAXNLCON]).is_integer():
                problem_options[ProblemOption.MAXNLCON] = int(problem_options[ProblemOption.MAXNLCON])
            if isinstance(problem_options[ProblemOption.MAXNLCON], np.integer):
                problem_options[ProblemOption.MAXNLCON] = int(problem_options[ProblemOption.MAXNLCON])
            if not isinstance(problem_options[ProblemOption.MAXNLCON], int):
                raise TypeError(f'Option {ProblemOption.MAXNLCON} must be an integer or positive np.inf.')
            if problem_options[ProblemOption.MAXNLCON] < 0:
                raise ValueError(f'Option {ProblemOption.MAXNLCON} must be nonnegative or positive np.inf.')
    if ProblemOption.MINNLCON in problem_options and ProblemOption.MAXNLCON in problem_options:
        if problem_options[ProblemOption.MINNLCON] > problem_options[ProblemOption.MAXNLCON]:
            raise ValueError(f'Option {ProblemOption.MINNLCON} cannot be larger than option {ProblemOption.MAXNLCON}.')

    if ProblemOption.MINCON in problem_options:
        if isinstance(problem_options[ProblemOption.MINCON], (float, np.floating)) and float(problem_options[ProblemOption.MINCON]).is_integer():
            problem_options[ProblemOption.MINCON] = int(problem_options[ProblemOption.MINCON])
        if isinstance(problem_options[ProblemOption.MINCON], np.integer):
            problem_options[ProblemOption.MINCON] = int(problem_options[ProblemOption.MINCON])
        if not isinstance(problem_options[ProblemOption.MINCON], int):
            raise TypeError(f'Option {ProblemOption.MINCON} must be an integer.')
        if problem_options[ProblemOption.MINCON] < 0:
            raise ValueError(f'Option {ProblemOption.MINCON} must be nonnegative.')
    if ProblemOption.MAXCON in problem_options:
        if not _is_positive_infinity(problem_options[ProblemOption.MAXCON]):
            if isinstance(problem_options[ProblemOption.MAXCON], (float, np.floating)) and float(problem_options[ProblemOption.MAXCON]).is_integer():
                problem_options[ProblemOption.MAXCON] = int(problem_options[ProblemOption.MAXCON])
            if isinstance(problem_options[ProblemOption.MAXCON], np.integer):
                problem_options[ProblemOption.MAXCON] = int(problem_options[ProblemOption.MAXCON])
            if not isinstance(problem_options[ProblemOption.MAXCON], int):
                raise TypeError(f'Option {ProblemOption.MAXCON} must be an integer or positive np.inf.')
            if problem_options[ProblemOption.MAXCON] < 0:
                raise ValueError(f'Option {ProblemOption.MAXCON} must be nonnegative or positive np.inf.')
    if ProblemOption.MINCON in problem_options and ProblemOption.MAXCON in problem_options:
        if problem_options[ProblemOption.MINCON] > problem_options[ProblemOption.MAXCON]:
            raise ValueError(f'Option {ProblemOption.MINCON} cannot be larger than option {ProblemOption.MAXCON}.')

    if ProblemOption.EXCLUDELIST in problem_options:
        if not isinstance(problem_options[ProblemOption.EXCLUDELIST], list):
            problem_options[ProblemOption.EXCLUDELIST] = [problem_options[ProblemOption.EXCLUDELIST]]
        if any(not isinstance(name, str) for name in problem_options[ProblemOption.EXCLUDELIST]):
            raise TypeError(f'Option {ProblemOption.EXCLUDELIST} must be a string or a list of strings.')

    if ProblemOption.PROBLEM_NAMES in problem_options:
        if not isinstance(problem_options[ProblemOption.PROBLEM_NAMES], list):
            problem_options[ProblemOption.PROBLEM_NAMES] = [problem_options[ProblemOption.PROBLEM_NAMES]]
        if any(not isinstance(name, str) for name in problem_options[ProblemOption.PROBLEM_NAMES]):
            raise TypeError(f'Option {ProblemOption.PROBLEM_NAMES} must be a string or a list of strings.')

    return problem_options


def check_validity_profile_options(solvers, profile_options):
    """
    Check the validity of the profile options.
    """
    if ProfileOption.N_JOBS in profile_options:
        if isinstance(profile_options[ProfileOption.N_JOBS], (float, np.floating)) and float(profile_options[ProfileOption.N_JOBS]).is_integer():
            profile_options[ProfileOption.N_JOBS] = int(profile_options[ProfileOption.N_JOBS])
        if isinstance(profile_options[ProfileOption.N_JOBS], np.integer):
            profile_options[ProfileOption.N_JOBS] = int(profile_options[ProfileOption.N_JOBS])
        if not isinstance(profile_options[ProfileOption.N_JOBS], int):
            raise TypeError(f'Option {ProfileOption.N_JOBS} must be an integer.')
        if profile_options[ProfileOption.N_JOBS] < 1:
            profile_options[ProfileOption.N_JOBS] = 1
            print_log_message('WARNING', f'Option {ProfileOption.N_JOBS} is set to 1 because it cannot be smaller than 1.')

    if ProfileOption.SEED in profile_options:
        if isinstance(profile_options[ProfileOption.SEED], (float, np.floating)) and float(profile_options[ProfileOption.SEED]).is_integer():
            profile_options[ProfileOption.SEED] = int(profile_options[ProfileOption.SEED])
        if isinstance(profile_options[ProfileOption.SEED], np.integer):
            profile_options[ProfileOption.SEED] = int(profile_options[ProfileOption.SEED])
        if not isinstance(profile_options[ProfileOption.SEED], int):
            raise TypeError(f'Option {ProfileOption.SEED} must be an integer.')
        if profile_options[ProfileOption.SEED] < 0:
            raise ValueError(f'Option {ProfileOption.SEED} must be nonnegative.')

    if ProfileOption.BENCHMARK_ID in profile_options:
        if not isinstance(profile_options[ProfileOption.BENCHMARK_ID], str):
            raise TypeError(f'Option {ProfileOption.BENCHMARK_ID} must be a string.')
        if len(profile_options[ProfileOption.BENCHMARK_ID]) == 0:
            raise ValueError(f'Option {ProfileOption.BENCHMARK_ID} cannot be an empty string.')
        if not re.fullmatch(r'[a-zA-Z0-9_.-]+', profile_options[ProfileOption.BENCHMARK_ID]):
            raise ValueError(f"Option {ProfileOption.BENCHMARK_ID} should be a string satisfying the strict file name requirements (only containing letters, numbers, underscores, hyphens, and dots).")

    if ProfileOption.SOLVER_NAMES in profile_options:
        if not isinstance(profile_options[ProfileOption.SOLVER_NAMES], list):
            raise TypeError(f'Option {ProfileOption.SOLVER_NAMES} must be a list of strings.')
        # When loading saved results, `solvers` is None and the effective solver
        # count is only known after the load; the length check is then deferred
        # to `check_post_load_profile_options`.
        if solvers is not None and len(profile_options[ProfileOption.SOLVER_NAMES]) != len(solvers):
            raise ValueError(f'Option {ProfileOption.SOLVER_NAMES} must have the same length as the number of solvers ({len(solvers)}).')
        if any(not isinstance(name, str) for name in profile_options[ProfileOption.SOLVER_NAMES]):
            raise TypeError(f'Option {ProfileOption.SOLVER_NAMES} must be a list of strings.')
        # Two solvers with one name cannot be told apart in the legends, in the report or in
        # the saved data.
        names = profile_options[ProfileOption.SOLVER_NAMES]
        repeated = list(dict.fromkeys(name for name in names if names.count(name) > 1))
        if repeated:
            raise ValueError(f'Option {ProfileOption.SOLVER_NAMES.value} must give each solver a different name, but '
                             + ', '.join(repr(name) for name in repeated) + (' is' if len(repeated) == 1 else ' are')
                             + ' given more than once.')

    if ProfileOption.SOLVER_ISRAND in profile_options:
        if not isinstance(profile_options[ProfileOption.SOLVER_ISRAND], list):
            raise TypeError(f'Option {ProfileOption.SOLVER_ISRAND} must be a list of booleans.')
        if solvers is not None and len(profile_options[ProfileOption.SOLVER_ISRAND]) != len(solvers):
            raise ValueError(f'Option {ProfileOption.SOLVER_ISRAND} must have the same length as the number of solvers ({len(solvers)}).')
        if any(not isinstance(isrand, bool) for isrand in profile_options[ProfileOption.SOLVER_ISRAND]):
            raise TypeError(f'Option {ProfileOption.SOLVER_ISRAND} must be a list of booleans.')

    if ProfileOption.FEATURE_STAMP in profile_options:
        if not isinstance(profile_options[ProfileOption.FEATURE_STAMP], str):
            raise TypeError(f'Option {ProfileOption.FEATURE_STAMP} must be a string.')
        if len(profile_options[ProfileOption.FEATURE_STAMP]) == 0:
            raise ValueError(f'Option {ProfileOption.FEATURE_STAMP} cannot be an empty string.')
        if not re.fullmatch(r'[a-zA-Z0-9_.-]+', profile_options[ProfileOption.FEATURE_STAMP]):
            raise ValueError(f"Option {ProfileOption.FEATURE_STAMP} should be a string satisfying the strict file name requirements (only containing letters, numbers, underscores, hyphens, and dots).")

    if ProfileOption.ERRORBAR_TYPE in profile_options:
        if not isinstance(profile_options[ProfileOption.ERRORBAR_TYPE], str):
            raise TypeError(f'Option {ProfileOption.ERRORBAR_TYPE} must be a string.')
        if profile_options[ProfileOption.ERRORBAR_TYPE] not in ['minmax', 'meanstd']:
            raise ValueError(f"Option {ProfileOption.ERRORBAR_TYPE} must be 'minmax' or 'meanstd'.")
        
    if ProfileOption.HIST_AGGREGATION in profile_options:
        if not isinstance(profile_options[ProfileOption.HIST_AGGREGATION], str):
            raise TypeError(f'Option {ProfileOption.HIST_AGGREGATION} must be a string.')
        if profile_options[ProfileOption.HIST_AGGREGATION] not in ['min', 'mean', 'max']:
            raise ValueError(f"Option {ProfileOption.HIST_AGGREGATION} must be 'min', 'mean', or 'max'.")

    if ProfileOption.SAVEPATH in profile_options:
        if not isinstance(profile_options[ProfileOption.SAVEPATH], str):
            raise TypeError(f'Option {ProfileOption.SAVEPATH} must be a string.')
        if len(profile_options[ProfileOption.SAVEPATH]) == 0:
            raise ValueError(f'Option {ProfileOption.SAVEPATH} cannot be an empty string.')
        expanded_path = Path(profile_options[ProfileOption.SAVEPATH]).expanduser().resolve()
        profile_options[ProfileOption.SAVEPATH] = str(expanded_path)
        if not expanded_path.exists():
            try:
                expanded_path.mkdir(parents=True, exist_ok=True)
            except Exception as exc:
                raise ValueError(f'Option {ProfileOption.SAVEPATH} is not a valid path and cannot be created: {exc}.') from exc

    if ProfileOption.MAX_TOL_ORDER in profile_options:
        if isinstance(profile_options[ProfileOption.MAX_TOL_ORDER], (float, np.floating)) and float(profile_options[ProfileOption.MAX_TOL_ORDER]).is_integer():
            profile_options[ProfileOption.MAX_TOL_ORDER] = int(profile_options[ProfileOption.MAX_TOL_ORDER])
        if isinstance(profile_options[ProfileOption.MAX_TOL_ORDER], np.integer):
            profile_options[ProfileOption.MAX_TOL_ORDER] = int(profile_options[ProfileOption.MAX_TOL_ORDER])
        if not isinstance(profile_options[ProfileOption.MAX_TOL_ORDER], int):
            raise TypeError(f'Option {ProfileOption.MAX_TOL_ORDER} must be an integer.')
        if profile_options[ProfileOption.MAX_TOL_ORDER] <= 0 or profile_options[ProfileOption.MAX_TOL_ORDER] > 16:
            raise ValueError(f'Option {ProfileOption.MAX_TOL_ORDER} must be a positive integer not larger than 16.')

    if ProfileOption.MAX_EVAL_FACTOR in profile_options:
        if not isinstance(profile_options[ProfileOption.MAX_EVAL_FACTOR], (float, int)):
            raise TypeError(f'Option {ProfileOption.MAX_EVAL_FACTOR} must be a float or an integer.')
        if not profile_options[ProfileOption.MAX_EVAL_FACTOR] > 0 or not np.isfinite(profile_options[ProfileOption.MAX_EVAL_FACTOR]):
            raise ValueError(f'Option {ProfileOption.MAX_EVAL_FACTOR} must be positive and finite.')

    if ProfileOption.MERIT_FUN in profile_options:
        if not callable(profile_options[ProfileOption.MERIT_FUN]):
            raise TypeError(f'Option {ProfileOption.MERIT_FUN} must be a callable function.')

    if ProfileOption.PROJECT_X0 in profile_options:
        if not isinstance(profile_options[ProfileOption.PROJECT_X0], bool):
            raise TypeError(f'Option {ProfileOption.PROJECT_X0} must be a boolean.')

    if ProfileOption.RUN_PLAIN in profile_options:
        if not isinstance(profile_options[ProfileOption.RUN_PLAIN], bool):
            raise TypeError(f'Option {ProfileOption.RUN_PLAIN} must be a boolean.')

    if ProfileOption.SCORE_ONLY in profile_options:
        if not isinstance(profile_options[ProfileOption.SCORE_ONLY], bool):
            raise TypeError(f'Option {ProfileOption.SCORE_ONLY} must be a boolean.')

    if ProfileOption.DRAW_HIST_PLOTS in profile_options:
        if not isinstance(profile_options[ProfileOption.DRAW_HIST_PLOTS], str):
            raise TypeError(f'Option {ProfileOption.DRAW_HIST_PLOTS} must be a string.')
        valid_modes = ['none', 'parallel', 'sequential']
        if profile_options[ProfileOption.DRAW_HIST_PLOTS] not in valid_modes:
            raise ValueError(f"Option {ProfileOption.DRAW_HIST_PLOTS} must be 'none', 'parallel', or 'sequential'.")

    if ProfileOption.SUMMARIZE_PERFORMANCE_PROFILES in profile_options:
        if not isinstance(profile_options[ProfileOption.SUMMARIZE_PERFORMANCE_PROFILES], bool):
            raise TypeError(f'Option {ProfileOption.SUMMARIZE_PERFORMANCE_PROFILES} must be a boolean.')

    if ProfileOption.SUMMARIZE_DATA_PROFILES in profile_options:
        if not isinstance(profile_options[ProfileOption.SUMMARIZE_DATA_PROFILES], bool):
            raise TypeError(f'Option {ProfileOption.SUMMARIZE_DATA_PROFILES} must be a boolean.')

    if ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES in profile_options:
        if not isinstance(profile_options[ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES], bool):
            raise TypeError(f'Option {ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES} must be a boolean.')
        # When loading saved results, `solvers` is None; the two-solver check is
        # deferred to `check_post_load_profile_options`, which knows the final
        # effective solver count after `solvers_to_load` is applied.
        if profile_options[ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES] and solvers is not None:
            if len(solvers) != 2:
                print_log_message('WARNING', 'The log-ratio profiles are available only when there are exactly two solvers. We will not generate the log-ratio profiles.')
                profile_options[ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES] = False

    if ProfileOption.SUMMARIZE_OUTPUT_BASED_PROFILES in profile_options:
        if not isinstance(profile_options[ProfileOption.SUMMARIZE_OUTPUT_BASED_PROFILES], bool):
            raise TypeError(f'Option {ProfileOption.SUMMARIZE_OUTPUT_BASED_PROFILES} must be a boolean.')

    if ProfileOption.SILENT in profile_options:
        if not isinstance(profile_options[ProfileOption.SILENT], bool):
            raise TypeError(f'Option {ProfileOption.SILENT} must be a boolean.')

    if ProfileOption.SOLVER_VERBOSE in profile_options:
        if isinstance(profile_options[ProfileOption.SOLVER_VERBOSE], (float, np.floating)) and float(profile_options[ProfileOption.SOLVER_VERBOSE]).is_integer():
            profile_options[ProfileOption.SOLVER_VERBOSE] = int(profile_options[ProfileOption.SOLVER_VERBOSE])
        if isinstance(profile_options[ProfileOption.SOLVER_VERBOSE], np.integer):
            profile_options[ProfileOption.SOLVER_VERBOSE] = int(profile_options[ProfileOption.SOLVER_VERBOSE])
        if not isinstance(profile_options[ProfileOption.SOLVER_VERBOSE], int):
            raise TypeError(f'Option {ProfileOption.SOLVER_VERBOSE} must be 0, 1, or 2.')
        if profile_options[ProfileOption.SOLVER_VERBOSE] < 0 or profile_options[ProfileOption.SOLVER_VERBOSE] > 2:
            raise ValueError(f'Option {ProfileOption.SOLVER_VERBOSE} must be 0, 1, or 2.')
        if ProfileOption.SILENT in profile_options and profile_options[ProfileOption.SILENT]:
            if profile_options[ProfileOption.SOLVER_VERBOSE] == 2:
                print_log_message('WARNING', f'Option {ProfileOption.SOLVER_VERBOSE} is set to 1 because option {ProfileOption.SILENT} is True.')
                profile_options[ProfileOption.SOLVER_VERBOSE] = 1
            elif profile_options[ProfileOption.SOLVER_VERBOSE] == 1:
                print_log_message('WARNING', f'Option {ProfileOption.SOLVER_VERBOSE} is set to 0 because option {ProfileOption.SILENT} is True.')
                profile_options[ProfileOption.SOLVER_VERBOSE] = 0

    if ProfileOption.SEMILOGX in profile_options:
        if not isinstance(profile_options[ProfileOption.SEMILOGX], bool):
            raise TypeError(f'Option {ProfileOption.SEMILOGX} must be a boolean.')

    if ProfileOption.NORMALIZED_SCORES in profile_options:
        if not isinstance(profile_options[ProfileOption.NORMALIZED_SCORES], bool):
            raise TypeError(f'Option {ProfileOption.NORMALIZED_SCORES} must be a boolean.')

    if ProfileOption.SCORE_WEIGHT_FUN in profile_options:
        if not callable(profile_options[ProfileOption.SCORE_WEIGHT_FUN]):
            raise TypeError(f'Option {ProfileOption.SCORE_WEIGHT_FUN} must be a callable function.')

    if ProfileOption.SCORE_FUN in profile_options:
        if not callable(profile_options[ProfileOption.SCORE_FUN]):
            raise TypeError(f'Option {ProfileOption.SCORE_FUN} must be a callable function.')

    if ProfileOption.LOAD in profile_options:
        if not isinstance(profile_options[ProfileOption.LOAD], str) and profile_options[ProfileOption.LOAD] is not None:
            raise TypeError(f'Option {ProfileOption.LOAD} must be a string or None.')
        if isinstance(profile_options[ProfileOption.LOAD], str):
            if len(profile_options[ProfileOption.LOAD]) == 0:
                profile_options[ProfileOption.LOAD] = None

    if ProfileOption.SOLVERS_TO_LOAD in profile_options:
        if ProfileOption.LOAD not in profile_options or ProfileOption.LOAD is None:
            raise ValueError(f'Option {ProfileOption.SOLVERS_TO_LOAD} cannot be used if option {ProfileOption.LOAD} is not set or is None.')
        if not isinstance(profile_options[ProfileOption.SOLVERS_TO_LOAD], list):
            raise TypeError(f'Option {ProfileOption.SOLVERS_TO_LOAD} must be a list of integers.')
        if len(profile_options[ProfileOption.SOLVERS_TO_LOAD]) < 2:
            raise ValueError(f'Option {ProfileOption.SOLVERS_TO_LOAD} must contain at least two indices since at least two solvers are needed for a comparison.')
        if ProfileOption.SOLVER_NAMES in profile_options:
            if len(profile_options[ProfileOption.SOLVERS_TO_LOAD]) != len(profile_options[ProfileOption.SOLVER_NAMES]):
                raise ValueError(f'Option {ProfileOption.SOLVERS_TO_LOAD} must have the same length as option {ProfileOption.SOLVER_NAMES} ({len(profile_options[ProfileOption.SOLVER_NAMES])}).')
        for i in range(len(profile_options[ProfileOption.SOLVERS_TO_LOAD])):
            if isinstance(profile_options[ProfileOption.SOLVERS_TO_LOAD][i], (float, np.floating)) and float(profile_options[ProfileOption.SOLVERS_TO_LOAD][i]).is_integer():
                profile_options[ProfileOption.SOLVERS_TO_LOAD][i] = int(profile_options[ProfileOption.SOLVERS_TO_LOAD][i])
            if isinstance(profile_options[ProfileOption.SOLVERS_TO_LOAD][i], np.integer):
                profile_options[ProfileOption.SOLVERS_TO_LOAD][i] = int(profile_options[ProfileOption.SOLVERS_TO_LOAD][i])
            if not isinstance(profile_options[ProfileOption.SOLVERS_TO_LOAD][i], int):
                raise TypeError(f'All elements of option {ProfileOption.SOLVERS_TO_LOAD} must be integers.')
            if profile_options[ProfileOption.SOLVERS_TO_LOAD][i] < 0:
                raise ValueError(f'All elements of option {ProfileOption.SOLVERS_TO_LOAD} must be nonnegative.')
            if profile_options[ProfileOption.SOLVERS_TO_LOAD].count(profile_options[ProfileOption.SOLVERS_TO_LOAD][i]) > 1:
                raise ValueError(f'All elements of option {ProfileOption.SOLVERS_TO_LOAD} must be different.')

    if ProfileOption.LINE_COLORS in profile_options:
        if not isinstance(profile_options[ProfileOption.LINE_COLORS], list):
            profile_options[ProfileOption.LINE_COLORS] = [profile_options[ProfileOption.LINE_COLORS]]
        if len(profile_options[ProfileOption.LINE_COLORS]) == 0:
            raise ValueError(f'Option {ProfileOption.LINE_COLORS} cannot be an empty list.')
        for i in range(len(profile_options[ProfileOption.LINE_COLORS])):
            if not is_color_like(profile_options[ProfileOption.LINE_COLORS][i]):
                    raise ValueError(f'All string elements of option {ProfileOption.LINE_COLORS} must be valid matplotlib colors.')

    if ProfileOption.LINE_STYLES in profile_options:
        if not isinstance(profile_options[ProfileOption.LINE_STYLES], list):
            profile_options[ProfileOption.LINE_STYLES] = [profile_options[ProfileOption.LINE_STYLES]]
        if len(profile_options[ProfileOption.LINE_STYLES]) == 0:
            raise ValueError(f'Option {ProfileOption.LINE_STYLES} cannot be an empty list.')
        def is_valid_linestyle(style):
            try:
                # Validate the rendered property without creating a GUI figure
                # or drawing into (and closing) the caller's current axes.
                Line2D([], [], linestyle=style)
                return True
            except Exception:
                return False
        for i in range(len(profile_options[ProfileOption.LINE_STYLES])):
            if not is_valid_linestyle(profile_options[ProfileOption.LINE_STYLES][i]):
                raise ValueError(f'All elements of option {ProfileOption.LINE_STYLES} must be valid matplotlib line styles.')

    if ProfileOption.LINE_WIDTHS in profile_options:
        if not isinstance(profile_options[ProfileOption.LINE_WIDTHS], list):
            profile_options[ProfileOption.LINE_WIDTHS] = [profile_options[ProfileOption.LINE_WIDTHS]]
        if len(profile_options[ProfileOption.LINE_WIDTHS]) == 0:
            raise ValueError(f'Option {ProfileOption.LINE_WIDTHS} cannot be an empty list.')
        for i in range(len(profile_options[ProfileOption.LINE_WIDTHS])):
            if not isinstance(profile_options[ProfileOption.LINE_WIDTHS][i], (float, int)):
                raise TypeError(f'All elements of option {ProfileOption.LINE_WIDTHS} must be floats or integers.')
            if profile_options[ProfileOption.LINE_WIDTHS][i] <= 0:
                raise ValueError(f'All elements of option {ProfileOption.LINE_WIDTHS} must be positive.')

    if ProfileOption.BAR_COLORS in profile_options:
        if not isinstance(profile_options[ProfileOption.BAR_COLORS], list):
            profile_options[ProfileOption.BAR_COLORS] = [profile_options[ProfileOption.BAR_COLORS]]
        if len(profile_options[ProfileOption.BAR_COLORS]) == 0:
            raise ValueError(f'Option {ProfileOption.BAR_COLORS} cannot be an empty list.')
        for i in range(len(profile_options[ProfileOption.BAR_COLORS])):
            if not is_color_like(profile_options[ProfileOption.BAR_COLORS][i]):
                    raise ValueError(f'All string elements of option {ProfileOption.BAR_COLORS} must be valid matplotlib colors.')

    if ProfileOption.XLABEL_PERFORMANCE_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.XLABEL_PERFORMANCE_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.XLABEL_PERFORMANCE_PROFILE} must be a string.')

    if ProfileOption.YLABEL_PERFORMANCE_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.YLABEL_PERFORMANCE_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.YLABEL_PERFORMANCE_PROFILE} must be a string.')

    if ProfileOption.XLABEL_DATA_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.XLABEL_DATA_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.XLABEL_DATA_PROFILE} must be a string.')

    if ProfileOption.YLABEL_DATA_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.YLABEL_DATA_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.YLABEL_DATA_PROFILE} must be a string.')

    if ProfileOption.XLABEL_LOG_RATIO_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.XLABEL_LOG_RATIO_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.XLABEL_LOG_RATIO_PROFILE} must be a string.')

    if ProfileOption.YLABEL_LOG_RATIO_PROFILE in profile_options:
        if not isinstance(profile_options[ProfileOption.YLABEL_LOG_RATIO_PROFILE], str):
            raise TypeError(f'Option {ProfileOption.YLABEL_LOG_RATIO_PROFILE} must be a string.')

    return profile_options


def check_post_load_profile_options(n_solvers, profile_options):
    """
    Finish the solver-count-dependent option checks that were deferred by
    `check_validity_profile_options` because the results were loaded from disk
    (`solvers` was None there). `n_solvers` is the final effective solver count
    after the 'load' and 'solvers_to_load' options have been applied.
    """
    if ProfileOption.SOLVER_NAMES in profile_options:
        if len(profile_options[ProfileOption.SOLVER_NAMES]) != n_solvers:
            raise ValueError(f'Option {ProfileOption.SOLVER_NAMES} must have the same length as the number of loaded solvers ({n_solvers}).')

    if ProfileOption.SOLVER_ISRAND in profile_options:
        if len(profile_options[ProfileOption.SOLVER_ISRAND]) != n_solvers:
            raise ValueError(f'Option {ProfileOption.SOLVER_ISRAND} must have the same length as the number of loaded solvers ({n_solvers}).')

    if profile_options.get(ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES, False) and n_solvers != 2:
        print_log_message('WARNING', 'The log-ratio profiles are available only when there are exactly two solvers. We will not generate the log-ratio profiles.')
        profile_options[ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES] = False

    return profile_options


def get_default_problem_options(problem_options):
    """
    Get the default problem options.
    """
    problem_options.setdefault(ProblemOption.PLIBS.value, ['s2mpj'])
    problem_options.setdefault(ProblemOption.PTYPE.value, 'u')
    problem_options.setdefault(ProblemOption.MINDIM.value, 1)
    problem_options.setdefault(ProblemOption.MAXDIM.value, problem_options[ProblemOption.MINDIM] + 1)
    problem_options.setdefault(ProblemOption.MINB.value, 0)
    problem_options.setdefault(ProblemOption.MAXB.value, problem_options[ProblemOption.MINB] + 10)
    problem_options.setdefault(ProblemOption.MINLCON.value, 0)
    problem_options.setdefault(ProblemOption.MAXLCON.value, problem_options[ProblemOption.MINLCON] + 10)
    problem_options.setdefault(ProblemOption.MINNLCON.value, 0)
    problem_options.setdefault(ProblemOption.MAXNLCON.value, problem_options[ProblemOption.MINNLCON] + 10)
    problem_options.setdefault(ProblemOption.MINCON.value, min(problem_options[ProblemOption.MINLCON], problem_options[ProblemOption.MINNLCON]))
    problem_options.setdefault(ProblemOption.MAXCON.value, max(problem_options[ProblemOption.MAXLCON], problem_options[ProblemOption.MAXNLCON]))
    problem_options.setdefault(ProblemOption.PROBLEM_NAMES.value, [])
    problem_options.setdefault(ProblemOption.EXCLUDELIST.value, [])

    return problem_options


def _default_score_weight_fun(x):
    return 1

def _default_score_fun(x):
    return np.mean(x[:, :, 0, 0], axis=1)

def get_default_profile_options(solvers, feature, profile_options):
    """
    Get the default profile options.
    """
    # Remember whether the user explicitly chose a history-plot mode; the
    # conflict resolution below must not override an explicit choice.
    user_draw_hist_plots = profile_options.get(ProfileOption.DRAW_HIST_PLOTS.value)
    # Use a conservative default instead of all available workers.
    profile_options.setdefault(ProfileOption.N_JOBS.value, _get_conservative_default_n_jobs())
    profile_options.setdefault(ProfileOption.SEED.value, 0)
    profile_options.setdefault(ProfileOption.BENCHMARK_ID.value, 'out')
    if solvers is not None:
        profile_options.setdefault(ProfileOption.SOLVER_NAMES.value, [getattr(s, '__name__', f'Solver {i+1}') for i, s in enumerate(solvers)])
        profile_options.setdefault(ProfileOption.SOLVER_ISRAND.value, [False for _ in solvers])
    else:
        profile_options.setdefault(ProfileOption.SOLVER_NAMES.value, [])
        profile_options.setdefault(ProfileOption.SOLVER_ISRAND.value, [])
    profile_options.setdefault(ProfileOption.FEATURE_STAMP, _get_default_feature_stamp(feature))
    profile_options.setdefault(ProfileOption.ERRORBAR_TYPE.value, 'minmax')
    profile_options.setdefault(ProfileOption.HIST_AGGREGATION.value, 'min')
    profile_options.setdefault(ProfileOption.SAVEPATH.value, str(Path('.').expanduser().resolve()))
    profile_options.setdefault(ProfileOption.MAX_TOL_ORDER.value, 10)
    profile_options.setdefault(ProfileOption.MAX_EVAL_FACTOR.value, 500)
    profile_options.setdefault(ProfileOption.MERIT_FUN.value, _default_merit)
    profile_options.setdefault(ProfileOption.PROJECT_X0.value, False)
    profile_options.setdefault(ProfileOption.RUN_PLAIN.value, False)
    profile_options.setdefault(ProfileOption.SCORE_ONLY.value, False)
    profile_options.setdefault(ProfileOption.DRAW_HIST_PLOTS.value, 'parallel')
    profile_options.setdefault(ProfileOption.SUMMARIZE_PERFORMANCE_PROFILES.value, True)
    profile_options.setdefault(ProfileOption.SUMMARIZE_DATA_PROFILES.value, True)
    profile_options.setdefault(ProfileOption.SUMMARIZE_LOG_RATIO_PROFILES.value, False)
    profile_options.setdefault(ProfileOption.SUMMARIZE_OUTPUT_BASED_PROFILES.value, True)
    profile_options.setdefault(ProfileOption.SILENT.value, False)
    profile_options.setdefault(ProfileOption.SOLVER_VERBOSE.value, 1)
    profile_options.setdefault(ProfileOption.SEMILOGX.value, True)
    profile_options.setdefault(ProfileOption.NORMALIZED_SCORES.value, True)
    profile_options.setdefault(ProfileOption.SCORE_WEIGHT_FUN.value, _default_score_weight_fun)
    profile_options.setdefault(ProfileOption.SCORE_FUN.value, _default_score_fun)
    profile_options.setdefault(ProfileOption.LOAD.value, None)
    profile_options.setdefault(ProfileOption.LINE_COLORS.value, [
        '#1f77b4',
        '#ff7f0e',
        '#2ca02c',
        '#d62728',
        '#9467bd',
        '#8c564b',
        '#e377c2',
        '#7f7f7f',
        '#bcbd22',
        '#17becf'
    ])
    profile_options.setdefault(ProfileOption.LINE_STYLES.value, [
        '-', '-.', '--', ':'
    ])
    profile_options.setdefault(ProfileOption.LINE_WIDTHS.value, [1.5])
    profile_options.setdefault(ProfileOption.BAR_COLORS.value, profile_options[ProfileOption.LINE_COLORS])
    profile_options.setdefault(ProfileOption.XLABEL_PERFORMANCE_PROFILE.value, 'Performance ratio')
    profile_options.setdefault(ProfileOption.YLABEL_PERFORMANCE_PROFILE.value, 'Performance profiles ($\\mathrm{tol} = %s$)')
    profile_options.setdefault(ProfileOption.XLABEL_DATA_PROFILE.value, 'Number of simplex gradients')
    profile_options.setdefault(ProfileOption.YLABEL_DATA_PROFILE.value, 'Data profiles ($\\mathrm{tol} = %s$)')
    profile_options.setdefault(ProfileOption.XLABEL_LOG_RATIO_PROFILE.value, 'Problem')
    profile_options.setdefault(ProfileOption.YLABEL_LOG_RATIO_PROFILE.value, 'Log-ratio profiles ($\\mathrm{tol} = %s$)')

    # Resolve potential conflicts in the options. The precedence for the
    # history-plot mode is: 'score_only' is the strongest setting and yields an
    # effective 'none'; otherwise an explicit user choice is honored exactly;
    # when the option is omitted, loading defaults to 'sequential' while fresh
    # runs keep the 'parallel' default.
    if profile_options[ProfileOption.SCORE_ONLY.value]:
        if user_draw_hist_plots is not None and user_draw_hist_plots != 'none':
            print_log_message(
                'WARNING',
                f'Since the option "score_only" is true, the requested "draw_hist_plots" mode '
                f'"{user_draw_hist_plots}" is ignored and no history plots will be drawn.',
            )
        elif not profile_options[ProfileOption.SILENT.value]:
            print_log_message(
                'INFO',
                'Since the option "score_only" is true, we will not draw any history plots of the '
                'problems (the option "draw_hist_plots" is set to "none").',
            )
        profile_options[ProfileOption.DRAW_HIST_PLOTS.value] = 'none'
    elif user_draw_hist_plots is None and profile_options[ProfileOption.LOAD.value] is not None:
        if not profile_options[ProfileOption.SILENT.value]:
            print_log_message(
                'INFO',
                'Since the option "load" is provided, we will draw history plots of the problems '
                'after loading the results (the option "draw_hist_plots" is set to "sequential").',
            )
        profile_options[ProfileOption.DRAW_HIST_PLOTS.value] = 'sequential'

    return profile_options


def compute_merit_values(merit_fun, fun_values, maxcv_values, maxcv_init):
    """
    Compute the merit function values.

    This is the Python counterpart of MATLAB's ``meritFunCompute.m`` and
    supports the same family of input shapes. The shape of ``fun_values``
    drives the broadcasting of ``maxcv_init``; the supported combinations
    are:

    +----------------+--------------------------------------+----------------------+
    | use case       | ``fun_values`` shape                 | ``maxcv_init`` shape |
    +================+======================================+======================+
    | merit history  | ``(n_problems, n_solvers, n_runs,    | ``(n_problems,       |
    |                | n_evals)``                           | n_runs)``            |
    +----------------+--------------------------------------+----------------------+
    | merit out      | ``(n_problems, n_solvers, n_runs)``  | ``(n_problems,       |
    |                |                                      | n_runs)``            |
    +----------------+--------------------------------------+----------------------+
    | merit inits    | ``(n_problems, n_runs)``             | ``(n_problems,       |
    |                |                                      | n_runs)``            |
    +----------------+--------------------------------------+----------------------+
    | single-problem | ``(n_solvers, n_runs, n_evals)``     | ``(n_runs,)``        |
    | history        |                                      |                      |
    +----------------+--------------------------------------+----------------------+
    | single-problem | ``(n_solvers, n_runs)``              | ``(n_runs,)``        |
    | out / inits    | or ``(n_runs,)``                     |                      |
    +----------------+--------------------------------------+----------------------+
    | legacy 1-D     | ``(n_problems, n_solvers, n_runs,    | ``(n_problems,)``    |
    | inits (loaded  | n_evals)`` or coarser                |                      |
    | from old .h5)  |                                      |                      |
    +----------------+--------------------------------------+----------------------+
    | scalar init    | any                                  | scalar               |
    +----------------+--------------------------------------+----------------------+

    Parameters
    ----------
    merit_fun : callable
        The merit function. It must have the signature
        ``merit_fun(fun_value, maxcv_value, maxcv_init)`` and accept
        either scalar or numpy array inputs (``np.vectorize`` is used
        internally to lift scalar implementations).
    fun_values : array-like
        The objective function values.
    maxcv_values : array-like
        The maximum constraint violation values; same shape as
        ``fun_values``.
    maxcv_init : float or array-like
        The initial maximum constraint violation value(s); see the
        table above for the supported shapes.

    Returns
    -------
    merit_values : np.ndarray
        The merit function values, with the same shape as ``fun_values``.
    """
    fun_values = np.asarray(fun_values)
    maxcv_values = np.asarray(maxcv_values)
    fun_shape = fun_values.shape

    if np.isscalar(maxcv_init):
        # Scalar broadcast: trivially equal at every entry.
        maxcv_init_b = np.full(fun_shape, maxcv_init)
    else:
        maxcv_init = np.asarray(maxcv_init)
        init_shape = maxcv_init.shape

        if init_shape == fun_shape:
            # Already the target shape (e.g. ``merit_inits`` recomputed
            # from per-run ``fun_inits`` / ``maxcv_inits``).
            maxcv_init_b = maxcv_init
        else:
            ndim_fun = len(fun_shape)
            # Mirror MATLAB ``meritFunCompute.m`` (type='multiple' /
            # 'single'). We pick the case by inspecting the shapes
            # explicitly rather than relying on numpy's right-aligned
            # broadcasting, which would silently mix up the
            # ``n_problems`` / ``n_runs`` axes.
            if ndim_fun == 4 and init_shape == (fun_shape[0], fun_shape[2]):
                # (P, S, R, E) <- (P, R)
                new_shape = (fun_shape[0], 1, fun_shape[2], 1)
            elif ndim_fun == 3 and init_shape == (fun_shape[0], fun_shape[2]):
                # (P, S, R) <- (P, R)
                new_shape = (fun_shape[0], 1, fun_shape[2])
            elif ndim_fun == 3 and init_shape == (fun_shape[1],):
                # (S, R, E) <- (R,)  (single-problem history)
                new_shape = (1, fun_shape[1], 1)
            elif ndim_fun == 2 and init_shape == (fun_shape[1],):
                # (S, R) <- (R,)  (single-problem out / inits)
                new_shape = (1, fun_shape[1])
            elif ndim_fun > 1 and init_shape == (fun_shape[0],):
                # Backward compatibility for legacy 1-D ``maxcv_inits``
                # loaded from old .h5 files: broadcast along the
                # leading axis only.
                new_shape = (fun_shape[0],) + (1,) * (ndim_fun - 1)
            elif ndim_fun == 1 and init_shape == fun_shape:
                new_shape = init_shape
            else:
                raise ValueError(
                    f"compute_merit_values: cannot align maxcv_init of shape "
                    f"{init_shape} with fun_values of shape {fun_shape}."
                )
            maxcv_init_b = np.broadcast_to(maxcv_init.reshape(new_shape), fun_shape)

    # A callback may return an integer first and a fraction or infinity later.
    # Do not let np.vectorize infer an integer/bool dtype from the first result.
    vectorized_merit_fun = np.vectorize(merit_fun, otypes=[float])
    merit_values = vectorized_merit_fun(fun_values, maxcv_values, maxcv_init_b)
    # A custom merit callback must not turn an invalid raw evaluation into a
    # finite reference value. Preserve the callback's policy for +/-Inf.
    invalid = np.isnan(fun_values) | np.isnan(maxcv_values)
    if np.any(invalid):
        merit_values = np.where(invalid, np.inf, merit_values)

    return merit_values


def create_stamp(solver_names, problem_options, feature_stamp, time_stamp, path_out):
    """
    Create a stamp for the current experiment.
    The stamp is a string that contains the solver names, problem settings, feature stamp, and time stamp.
    """

    # Set the max length of the stamp
    max_length = 100
    # Check the system os
    if os.name == 'nt':  # Windows
        max_dir_length = 250  # Windows max path length (260) minus some buffer
    else:
        max_dir_length = 4000  # Unix max path length (4096) minus some buffer
    # We want to avoid the path 'path_out/stamp/summary_stamp.pdf' exceeding the max path length
    max_length = min(max_length, (max_dir_length - len(str(path_out)) - len('summary_') - len('.pdf') - 1) // 2)


    # Get the solver stamp: replace non-alphanumeric/underscore with '_'
    solver_names_clean = [re.sub(r'[^a-zA-Z0-9_]', '_', name) for name in solver_names]
    solver_stamp = '_'.join(solver_names_clean)

    # Get the problem stamp
    ptype = problem_options[ProblemOption.PTYPE]
    mindim = problem_options[ProblemOption.MINDIM]
    maxdim = problem_options[ProblemOption.MAXDIM]
    mincon = problem_options[ProblemOption.MINCON]
    maxcon = problem_options[ProblemOption.MAXCON]
    if ptype == 'u':
        problem_stamp = f"{ptype}_{mindim}_{maxdim}"
    else:
        problem_stamp = f"{ptype}_{mindim}_{maxdim}_{mincon}_{maxcon}"

    # Create the final stamp
    stamp = time_stamp
    if len(feature_stamp) + len(stamp) + 1 <= max_length:
        stamp = f"{feature_stamp}_{stamp}"
    if len(problem_stamp) + len(stamp) + 1 <= max_length:
        stamp = f"{problem_stamp}_{stamp}"
    if len(solver_stamp) + len(stamp) + 1 <= max_length:
        stamp = f"{solver_stamp}_{stamp}"

    return stamp


def _get_default_feature_stamp(feature):
    """
    Get the default feature stamp.
    """
    name = feature.name
    if name == FeatureName.PERTURBED_X0:
        # feature_name + perturbation_level + (distribution if it is gaussian or spherical)
        feature_stamp = f"{feature.name}_{feature.options[FeatureOption.PERTURBATION_LEVEL]}"
        dist = feature.options.get(FeatureOption.DISTRIBUTION.value)
        if isinstance(dist, str) and dist in ('gaussian', 'spherical'):
            feature_stamp = f"{feature_stamp}_{dist}"
    elif name == FeatureName.NOISY:
        # feature_name + noise_level + noise_type + (distribution if it is gaussian or uniform)
        feature_stamp = f"{feature.name}_{feature.options[FeatureOption.NOISE_LEVEL]}_{feature.options[FeatureOption.NOISE_TYPE]}"
        if feature.options[FeatureOption.NOISE_MODE] == 'deterministic':
            feature_stamp = f"{feature_stamp}_deterministic"
            noise_map = feature.options.get(FeatureOption.NOISE_MAP.value)
            if isinstance(noise_map, str) and noise_map == 'chebyshev':
                feature_stamp = f"{feature_stamp}_{noise_map}"
        else:
            dist = feature.options.get(FeatureOption.DISTRIBUTION.value)
            if isinstance(dist, str) and dist in ('gaussian', 'uniform'):
                feature_stamp = f"{feature_stamp}_{dist}"
    elif name == FeatureName.TRUNCATED:
        # feature_name + significant_digits + (perturbed_trailing_digits if it is true)
        feature_stamp = f"{feature.name}_{feature.options[FeatureOption.SIGNIFICANT_DIGITS]}"
        if feature.options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
            feature_stamp = f"{feature_stamp}_perturbed_trailing_digits"
    elif name == FeatureName.LINEARLY_TRANSFORMED:
        # feature_name + (rotated if it is true) + (condition_factor if it is not 0)
        feature_stamp = feature.name
        if feature.options[FeatureOption.ROTATED]:
            feature_stamp = f"{feature_stamp}_rotated"
        if feature.options[FeatureOption.CONDITION_FACTOR] != 0:
            feature_stamp = f"{feature_stamp}_cond{feature.options[FeatureOption.CONDITION_FACTOR]}"
    elif name == FeatureName.RANDOM_NAN:
        # feature_name + nan_rate
        feature_stamp = f"{feature.name}_{feature.options[FeatureOption.NAN_RATE]}"
    elif name == FeatureName.UNRELAXABLE_CONSTRAINTS:
        # feature_name + (bounds if it is true) + (linear if it is true) + (nonlinear if it is true)
        feature_stamp = feature.name
        if feature.options[FeatureOption.UNRELAXABLE_BOUNDS]:
            feature_stamp = f"{feature_stamp}_bounds"
        if feature.options[FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS]:
            feature_stamp = f"{feature_stamp}_linear"
        if feature.options[FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS]:
            feature_stamp = f"{feature_stamp}_nonlinear"
    elif name == FeatureName.QUANTIZED:
        # feature_name + mesh_size + (ground_truth if is_true it is true)
        feature_stamp = f"{feature.name}_{feature.options[FeatureOption.MESH_SIZE]}"
        if feature.options[FeatureOption.GROUND_TRUTH]:
            feature_stamp = f"{feature_stamp}_ground_truth"
    else:
        feature_stamp = feature.name

    return feature_stamp


def _get_feature_name_from_stamp(feature_stamp):
    """
    Get the name of the feature that a saved feature stamp names, for display.
    A default stamp (see `_get_default_feature_stamp`) is the feature name, followed by an underscore
    and option values for the features that have options in their stamps. OptiProfiler 2 joins the
    stamps of composed features with a double underscore; their names are joined with '+', as there.
    A stamp of another form (it can be set by the user) is returned as it is, since it is the only
    name that a saved experiment has.
    """
    with_options = (FeatureName.PERTURBED_X0, FeatureName.NOISY, FeatureName.TRUNCATED, FeatureName.LINEARLY_TRANSFORMED,
                    FeatureName.RANDOM_NAN, FeatureName.UNRELAXABLE_CONSTRAINTS, FeatureName.QUANTIZED)
    names = []
    for stamp in feature_stamp.split('__'):
        for name in FeatureName:
            if stamp == name.value or (name in with_options and stamp.startswith(f'{name.value}_')):
                names.append(name.value)
                break
        else:
            return feature_stamp
    return '+'.join(names)


def _default_merit(fun_value, maxcv_value, maxcv_init):
    """
    The merit function varphi(x) is defined by the objective function f(x) and the maximum constraint violation v(x):
        varphi(x) = f(x)                        if v(x) <= v1
        varphi(x) = f(x) + 1e5 * (v(x) - v1)    if v1 < v(x) <= v2
        varphi(x) = np.inf                      if v(x) > v2
    where v1 = min(0.01, 1e-10 * max(1, v0)), v2 = max(0.1, 2 * v0), and v0 is the initial maximum constraint violation.

    Special case 1: _default_merit(np.nan, maxcv_value, maxcv_init) = np.inf
    Sepcial case 2: _default_merit(fun_value, np.nan, maxcv_init) = np.inf
    """
    if np.isnan(fun_value) or np.isnan(maxcv_value):
        return np.inf
    tolerance = 1e-10
    v1 = min(0.01, tolerance * max(1, maxcv_init))
    v2 = max(0.1, 2 * maxcv_init)
    if maxcv_value <= v1:
        return fun_value
    if v1 < maxcv_value <= v2:
        return fun_value + 1e5 * (maxcv_value - v1)
    else:
        return np.inf


def merge_pdfs_with_pypdf(input_dir, output_file):
    input_dir = Path(input_dir)
    pdfs = sorted(input_dir.glob("*.pdf"))
    if not pdfs:
        raise FileNotFoundError(f"No PDFs found in {input_dir}")
    merger = PdfWriter()
    for pdf in pdfs:
        merger.append(str(pdf))
    with open(output_file, "wb") as f:
        merger.write(f)
    merger.close()


def _write_history_display_note(stream, results_plibs):
    """Report display transforms separately from the untouched scientific data."""
    from .plotting import _HISTORY_DISPLAY_LIMIT

    stream.write(
        f"History display only: finite magnitudes above {_HISTORY_DISPLAY_LIMIT:.0e} "
        "are clipped before plotting; NaN/Inf use labelled placeholders.\n"
        "Raw data, oracle values and scores are not clipped. Counts below refer "
        "to stored history entries, including padded tails.\n"
    )
    for record in results_plibs:
        for key in ('fun_histories', 'maxcv_histories', 'merit_histories'):
            clipped = nonfinite = 0
            # Count one problem at a time rather than allocating another
            # full experiment-sized mask for a potentially multi-GB archive.
            for values in np.asarray(record.get(key, [])):
                finite = np.isfinite(values)
                clipped += np.count_nonzero(finite & (np.abs(values) > _HISTORY_DISPLAY_LIMIT))
                nonfinite += np.count_nonzero(~finite)
            if clipped or nonfinite:
                stream.write(f"  {record['plib']} / {key}: {clipped} clipped, "
                             f"{nonfinite} nonfinite entries.\n")
    stream.write('\n')


def write_report(profile_options, results_plibs, path_report, path_readme_log):
    """
    Writes the report of the current experiment to a file.
    """
    logger = get_logger(__name__)
    if profile_options[ProfileOption.SCORE_ONLY]:
        return
    try:
        with open(path_report, 'w', encoding='utf-8') as fid:
            fid.write("# Report file for the current experiment\n\n")
            fid.write("This report file is generated by OptiProfiler <www.optprof.com>\n\n")
            fid.write("## Summary of the experiment\n\n")
            solver_names = results_plibs[0]['solver_names']
            fid.write(f"Solver names:            {', '.join(solver_names)}\n")
            # After a load that renamed the solvers: the names under which they were run.
            source_names = results_plibs[0].get('source_solver_names')
            if source_names is not None and len(source_names) > 0 and list(source_names) != list(solver_names):
                fid.write(f"Source solver names:     {', '.join(source_names)}\n")
            fid.write(f"Problem types:           {results_plibs[0]['ptype']}\n")
            fid.write(f"Problem mindim:          {results_plibs[0]['mindim']}\n")
            fid.write(f"Problem maxdim:          {results_plibs[0]['maxdim']}\n")
            if any(c in results_plibs[0]['ptype'] for c in 'bln'):
                fid.write(f"Problem minb:            {results_plibs[0]['minb']}\n")
                fid.write(f"Problem maxb:            {results_plibs[0]['maxb']}\n")
            if any(c in results_plibs[0]['ptype'] for c in 'ln'):
                fid.write(f"Problem minlcon:         {results_plibs[0]['minlcon']}\n")
                fid.write(f"Problem maxlcon:         {results_plibs[0]['maxlcon']}\n")
            if 'n' in results_plibs[0]['ptype']:
                fid.write(f"Problem minnlcon:        {results_plibs[0]['minnlcon']}\n")
                fid.write(f"Problem maxnlcon:        {results_plibs[0]['maxnlcon']}\n")
            if any(c in results_plibs[0]['ptype'] for c in 'ln'):
                fid.write(f"Problem mincon:          {results_plibs[0]['mincon']}\n")
                fid.write(f"Problem maxcon:          {results_plibs[0]['maxcon']}\n")
            if results_plibs[0].get('problem_names_options'):
                fid.write(f"Problem names from user: {', '.join(results_plibs[0]['problem_names_options'])}\n")
            else:
                fid.write("Problem names from user: This part is empty.\n")
            if results_plibs[0].get('excludelist'):
                fid.write(f"Exclude list from user:  {', '.join(results_plibs[0]['excludelist'])}\n")
            else:
                fid.write("Exclude list from user:  This part is empty.\n")
            fid.write(f"Feature stamp:           {results_plibs[0]['feature_stamp']}\n\n")
            if profile_options.get(ProfileOption.DRAW_HIST_PLOTS, 'none') != 'none':
                _write_history_display_note(fid, results_plibs)

            for results_plib in results_plibs:
                plib = results_plib['plib']
                problem_names = results_plib['problem_names']
                problem_types = results_plib['problem_types']
                problem_dims = results_plib['problem_dims']
                problem_mbs = results_plib['problem_mbs']
                problem_mlcons = results_plib['problem_mlcons']
                problem_mnlcons = results_plib['problem_mnlcons']
                problem_mcons = results_plib['problem_mcons']
                solvers_successes = results_plib['solvers_successes']
                computation_times = results_plib['computation_times']

                # If plain results exist and RUN_PLAIN is set, merge computation times
                if 'results_plib_plain' in results_plib and profile_options[ProfileOption.RUN_PLAIN]:
                    results_plib_plain = results_plib['results_plib_plain']
                    problem_names_plain = results_plib_plain['problem_names']
                    computation_times_plain = results_plib_plain['computation_times']
                    if computation_times_plain.ndim != 3:
                        raise ValueError(
                            'The plain computation times must be a three-dimensional array.'
                        )
                    if computation_times_plain.ndim != computation_times.ndim:
                        raise ValueError(
                            'The plain computation times must have the same number of dimensions as '
                            'the main computation times.'
                        )
                    plain_runs = computation_times_plain.shape[2]
                    padding = np.full(computation_times.shape[:2] + (plain_runs,), np.nan)
                    computation_times = np.concatenate((computation_times, padding), axis=2)
                    for i_problem, pname in enumerate(problem_names):
                        if pname in problem_names_plain:
                            idx = problem_names_plain.index(pname)
                            computation_times[i_problem, :, -plain_runs:] = np.asarray(
                                computation_times_plain[idx, :, :]
                            )

                # Pick out unsolved problems and calculate computation times for each problem
                unsolved_problems = []
                time_processes = np.zeros(len(problem_names))
                for i_problem, pname in enumerate(problem_names):
                    if np.all(~np.array(solvers_successes[i_problem])):
                        unsolved_problems.append(pname)
                    time_process = np.array(computation_times[i_problem]).flatten()
                    time_processes[i_problem] = np.nansum(time_process)
                idx = np.argsort([name.lower() for name in problem_names])
                sorted_problem_names = [problem_names[i] for i in idx]
                sorted_problem_types = [problem_types[i] for i in idx]
                sorted_problem_dims = [problem_dims[i] for i in idx]
                sorted_problem_mbs = [problem_mbs[i] for i in idx]
                sorted_problem_mlcons = [problem_mlcons[i] for i in idx]
                sorted_problem_mnlcons = [problem_mnlcons[i] for i in idx]
                sorted_problem_mcons = [problem_mcons[i] for i in idx]
                sorted_time_processes = [time_processes[i] for i in idx]

                max_name_length = max(max(len(name) for name in sorted_problem_names), 12)
                max_type_length = max(max(len(str(t)) for t in sorted_problem_types), 4)
                max_dim_length = max(max(len(str(d)) for d in sorted_problem_dims), 9)
                max_mbs_length = max(max(len(str(mb)) for mb in sorted_problem_mbs), 2)
                max_mlcons_length = max(max(len(str(mlc)) for mlc in sorted_problem_mlcons), 5)
                max_mnlcons_length = max(max(len(str(mnlc)) for mnlc in sorted_problem_mnlcons), 6)
                max_mcons_length = max(max(len(str(mc)) for mc in sorted_problem_mcons), 4)
                max_time_length = max(max(len(f"{tp:.2f}") for tp in sorted_time_processes), 28)

                fid.write(f'## Report for the problem library "{plib}"\n\n')
                fid.write(f'Number of problems selected: {len(sorted_problem_names)}\n')
                fid.write(f'Wall-clock time spent by all the solvers: {np.nansum(time_processes):.2f} secs\n\n')

                if len(unsolved_problems) < len(sorted_problem_names):
                    header = (
                        f"{'Problem name':<{max_name_length}}    "
                        f"{'Type':<{max_type_length}}    "
                        f"{'Dimension':<{max_dim_length}}    "
                        f"{'mb':<{max_mbs_length}}    "
                        f"{'mlcon':<{max_mlcons_length}}    "
                        f"{'mnlcon':<{max_mnlcons_length}}    "
                        f"{'mcon':<{max_mcons_length}}    "
                        f"{'Time spent by solvers (secs)':<{max_time_length}}\n"
                    )
                    fid.write(header)
                    for i, name in enumerate(sorted_problem_names):
                        if name in unsolved_problems:
                            continue
                        type_ = sorted_problem_types[i]
                        dim = str(sorted_problem_dims[i])
                        mb = str(sorted_problem_mbs[i])
                        mlcon = str(sorted_problem_mlcons[i])
                        mnlcon = str(sorted_problem_mnlcons[i])
                        mcon = str(sorted_problem_mcons[i])
                        time = f"{sorted_time_processes[i]:.2f}"
                        line = (
                            f"{name:<{max_name_length}}    "
                            f"{type_:<{max_type_length}}    "
                            f"{dim:<{max_dim_length}}    "
                            f"{mb:<{max_mbs_length}}    "
                            f"{mlcon:<{max_mlcons_length}}    "
                            f"{mnlcon:<{max_mnlcons_length}}    "
                            f"{mcon:<{max_mcons_length}}    "
                            f"{time:<{max_time_length}}\n"
                        )
                        fid.write(line)
                else:
                    fid.write("This part is empty.\n")
                fid.write(f'\n## Problems from the problem library "{plib}" that all the solvers failed to evaluate a single point\n\n')
                if unsolved_problems:
                    for name in unsolved_problems:
                        fid.write(f"{name} ")
                    fid.write("\n")
                else:
                    fid.write("This part is empty.\n")
        # Optionally update the readme log
        add_to_readme(path_readme_log, 'report.txt', 'File, the report file of the current experiment, recording problem names, timing information, and diagnostics such as merit_init = phi(x_0) = inf cases, abnormal solver terminations, and output fallbacks.')
    except Exception as exc:
        if not profile_options[ProfileOption.SILENT]:
            logger.warning(f'Error occurred when writing the report to {path_report}.')
            logger.warning(f'Error message: {shorten_log_message(exc)}')


def _mask_invalid_merits(results_plib):
    """Invalidate cached merits only where saved raw evaluations are NaN.

    Mutate and return one library record, including its nested plain results.
    Legacy helper records without raw values retain their existing merits.
    """
    if not results_plib:
        return results_plib
    for suffix in ('histories', 'outs', 'inits'):
        merit_key = 'merit_' + suffix
        if merit_key not in results_plib:
            continue
        merits = np.asarray(results_plib[merit_key])
        if suffix == 'inits' and merits.ndim == 1:
            for raw_key in ('fun_inits', 'maxcv_inits'):
                raw = np.asarray(results_plib.get(raw_key, []))
                if raw.ndim == 2:
                    merits = np.broadcast_to(merits[:, None], raw.shape).copy()
                    results_plib[merit_key] = merits
                    break
        invalid = np.zeros(merits.shape, dtype=bool)
        for prefix in ('fun_', 'maxcv_'):
            raw_key = prefix + suffix
            if raw_key not in results_plib:
                continue
            raw_invalid = np.isnan(results_plib[raw_key])
            if suffix == 'inits' and raw_invalid.ndim == 1 and merits.ndim == 2:
                raw_invalid = raw_invalid[:, None]
            invalid |= raw_invalid
        if np.any(invalid):
            results_plib[merit_key] = np.where(invalid, np.inf, merits)
    plain = results_plib.get('results_plib_plain')
    if plain:
        _mask_invalid_merits(plain)
    return results_plib


def process_results(results_plibs, profile_options):
    """
    Processes results from results_plibs.
    Returns:
        merit_histories_merged, merit_outs_merged, merit_inits_merged, merit_mins_merged, n_evals_merged, problem_names_merged, problem_dims_merged
    """
    def unify_length(results_plibs, name):
        # Unify the length of the specified field in results_plibs (merit_histories or merit_histories_plain)
        max_length = max(r[name].shape[3] for r in results_plibs)
        for r in results_plibs:
            field = r[name]
            shape = list(field.shape)
            shape[3] = max_length
            field_unified = np.full(shape, np.nan)
            field_unified[:, :, :, :field.shape[3]] = field
            if field.shape[3] < max_length:
                field_unified[:, :, :, field.shape[3]:] = np.repeat(field[:, :, :, -1:], max_length - field.shape[3], axis=3)
            r[name] = field_unified
        return results_plibs

    # Padding is local to this merge. Keep the caller's merit/raw shapes aligned
    # for saving or processing the same results again; arrays need no deep copy.
    results_plibs = [record.copy() for record in results_plibs]
    for record in results_plibs:
        if record.get('results_plib_plain'):
            record['results_plib_plain'] = record['results_plib_plain'].copy()

    merit_histories_merged = []
    merit_outs_merged = []
    merit_inits_merged = []
    n_evals_merged = []
    problem_names_merged = []
    problem_dims_merged = []

    # Old saved custom-merit arrays may predate raw-NaN validation.
    for results_plib in results_plibs:
        _mask_invalid_merits(results_plib)
    results_plibs = unify_length(results_plibs, 'merit_histories')
    for results_plib in results_plibs:
        merit_histories_merged.append(results_plib['merit_histories'])
        merit_outs_merged.append(results_plib['merit_outs'])
        merit_inits_merged.append(results_plib['merit_inits'])
        n_evals_merged.append(results_plib['n_evals'])
        problem_dims_merged.append(results_plib['problem_dims'])
        problem_names_merged.extend(results_plib['problem_names'])

    merit_histories_merged = np.concatenate(merit_histories_merged, axis=0)
    merit_outs_merged = np.concatenate(merit_outs_merged, axis=0)
    merit_inits_merged = np.concatenate(merit_inits_merged, axis=0)
    n_evals_merged = np.concatenate(n_evals_merged, axis=0)
    problem_dims_merged = np.concatenate(problem_dims_merged, axis=0)

    # Find the least merit value for each (problem, run). Mirrors MATLAB
    # ``processResults.m``:
    #
    #     merit_mins_merged = min(min(history, [], 4, omitnan), [], 2,
    #                              omitnan)
    #
    # i.e. collapse the evaluation axis (axis=3) and the solver axis
    # (axis=1), keeping the (problem, run) layout. ``merit_inits_merged``
    # is itself per-(problem, run) so the elementwise ``np.fmin`` is
    # well-defined and enforces the ``merit_min <= merit_init`` invariant
    # used by the Moré-Wild convergence test downstream.
    #
    # Backward compatibility: if ``merit_inits_merged`` was loaded from
    # an older .h5 file as a 1-D ``(n_problems,)`` vector, broadcast it
    # along the run axis before taking the elementwise min.
    # A custom merit can return NaN even for valid raw evaluations. Retain a
    # valid initial reference when every history merit is NaN, matching MATLAB
    # omitnan. fmin.reduce also leaves an entirely undefined slice as NaN without
    # an all-NaN warning. Raw-invalid initial points remain rejected by the
    # independent convergence-validity mask; this is not a feasibility repair.
    merit_mins_merged = np.fmin.reduce(merit_histories_merged, axis=(1, 3))
    if merit_inits_merged.ndim == 1:
        merit_inits_for_min = merit_inits_merged[:, None]
    else:
        merit_inits_for_min = merit_inits_merged
    merit_mins_merged = np.fmin(merit_mins_merged, merit_inits_for_min)

    # Match plain rows inside their original library container, before losing
    # library/variant identity in the merged arrays. Saved H5 data already keeps
    # this nesting, including when load filters solvers or problem rows.
    if profile_options.get(ProfileOption.RUN_PLAIN, False):
        first_problem = 0
        for results_plib in results_plibs:
            names = results_plib['problem_names']
            offset = first_problem
            first_problem += len(names)
            plain = results_plib.get('results_plib_plain')
            if not plain or not plain['problem_names']:
                continue
            plain_names = plain['problem_names']
            if len(set(names)) != len(names) or len(set(plain_names)) != len(plain_names):
                raise ValueError(
                    'The run_plain reference is ambiguous: duplicate problem names '
                    'within one problem library cannot be matched uniquely.'
                )
            # One reference per problem: reduce over all plain solvers, runs,
            # and evaluations. fmin ignores invalid plain values, as MATLAB's
            # min(..., omitnan) does, rather than erasing a valid featured value.
            plain_mins = np.fmin.reduce(plain['merit_histories'], axis=(1, 2, 3))
            plain_inits = plain['merit_inits']
            # Preserve the first-run convention and legacy one-dimensional inits.
            init_for_plain = plain_inits if plain_inits.ndim == 1 else plain_inits[:, 0]
            plain_mins = np.fmin(plain_mins, init_for_plain)
            plain_indices = {name: idx for idx, name in enumerate(plain_names)}
            for i_problem, name in enumerate(names):
                if name in plain_indices:
                    row = offset + i_problem
                    merit_mins_merged[row, :] = np.fmin(
                        merit_mins_merged[row, :], plain_mins[plain_indices[name]],
                    )

    return (merit_histories_merged, merit_outs_merged, merit_inits_merged, merit_mins_merged, n_evals_merged, problem_names_merged, problem_dims_merged)


def init_readme(path_readme):
    """
    Initialize the README file with a header.
    """
    width = 100
    name_width = 33
    type_width = 8
    gap = 2
    try:
        with open(path_readme, 'w', encoding='utf-8') as f:
            f.write("# Content of this folder\n\n")
            header = f"{'File/Folder Name':<{name_width}}{' ' * gap}{'Type':<{type_width}}{' ' * gap}{'Description'}\n"
            f.write(header)
            f.write('-' * width + '\n')
    except Exception:
        pass


def add_to_readme(path_readme, filename, description):
    """
    Add an entry to the README file.
    """
    width = 100
    name_width = 33
    type_width = 8
    gap = 2
    desc_width = width - name_width - type_width - 2 * gap

    # Parse type and content from description
    type_str = ""
    content_str = description
    if description.startswith("File, "):
        type_str = "File"
        content_str = description[6:]
    elif description.startswith("Folder, "):
        type_str = "Folder"
        content_str = description[8:]
    
    # Capitalize the first letter of the content
    if content_str:
        content_str = content_str[0].upper() + content_str[1:]

    try:
        wrapped_desc = textwrap.wrap(content_str, width=desc_width)

        entry = ''
        if len(filename) > name_width:
            # A name that is longer than its column is not divided (a name copied from the
            # table must be the name of the file): it takes a line of its own, and its type
            # and description follow on the next line.
            entry = filename + '\n'
            wrapped_filename = ['']
        else:
            wrapped_filename = [filename]

        n_lines = max(len(wrapped_filename), len(wrapped_desc))

        for i in range(n_lines):
            f_part = wrapped_filename[i] if i < len(wrapped_filename) else ''
            # Type only appears on the first line
            t_part = type_str if i == 0 else ''
            d_part = wrapped_desc[i] if i < len(wrapped_desc) else ''

            entry += f"{f_part:<{name_width}}{' ' * gap}{t_part:<{type_width}}{' ' * gap}{d_part}\n"

        # The table ends where the notes begin: a row written after a note
        # goes above the notes, so that the table stays in one piece.
        content = ''
        if os.path.exists(path_readme):
            with open(path_readme, 'r', encoding='utf-8') as f:
                content = f.read()
        position = content.find(_README_NOTES)
        if position < 0:
            with open(path_readme, 'a', encoding='utf-8') as f:
                f.write(entry)
        else:
            with open(path_readme, 'w', encoding='utf-8') as f:
                f.write(content[:position] + entry + content[position:])
    except Exception:
        pass


_README_NOTES = '\n# Notes\n'


def add_note_to_readme(path_readme, note):
    """
    Add a remark below the table of the README file.
    """
    try:
        content = ''
        if os.path.exists(path_readme):
            with open(path_readme, 'r', encoding='utf-8') as f:
                content = f.read()
        with open(path_readme, 'a', encoding='utf-8') as f:
            if _README_NOTES not in content:
                f.write(_README_NOTES)
            f.write('\n' + note + '\n')
    except Exception:
        pass


# The weight function is integrated over each interval where a profile is
# constant by the composite Simpson rule. The number of panels is doubled, from
# _WEIGHT_PANELS up to _WEIGHT_MAX_PANELS, until the difference between two
# successive results, divided by 15 (the usual estimate of the error of the
# finer one), is below _WEIGHT_RTOL times the integral.
_WEIGHT_PANELS = 16
_WEIGHT_MAX_PANELS = 4096
_WEIGHT_RTOL = 1e-10


def _reject_negative_weights(nodes, values):
    """Raise a ValueError if the weight function took a negative value."""
    negative = values < 0
    if np.any(negative):
        where = float(np.asarray(nodes, dtype=float)[negative].flat[0])
        raise ValueError(f'The option score_weight_fun must return nonnegative values, but it returned {float(values[negative].flat[0])!r} at {where!r}.')


def _simpson(kernel, left, width, panels):
    """Composite Simpson rule with `panels` panels on each interval [left, left + width]."""
    fractions = np.linspace(0.0, 1.0, 2 * panels + 1)
    nodes = left[:, np.newaxis] + width[:, np.newaxis] * fractions
    values = np.broadcast_to(np.asarray(kernel(nodes.ravel()), dtype=float), (nodes.size,)).reshape(nodes.shape)
    _reject_negative_weights(nodes, values)
    simpson = np.ones(2 * panels + 1)
    simpson[1:-1:2] = 4.0
    simpson[2:-1:2] = 2.0
    return width / (6.0 * panels) * (values @ simpson), values


def _weight_integrals(kernel, left, width):
    """Integrals of the weight function over the intervals [left, left + width].

    Return None for a weight that takes one value at every node: the caller
    then multiplies by that value, which is exact and is the arithmetic used
    before weights were integrated. Any other weight is integrated by the
    composite Simpson rule, refined until its estimated relative error is below
    _WEIGHT_RTOL (see the constants above). A weight that is smooth on an
    interval reaches this at once; the refinement stops at _WEIGHT_MAX_PANELS
    panels, where a jump of the weight inside an interval leaves an error of at
    most the jump times the length of a panel. Sampling the weight at the left
    end only, as before, is exact for a constant weight alone: the error grows
    with the length of the interval, and the last interval of a profile (from
    the last solved problem to the end of the axis) is often the longest.
    """
    left = np.asarray(left, dtype=float)
    width = np.asarray(width, dtype=float)
    at_left = np.broadcast_to(np.asarray(kernel(left), dtype=float), left.shape)
    _reject_negative_weights(left, at_left)
    proper = np.isfinite(left) & np.isfinite(width) & (width > 0)
    if not np.any(proper):
        return None
    panels = _WEIGHT_PANELS
    result, values = _simpson(kernel, left[proper], width[proper], panels)
    if np.all(values == values.flat[0]) and np.all(at_left == values.flat[0]):
        return None
    # Refine the intervals whose estimated error is still too large.
    pending = np.flatnonzero(proper)
    position = np.arange(pending.size)
    while panels < _WEIGHT_MAX_PANELS and pending.size > 0:
        panels *= 2
        finer, _ = _simpson(kernel, left[pending], width[pending], panels)
        unsettled = np.abs(finer - result[position]) / 15.0 > _WEIGHT_RTOL * np.abs(finer)
        result[position] = finer
        pending = pending[unsettled]
        position = position[unsettled]
    integrals = np.array(width * at_left, dtype=float)
    integrals[proper] = result
    return integrals


def integrate(curve, profile_type, profile_options):
    """
    Compute the integral of the curve from different types of profiles.
    
    Parameters
    ----------
    curve : tuple, list, or numpy.ndarray
        The curve to integrate. Can be:
        - A tuple/list (x, y) where x and y are 1D arrays
        - A 2D array with shape (2, n_points) where curve[0] is x and curve[1] is y
    profile_type : str
        Type of profile: 'perf', 'data', or 'log_ratio'.
    profile_options : dict
        Profile options containing SCORE_WEIGHT_FUN.
    
    Returns
    -------
    float
        The integral value.
    """
    # Handle None or empty cases
    if curve is None:
        return 0.0
    if isinstance(curve, (tuple, list)):
        if len(curve) == 0:
            return 0.0
        # curve is (x, y) tuple/list
        x = np.asarray(curve[0])
        y = np.asarray(curve[1])
        if x.size == 0 or y.size == 0:
            return 0.0
    elif isinstance(curve, np.ndarray):
        if curve.size == 0:
            return 0.0
        # curve is 2D array with shape (2, n_points)
        x = curve[0, :]
        y = curve[1, :]
    else:
        return 0.0
    
    kernel = profile_options.get(ProfileOption.SCORE_WEIGHT_FUN, _default_score_weight_fun)
    integral = 0.0
    
    if profile_type in ('perf', 'data'):
        # The curve is a right-continuous step function: on each interval it is
        # constant, so its weighted integral there is that constant times the
        # integral of the weight function over the interval.
        if len(x) < 2:
            return 0.0
        dx = np.diff(x)
        y_left = y[:-1]
        x_left = x[:-1]
        with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
            integrals = _weight_integrals(kernel, x_left, dx)
            if integrals is None:
                # A constant weight: the arithmetic of the unweighted integral.
                contribution = dx * y_left * kernel(x_left)
            else:
                contribution = y_left * integrals
        integral = np.sum(contribution[np.isfinite(contribution)])
    elif profile_type == 'log_ratio':
        # We do not modify the integral of log_ratio even if a score_weight_fun is provided.
        abs_y = np.abs(y)
        integral = np.sum(abs_y[np.isfinite(abs_y)])
    
    return integral


def compute_scores(curves, profile_options):
    """
    Compute the scores of the solvers for all the profiles.
    
    Parameters
    ----------
    curves : list
        List of curve dictionaries, one per tolerance level.
    profile_options : dict
        Profile options.
    
    Returns
    -------
    profile_scores : numpy.ndarray
        A 4D array containing scores for all profiles.
        Shape: (n_solvers, n_tols, 2, 2 or 3)
        - First dimension: solver index
        - Second dimension: tolerance index
        - Third dimension: 0 = history-based, 1 = output-based
        - Fourth dimension: 0 = perf, 1 = data, 2 = log_ratio (only if n_solvers == 2)
    """
    if not curves:
        return np.array([])
    
    n_tols = len(curves)
    n_solvers = len(curves[0]['hist']['perf'])
    
    if n_solvers == 2:
        profile_scores = np.ones((n_solvers, n_tols, 2, 3))
    else:
        profile_scores = np.ones((n_solvers, n_tols, 2, 2))
    
    for i_tol in range(n_tols):
        for i_solver in range(n_solvers):
            # Get curves for this solver and tolerance (use the last run, which is the mean)
            curve_hist_perf = curves[i_tol]['hist']['perf'][i_solver][-1]
            curve_hist_data = curves[i_tol]['hist']['data'][i_solver][-1]
            curve_out_perf = curves[i_tol]['out']['perf'][i_solver][-1]
            curve_out_data = curves[i_tol]['out']['data'][i_solver][-1]
            
            profile_scores[i_solver, i_tol, 0, 0] = integrate(curve_hist_perf, 'perf', profile_options)
            profile_scores[i_solver, i_tol, 0, 1] = integrate(curve_hist_data, 'data', profile_options)
            profile_scores[i_solver, i_tol, 1, 0] = integrate(curve_out_perf, 'perf', profile_options)
            profile_scores[i_solver, i_tol, 1, 1] = integrate(curve_out_data, 'data', profile_options)
            
            if n_solvers == 2:
                curve_hist_log_ratio = curves[i_tol]['hist']['log_ratio'][i_solver]
                curve_out_log_ratio = curves[i_tol]['out']['log_ratio'][i_solver]
                profile_scores[i_solver, i_tol, 0, 2] = integrate(curve_hist_log_ratio, 'log_ratio', profile_options)
                profile_scores[i_solver, i_tol, 1, 2] = integrate(curve_out_log_ratio, 'log_ratio', profile_options)
    
    # Normalize the profile_scores by dividing by the maximum with the same tolerance and types
    if profile_options.get(ProfileOption.NORMALIZED_SCORES, False):
        max_scores = np.max(profile_scores, axis=0, keepdims=True)
        max_scores[max_scores == 0] = 1
        profile_scores = profile_scores / max_scores
    
    return profile_scores
