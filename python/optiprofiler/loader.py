import io
import os
import re
import fnmatch
import datetime
import json
import numpy as np
import h5py
import pickle

from optiprofiler.legacy_compat import loads_trusted
from optiprofiler.scoring import _default_merit, carries_reference_records, compute_merit_values
import stat
import uuid
from typing import Dict, List, Any, Tuple, Optional, Union, Callable
from pathlib import Path
from optiprofiler.utils import ProfileOption, ProblemOption, log_path, print_log_message, unselected_names_message


def _parse_experiment_time_stamp(value):
    """Return a chronological key for old timestamps and collision suffixes."""
    match = re.fullmatch(r'(\d{8}_\d{6})(?:_(\d{3,}))?', value)
    if match is None:
        raise ValueError('Invalid experiment time stamp.')
    sequence = int(match[2] or 0)
    if match[2] is not None and sequence == 0:
        raise ValueError('Invalid experiment collision suffix.')
    return datetime.datetime.strptime(match[1], '%Y%m%d_%H%M%S'), sequence


def search_in_dir(current_path: str, pattern: str, max_depth: int, current_depth: int, files: List[Dict]) -> List[Dict]:
    """Recursive function to search for files with a specified pattern within a limited directory depth."""
    # Check if the current depth exceeds the maximum depth
    if current_depth > max_depth:
        return files  # Stop searching deeper
    
    # The names are compared with the pattern one by one. A pattern joined to the path (glob) would
    # also read the path as a pattern, and a folder such as "results [v1]" would match nothing.
    try:
        items = os.listdir(current_path)
    except OSError:
        # A folder that cannot be read holds nothing that could be loaded; it must not end the search.
        return files
    for item in items:
        file_path = os.path.join(current_path, item)
        if fnmatch.fnmatchcase(item, pattern) and os.path.isfile(file_path):
            file_info = {
                'name': item,
                'folder': current_path,
            }
            files.append(file_info)
    
    # Search the subdirectories.
    for item in items:
        item_path = os.path.join(current_path, item)
        if os.path.isdir(item_path):
            files = search_in_dir(item_path, pattern, max_depth, current_depth + 1, files)
    
    return files


def parse_reference_history_failures(text, n_solvers=None, n_runs=None):
    """Return the archived reference-history failures of one problem, or None if damaged.

    A valid entry is the JSON text of a list of ``{'solver_index', 'run_index',
    'exception_type'}`` mappings with one-based indices (within ``n_solvers``
    and ``n_runs`` when given) and an exception type name or null.
    """
    try:
        failures = json.loads(text)
    except (TypeError, ValueError, RecursionError):
        return None
    if type(failures) is not list:
        return None

    def index_within(value, bound):
        return type(value) is int and value >= 1 and (bound is None or value <= bound)

    for failure in failures:
        if (type(failure) is not dict or set(failure) != {'solver_index', 'run_index', 'exception_type'}
                or not index_within(failure['solver_index'], n_solvers)
                or not index_within(failure['run_index'], n_runs)
                or not (failure['exception_type'] is None or type(failure['exception_type']) is str)):
            return None
    return failures


def truncate_solvers(results_plib: Dict[str, Any], solvers_to_load: List[int]) -> Dict[str, Any]:
    """Truncate the loaded data by the 'solvers_to_load' field."""
    # Create a copy to avoid modifying the original
    results_plib = results_plib.copy()
    n_archived_solvers, n_runs = results_plib['fun_histories'].shape[1:3]
    
    # Truncate solver-related fields
    results_plib['solver_names'] = [results_plib['solver_names'][i] for i in solvers_to_load]
    # The names under which the solvers were run, kept by a load that renamed them.
    if 'source_solver_names' in results_plib:
        results_plib['source_solver_names'] = [results_plib['source_solver_names'][i] for i in solvers_to_load]
    results_plib['fun_histories'] = results_plib['fun_histories'][:, solvers_to_load, :, :]
    results_plib['maxcv_histories'] = results_plib['maxcv_histories'][:, solvers_to_load, :, :]
    results_plib['fun_outs'] = results_plib['fun_outs'][:, solvers_to_load, :]
    results_plib['maxcv_outs'] = results_plib['maxcv_outs'][:, solvers_to_load, :]
    results_plib['n_evals'] = results_plib['n_evals'][:, solvers_to_load, :]
    results_plib['computation_times'] = results_plib['computation_times'][:, solvers_to_load, :]
    results_plib['solvers_successes'] = results_plib['solvers_successes'][:, solvers_to_load, :]
    # Cached merits are absent when a merit callback failed after solving;
    # load_results then recomputes them from the raw values.
    if 'merit_histories' in results_plib:
        results_plib['merit_histories'] = results_plib['merit_histories'][:, solvers_to_load, :, :]
    if 'merit_outs' in results_plib:
        results_plib['merit_outs'] = results_plib['merit_outs'][:, solvers_to_load, :]
    # Optional per-(problem, solver, run) diagnostic flags introduced
    # together with the §6 report sections; absent in legacy .h5 files.
    if 'solver_abnormal_terminations' in results_plib:
        results_plib['solver_abnormal_terminations'] = results_plib['solver_abnormal_terminations'][:, solvers_to_load, :]
    if 'solver_output_fallbacks' in results_plib:
        results_plib['solver_output_fallbacks'] = results_plib['solver_output_fallbacks'][:, solvers_to_load, :]
    if 'solver_evaluation_limit_stops' in results_plib:
        results_plib['solver_evaluation_limit_stops'] = results_plib['solver_evaluation_limit_stops'][:, solvers_to_load, :]
    if 'reference_history_failures' in results_plib:
        # One JSON list per problem; solver indices are one-based. A damaged
        # entry becomes None (unknown, reported as such) instead of aborting
        # the load or being renumbered.
        position = {solver + 1: index + 1 for index, solver in enumerate(solvers_to_load)}
        archived = results_plib['reference_history_failures']
        n_problems = len(results_plib['problem_names'])
        if (not isinstance(archived, (list, tuple, np.ndarray))
                or (isinstance(archived, np.ndarray) and archived.ndim != 1) or len(archived) != n_problems):
            archived = [None] * n_problems
        retained = []
        for text in archived:
            failures = parse_reference_history_failures(text, n_archived_solvers, n_runs)
            retained.append(None if failures is None else json.dumps(
                [dict(failure, solver_index=position[failure['solver_index']])
                 for failure in failures if failure['solver_index'] in position]))
        results_plib['reference_history_failures'] = retained
    
    return results_plib


def truncate_problems(results_plib: Dict[str, Any], problem_options: Dict[str, Any], kept_names=None) -> Dict[str, Any]:
    """
    Truncate the loaded data by the 'problem_options' field.

    The results of the plain feature keep the problems `kept_names`, those that the experiment keeps.
    They cannot be filtered by themselves: a feature can change the type of a problem and the numbers of its
    constraints (a rotation turns bounds into linear constraints), and a filter would then drop the baseline of
    problems that stay in the experiment.
    """
    # Create a copy to avoid modifying the original
    results_plib = results_plib.copy()
    
    # Initialize the mask for problems to load
    p_to_load = np.ones(len(results_plib['problem_names']), dtype=bool)
    
    # Filter problems based on problem type
    if ProblemOption.PTYPE.value in problem_options:
        if 'ptype' in results_plib:
            selected_ptypes = set(results_plib['ptype']).intersection(problem_options[ProblemOption.PTYPE.value])
            results_plib['ptype'] = ''.join(c for c in 'ubln' if c in selected_ptypes)
        for i, ptype in enumerate(results_plib['problem_types']):
            if ptype not in problem_options[ProblemOption.PTYPE.value]:
                p_to_load[i] = False
    
    # Filter problems based on minimum dimension
    if ProblemOption.MINDIM.value in problem_options:
        if 'mindim' in results_plib:
            results_plib['mindim'] = max(results_plib['mindim'], problem_options[ProblemOption.MINDIM.value])
        for i, dim in enumerate(results_plib['problem_dims']):
            if dim < problem_options[ProblemOption.MINDIM.value]:
                p_to_load[i] = False
    
    # Filter problems based on maximum dimension
    if ProblemOption.MAXDIM.value in problem_options:
        if 'maxdim' in results_plib:
            results_plib['maxdim'] = min(results_plib['maxdim'], problem_options[ProblemOption.MAXDIM.value])
        for i, dim in enumerate(results_plib['problem_dims']):
            if dim > problem_options[ProblemOption.MAXDIM.value]:
                p_to_load[i] = False
    
    # Filter problems based on minimum number of bound constraints
    if ProblemOption.MINB.value in problem_options:
        if 'minb' in results_plib:
            results_plib['minb'] = max(results_plib['minb'], problem_options[ProblemOption.MINB.value])
        for i, mb in enumerate(results_plib['problem_mbs']):
            if mb < problem_options[ProblemOption.MINB.value]:
                p_to_load[i] = False
    
    # Filter problems based on maximum number of bound constraints
    if ProblemOption.MAXB.value in problem_options:
        if 'maxb' in results_plib:
            results_plib['maxb'] = min(results_plib['maxb'], problem_options[ProblemOption.MAXB.value])
        for i, mb in enumerate(results_plib['problem_mbs']):
            if mb > problem_options[ProblemOption.MAXB.value]:
                p_to_load[i] = False
    
    # Filter problems based on minimum number of linear constraints
    if ProblemOption.MINLCON.value in problem_options:
        if 'minlcon' in results_plib:
            results_plib['minlcon'] = max(results_plib['minlcon'], problem_options[ProblemOption.MINLCON.value])
        for i, mlcon in enumerate(results_plib['problem_mlcons']):
            if mlcon < problem_options[ProblemOption.MINLCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on maximum number of linear constraints
    if ProblemOption.MAXLCON.value in problem_options:
        if 'maxlcon' in results_plib:
            results_plib['maxlcon'] = min(results_plib['maxlcon'], problem_options[ProblemOption.MAXLCON.value])
        for i, mlcon in enumerate(results_plib['problem_mlcons']):
            if mlcon > problem_options[ProblemOption.MAXLCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on minimum number of nonlinear constraints
    if ProblemOption.MINNLCON.value in problem_options:
        if 'minnlcon' in results_plib:
            results_plib['minnlcon'] = max(results_plib['minnlcon'], problem_options[ProblemOption.MINNLCON.value])
        for i, mnlcon in enumerate(results_plib['problem_mnlcons']):
            if mnlcon < problem_options[ProblemOption.MINNLCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on maximum number of nonlinear constraints
    if ProblemOption.MAXNLCON.value in problem_options:
        if 'maxnlcon' in results_plib:
            results_plib['maxnlcon'] = min(results_plib['maxnlcon'], problem_options[ProblemOption.MAXNLCON.value])
        for i, mnlcon in enumerate(results_plib['problem_mnlcons']):
            if mnlcon > problem_options[ProblemOption.MAXNLCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on minimum number of constraints
    if ProblemOption.MINCON.value in problem_options:
        if 'mincon' in results_plib:
            results_plib['mincon'] = max(results_plib['mincon'], problem_options[ProblemOption.MINCON.value])
        for i, mcon in enumerate(results_plib['problem_mcons']):
            if mcon < problem_options[ProblemOption.MINCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on maximum number of constraints
    if ProblemOption.MAXCON.value in problem_options:
        if 'maxcon' in results_plib:
            results_plib['maxcon'] = min(results_plib['maxcon'], problem_options[ProblemOption.MAXCON.value])
        for i, mcon in enumerate(results_plib['problem_mcons']):
            if mcon > problem_options[ProblemOption.MAXCON.value]:
                p_to_load[i] = False
    
    # Filter problems based on problem names. As for the options above, the record
    # (and with it the report of the new experiment) describes the selection of the load.
    if ProblemOption.PROBLEM_NAMES.value in problem_options:
        results_plib['problem_names_options'] = list(problem_options[ProblemOption.PROBLEM_NAMES.value])
        for i, name in enumerate(results_plib['problem_names']):
            if name not in problem_options[ProblemOption.PROBLEM_NAMES.value]:
                p_to_load[i] = False
    
    # Filter problems based on exclude list
    if ProblemOption.EXCLUDELIST.value in problem_options:
        excluded = list(results_plib.get('excludelist', []))
        results_plib['excludelist'] = excluded + [
            name for name in problem_options[ProblemOption.EXCLUDELIST.value] if name not in excluded]
        for i, name in enumerate(results_plib['problem_names']):
            if name in problem_options[ProblemOption.EXCLUDELIST.value]:
                p_to_load[i] = False
    
    if kept_names is not None:
        p_to_load = np.array([name in kept_names for name in results_plib['problem_names']], dtype=bool)

    # Apply the mask to truncate the data
    p_to_load = np.where(p_to_load)[0]  # Convert boolean mask to indices
    
    # Truncate problem-related fields. ``fun_inits`` / ``maxcv_inits`` /
    # ``merit_inits`` are now always per-(problem, run), but we keep the
    # 1-D branch for backward compatibility with .h5 files saved by
    # earlier versions where these fields were stored as 1-D arrays of
    # shape ``(n_problems,)``.
    results_plib['fun_histories'] = results_plib['fun_histories'][p_to_load, :, :, :]
    results_plib['maxcv_histories'] = results_plib['maxcv_histories'][p_to_load, :, :, :]
    results_plib['fun_outs'] = results_plib['fun_outs'][p_to_load, :, :]
    results_plib['maxcv_outs'] = results_plib['maxcv_outs'][p_to_load, :, :]
    if results_plib['fun_inits'].ndim == 1:
        results_plib['fun_inits'] = results_plib['fun_inits'][p_to_load]
    else:
        results_plib['fun_inits'] = results_plib['fun_inits'][p_to_load, :]
    if results_plib['maxcv_inits'].ndim == 1:
        results_plib['maxcv_inits'] = results_plib['maxcv_inits'][p_to_load]
    else:
        results_plib['maxcv_inits'] = results_plib['maxcv_inits'][p_to_load, :]
    results_plib['n_evals'] = results_plib['n_evals'][p_to_load, :, :]
    results_plib['problem_names'] = [results_plib['problem_names'][i] for i in p_to_load]
    for key in ('reference_records', 'reference_fallback_reasons', 'reference_history_failures'):
        if key in results_plib:
            results_plib[key] = [results_plib[key][i] for i in p_to_load]
    results_plib['problem_types'] = [results_plib['problem_types'][i] for i in p_to_load]
    results_plib['problem_dims'] = results_plib['problem_dims'][p_to_load]
    results_plib['problem_mbs'] = results_plib['problem_mbs'][p_to_load]
    results_plib['problem_mlcons'] = results_plib['problem_mlcons'][p_to_load]
    results_plib['problem_mnlcons'] = results_plib['problem_mnlcons'][p_to_load]
    results_plib['problem_mcons'] = results_plib['problem_mcons'][p_to_load]
    results_plib['computation_times'] = results_plib['computation_times'][p_to_load, :, :]
    results_plib['solvers_successes'] = results_plib['solvers_successes'][p_to_load, :, :]
    # Cached merits are optional (see truncate_solvers).
    if 'merit_histories' in results_plib:
        results_plib['merit_histories'] = results_plib['merit_histories'][p_to_load, :, :, :]
    if 'merit_outs' in results_plib:
        results_plib['merit_outs'] = results_plib['merit_outs'][p_to_load, :, :]
    if 'merit_inits' in results_plib:
        if results_plib['merit_inits'].ndim == 1:
            results_plib['merit_inits'] = results_plib['merit_inits'][p_to_load]
        else:
            results_plib['merit_inits'] = results_plib['merit_inits'][p_to_load, :]
    if 'solver_abnormal_terminations' in results_plib:
        results_plib['solver_abnormal_terminations'] = results_plib['solver_abnormal_terminations'][p_to_load, :, :]
    if 'solver_output_fallbacks' in results_plib:
        results_plib['solver_output_fallbacks'] = results_plib['solver_output_fallbacks'][p_to_load, :, :]
    if 'solver_evaluation_limit_stops' in results_plib:
        results_plib['solver_evaluation_limit_stops'] = results_plib['solver_evaluation_limit_stops'][p_to_load, :, :]
    
    return results_plib


_MERIT_KEYS = ('merit_histories', 'merit_outs', 'merit_inits')


def _lacks_cached_merits(results_plib: Dict[str, Any]) -> bool:
    """Whether a library record (or its plain baseline) was saved without merits."""
    if any(key not in results_plib for key in _MERIT_KEYS):
        return True
    plain = results_plib.get('results_plib_plain')
    return bool(plain) and any(key not in plain for key in _MERIT_KEYS)


def _cached_merits(results_plib: Dict[str, Any]) -> list:
    """The cached merit arrays of a library record and of its plain baseline."""
    records = [results_plib] + ([results_plib['results_plib_plain']] if results_plib.get('results_plib_plain') else [])
    return [results.get(key) for results in records for key in _MERIT_KEYS]


def _same_merits(before: list, after: list) -> bool:
    if len(before) != len(after):
        return False
    for old, new in zip(before, after):
        if old is None or new is None:
            return False
        old, new = np.asarray(old, dtype=float), np.asarray(new, dtype=float)
        if old.shape != new.shape or not np.array_equal(old, new, equal_nan=True):
            return False
    return True


def recompute_merits(results_plib: Dict[str, Any], merit_fun: Callable) -> Dict[str, Any]:
    """Recompute the merit values for the loaded data if the 'merit_fun' is provided."""
    # Create a copy to avoid modifying the original
    results_plib = results_plib.copy()
    
    try:
        results_plib['merit_histories'] = compute_merit_values(
            merit_fun, 
            results_plib['fun_histories'], 
            results_plib['maxcv_histories'], 
            results_plib['maxcv_inits']
        )
        results_plib['merit_outs'] = compute_merit_values(
            merit_fun, 
            results_plib['fun_outs'], 
            results_plib['maxcv_outs'], 
            results_plib['maxcv_inits']
        )
        results_plib['merit_inits'] = compute_merit_values(
            merit_fun, 
            results_plib['fun_inits'], 
            results_plib['maxcv_inits'], 
            results_plib['maxcv_inits']
        )
    except Exception as e:
        raise ValueError(f"The merit function provided in the options is not valid: {str(e)}")
    
    return results_plib


def _rename_loaded_solvers(results_plibs, solver_names):
    """Give the loaded records the solver names of the load.

    When the names differ from those of the loaded experiment, the record keeps the
    latter as ``source_solver_names``: the names under which the solvers were run,
    through any number of renaming loads.
    """
    solver_names = [str(name) for name in solver_names]
    for results_plib in results_plibs:
        for record in (results_plib, results_plib.get('results_plib_plain')):
            if not isinstance(record, dict) or 'solver_names' not in record:
                continue
            saved_names = [str(name) for name in record['solver_names']]
            if saved_names != solver_names and len(saved_names) == len(solver_names):
                record.setdefault('source_solver_names', saved_names)
                record['solver_names'] = list(solver_names)


def _inferred_max_eval_factor(results_plib: Dict[str, Any]) -> float:
    """
    The max_eval_factor of an archive that does not record it.

    The histories of a library are padded to ceil(max_eval_factor * n) for its
    largest problem, so their length divided by that dimension is the factor:
    exactly if the factor is an integer, and too large by less than 1 / n otherwise.
    """
    length = np.shape(results_plib['fun_histories'])[-1]
    dims = np.asarray(results_plib['problem_dims'], dtype=float).ravel()
    if dims.size == 0 or not np.max(dims) > 0:
        return float(length)
    return float(length) / float(np.max(dims))


def load_results_from_h5(file_path: str) -> List[Dict[str, Any]]:
    """
    Load results from an HDF5 file.
    
    This function reads the HDF5 file created by `save_results_to_h5` and reconstructs the list of problem library results.
    It handles the decoding of strings (which are stored as bytes in HDF5) and the unpickling of complex objects.

    Warning: load only trusted archives. Pickled objects in an HDF5 container
    can execute code during deserialization; this is not a safe upload reader.
    
    Parameters
    ----------
    file_path : str
        The path to the HDF5 file to load.
        
    Returns
    -------
    results_plibs : List[Dict[str, Any]]
        The loaded results.
    """
    results_plibs = []
    
    with h5py.File(file_path, 'r') as f:
        # Iterate through all problem libraries in the file
        for plib_key in f.keys():
            plib_group = f[plib_key]
            plib_data = {}
            
            # Load all datasets in this problem library
            for key in plib_group.keys():
                if isinstance(plib_group[key], h5py.Dataset):
                    # Check if it is a pickled dataset
                    if key.endswith('_pickled'):
                        data_void = plib_group[key][...]
                        data = loads_trusted(data_void.tobytes())
                        real_key = key[:-8]
                        plib_data[real_key] = data
                        continue

                    data = plib_group[key][...]
                    
                    # Convert string datasets back to lists or scalars
                    if data.dtype.kind == 'O' or data.dtype.kind == 'S' or data.dtype.kind == 'U':
                        if data.ndim == 1:
                            data = [s.decode('utf-8') if isinstance(s, bytes) else s for s in data]
                        elif data.ndim == 0:
                            s = data.item()
                            data = s.decode('utf-8') if isinstance(s, bytes) else s
                        
                    plib_data[key] = data
                elif isinstance(plib_group[key], h5py.Group):
                    # Handle nested groups
                    nested_data = {}
                    for nested_key in plib_group[key].keys():
                        if nested_key.endswith('_pickled'):
                            data_void = plib_group[key][nested_key][...]
                            data = loads_trusted(data_void.tobytes())
                            real_nested_key = nested_key[:-8]
                            nested_data[real_nested_key] = data
                            continue

                        nested_val = plib_group[key][nested_key][...]
                        
                        if nested_val.dtype.kind == 'O' or nested_val.dtype.kind == 'S' or nested_val.dtype.kind == 'U':
                            if nested_val.ndim == 1:
                                nested_val = [s.decode('utf-8') if isinstance(s, bytes) else s for s in nested_val]
                            elif nested_val.ndim == 0:
                                s = nested_val.item()
                                nested_val = s.decode('utf-8') if isinstance(s, bytes) else s
                        
                        nested_data[nested_key] = nested_val
                    plib_data[key] = nested_data
            
            results_plibs.append(plib_data)
    
    return results_plibs


def _backfill_problem_options_from_loaded(problem_options: Dict[str, Any], results_plibs: List[Dict[str, Any]]) -> Dict[str, Any]:
    """
    Backfill the problem-selection options that the user did not supply from
    the saved (and, when explicit filters were given, already intersected)
    metadata of the selected problem libraries.

    The saved selection is the baseline of a reloaded experiment; explicit
    load-time filters keep precedence because they are already present in
    ``problem_options`` and have narrowed both the data and the per-library
    metadata in ``truncate_problems``. Backfilling the remaining fields keeps
    the new experiment stamp and report truthful instead of describing
    defaults such as ``u_1_2``. For multiple libraries the metadata is
    aggregated: problem types are united, lower bounds take the minimum, and
    upper bounds take the maximum over the selected libraries.
    """
    plibs = [plib for plib in results_plibs if plib]
    if not plibs:
        return problem_options

    if ProblemOption.PTYPE.value not in problem_options:
        chars = set()
        for plib in plibs:
            chars.update(str(plib.get('ptype', '')))
        ptype = ''.join(c for c in 'ubln' if c in chars)
        if ptype:
            problem_options[ProblemOption.PTYPE.value] = ptype

    aggregations = [
        (ProblemOption.MINDIM.value, min),
        (ProblemOption.MAXDIM.value, max),
        (ProblemOption.MINB.value, min),
        (ProblemOption.MAXB.value, max),
        (ProblemOption.MINLCON.value, min),
        (ProblemOption.MAXLCON.value, max),
        (ProblemOption.MINNLCON.value, min),
        (ProblemOption.MAXNLCON.value, max),
        (ProblemOption.MINCON.value, min),
        (ProblemOption.MAXCON.value, max),
    ]
    for key, aggregate in aggregations:
        if key not in problem_options:
            values = [plib[key] for plib in plibs if key in plib]
            if values:
                problem_options[key] = aggregate(values)

    if ProblemOption.PROBLEM_NAMES.value not in problem_options:
        names = [name for plib in plibs for name in list(plib.get('problem_names_options', []))]
        if names:
            problem_options[ProblemOption.PROBLEM_NAMES.value] = list(dict.fromkeys(names))

    if ProblemOption.EXCLUDELIST.value not in problem_options:
        excludelist = [name for plib in plibs for name in list(plib.get('excludelist', []))]
        if excludelist:
            problem_options[ProblemOption.EXCLUDELIST.value] = list(dict.fromkeys(excludelist))

    return problem_options


def load_results(problem_options: Dict[str, Any], profile_options: Dict[str, Any], *, _report=None,
                 _source: Optional[Dict[str, Any]] = None) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """
    Load the results by the given options.
    
    This function restores the state of a previous experiment by loading the data from the 'data_for_loading.h5' file.
    It also filters the loaded data based on the current problem and profile options (e.g., selecting specific solvers or problems).
    
    Parameters
    ----------
    problem_options : Dict[str, Any]
        The problem options used to filter the loaded problems.
    profile_options : Dict[str, Any]
        The profile options used to specify which experiment to load (via 'load' option) and how to filter solvers.
        
    Returns
    -------
    results_plibs : List[Dict[str, Any]]
        The loaded and filtered results.
    profile_options : Dict[str, Any]
        The updated profile options (e.g., solver names might be updated based on loaded data).
    """
    results_plibs = []
    
    # Check if 'load' option is provided
    if ProfileOption.LOAD.value not in profile_options or not profile_options[ProfileOption.LOAD.value]:
        return results_plibs, profile_options
    
    load_value = profile_options[ProfileOption.LOAD.value]
    if load_value != 'latest':
        try:
            _parse_experiment_time_stamp(load_value)
        except (TypeError, ValueError) as exc:
            raise ValueError("The option `load` should be 'latest' or a time stamp in the format "
                             "'yyyyMMdd_HHmmss', optionally followed by a suffix such as '_001'.") from exc
    
    # savepath is the output destination, not the source of a reload.
    # Preserve the public cwd/benchmark_id search so saved experiments can
    # be analyzed again into a different output directory.
    if ProfileOption.BENCHMARK_ID.value in profile_options:
        search_path = os.path.join(os.getcwd(), profile_options[ProfileOption.BENCHMARK_ID.value])
    else:
        search_path = os.getcwd()
        profile_options[ProfileOption.BENCHMARK_ID.value] = '.'
    
    # New markers are published after save succeeds. Legacy markers can precede
    # the data, so exclude missing-data entries from both old and new searches.
    if load_value == 'latest':
        pattern = 'time_stamp_*.txt'
    else:
        pattern = f'time_stamp_{load_value}.txt'
    # An experiment that is also reached through a symbolic link is one experiment: its real folder
    # is the key, and the path without a link is preferred.
    found = {}
    entries = search_in_dir(search_path, pattern, 5, 0, []) if os.path.isdir(search_path) else []
    for entry in entries:
        try:
            key = _parse_experiment_time_stamp(entry['name'][11:-4])
        except ValueError:
            continue
        if os.path.isfile(os.path.join(entry['folder'], 'data_for_loading.h5')):
            real_folder = os.path.realpath(entry['folder'])
            if real_folder not in found or os.path.abspath(entry['folder']) == real_folder:
                found[real_folder] = (key, entry['folder'], entry['name'][11:-4])
    candidates = list(found.values())
    if not candidates:
        raise FileNotFoundError(f"No saved experiment matching '{load_value}' was found in '{search_path}'. "
                                "The search is limited to 5 levels of subdirectories. "
                                "The search location is the current working directory joined with `benchmark_id`; `savepath` only sets where new results are written.")
    if load_value != 'latest' and len(candidates) > 1:
        raise ValueError(f"Time stamp '{load_value}' matches multiple saved experiments. "
                         "Change to the intended experiment directory and use `benchmark_id='.'` to disambiguate.")
    # Timestamp/collision sequence determines order; path breaks legacy ties
    # deterministically, independently of directory traversal and copy mtimes.
    _, path_data, time_stamp = max(candidates)
    
    path_experiment = os.path.dirname(path_data)
    if _source is not None:
        # The exact source selected by this load (private to the benchmark):
        # its own native options file is the only exact replay recipe.
        _source.update(path_data=path_data, path_experiment=path_experiment, time_stamp=time_stamp)
    
    # Load data from the 'data_for_loading.h5' file
    data_file_path = os.path.join(path_data, 'data_for_loading.h5')
    if _report is not None:
        # Provenance refers to the exact source selected by load, not today's
        # provider configuration or a second independent "latest" search.
        _report.set_source(data_file_path)
    
    try:
        results_plibs = load_results_from_h5(data_file_path)
    except Exception as e:
        raise FileNotFoundError(f"Failed to load data from the 'data_for_loading.h5' file in the directory '{path_data}': {str(e)}")
    
    if not results_plibs:
        raise ValueError(f"Failed to load any problem libraries from the 'data_for_loading.h5' file in the directory '{path_data}'.")

    # The history plot of a problem is drawn from its padded length,
    # ceil(max_eval_factor * dimension), with the factor of the saved run. An archive
    # written before the factor was recorded gives it through the length of its
    # histories; take it before any problem is filtered out.
    for results_plib in results_plibs:
        if 'max_eval_factor' not in results_plib:
            results_plib['max_eval_factor'] = _inferred_max_eval_factor(results_plib)
        else:
            results_plib['max_eval_factor'] = float(results_plib['max_eval_factor'])
    
    # Process the 'solvers_to_load' field
    n_solvers_loaded = results_plibs[0]['fun_histories'].shape[1]
    
    if ProfileOption.SOLVERS_TO_LOAD.value in profile_options:
        solvers_to_load = profile_options[ProfileOption.SOLVERS_TO_LOAD.value]
        
        if any(idx >= n_solvers_loaded for idx in solvers_to_load) or (
                ProfileOption.SOLVER_NAMES.value in profile_options and 
                len(profile_options[ProfileOption.SOLVER_NAMES.value]) != len(solvers_to_load)):
            raise ValueError("The option `solvers_to_load` should be a list of different integers selected from 0 to the "
                             "total number of solvers minus 1 in the loaded data, and at least two indices should be provided.")
    else:
        solvers_to_load = list(range(n_solvers_loaded))
    
    # Assign values to 'profile_options' by the loaded 'results_plibs'
    if ProfileOption.SOLVER_NAMES.value not in profile_options:
        profile_options[ProfileOption.SOLVER_NAMES.value] = [results_plibs[0]['solver_names'][i] for i in solvers_to_load]
    
    if ProfileOption.FEATURE_STAMP.value not in profile_options and 'feature_stamp' in results_plibs[0]:
        profile_options[ProfileOption.FEATURE_STAMP.value] = results_plibs[0]['feature_stamp']
    
    # Select problem libraries to load by the 'plibs' field
    if ProblemOption.PLIBS.value in problem_options:
        valid_plib_names = [plib['plib'] for plib in results_plibs]
        plibs_to_load = problem_options[ProblemOption.PLIBS.value]
        
        if not all(isinstance(plib, str) for plib in plibs_to_load) or not all(plib in valid_plib_names for plib in plibs_to_load):
            raise ValueError(f"When you use the option `load`, the option `plibs` should be a list of strings, "
                             f"and each string should be one of the problem libraries in the loaded data ('{', '.join(valid_plib_names)}').")
        
        # Select the problem libraries to load
        results_plibs = [plib for plib in results_plibs if plib['plib'] in plibs_to_load]
        
        if not results_plibs:
            raise ValueError("No problem libraries are selected from the loaded data.")
    
    # Truncate data by the 'solvers_to_load' field
    for i, results_plib in enumerate(results_plibs):
        results_plibs[i] = truncate_solvers(results_plib, solvers_to_load)
        if 'results_plib_plain' in results_plib:
            results_plibs[i]['results_plib_plain'] = truncate_solvers(results_plib['results_plib_plain'], solvers_to_load)
    
    # Truncate data by 'problem_options'
    for i, results_plib in enumerate(results_plibs):
        results_plibs[i] = truncate_problems(results_plib, problem_options)
        if 'results_plib_plain' in results_plib:
            results_plibs[i]['results_plib_plain'] = truncate_problems(
                results_plib['results_plib_plain'], problem_options, set(results_plibs[i]['problem_names']))
    if ProblemOption.PROBLEM_NAMES.value in problem_options:
        retained = {name for results_plib in results_plibs for name in results_plib['problem_names']}
        excluded = set(problem_options.get(ProblemOption.EXCLUDELIST.value, []))
        given = list(dict.fromkeys(problem_options[ProblemOption.PROBLEM_NAMES.value]))
        names_left = [name for name in given if name not in retained and name not in excluded]
        if names_left and retained:
            print_log_message('WARNING', unselected_names_message(names_left, len(given), 'the loaded experiment has for'))
    # A library left without any selected problem is not part of the loaded
    # selection; if none is left, the empty selection is handled below.
    results_plibs = [results_plib for results_plib in results_plibs if len(results_plib['problem_names']) > 0]

    # The new experiment uses the solver names of this call everywhere: in its folder
    # name and figures as before, and also in its report and in the archive it saves,
    # so that a later load of it shows the same names.
    _rename_loaded_solvers(results_plibs, profile_options[ProfileOption.SOLVER_NAMES.value])
    
    # Resolve the effective load-time merit once for every cached quantity:
    # histories, outputs, initial values and the optional plain baseline.
    # * A supplied merit_fun always recomputes them.
    # * Without merit_fun, explicit references are converted with the default
    #   merit at scoring time, so cached merits from another (custom) merit
    #   must not be compared with them: recompute everything with the default
    #   merit. Archives saved after a merit failure have no cached merits and
    #   are recomputed the same way.
    # * Otherwise (V1 behaviour) the cached merits and the empirical targets
    #   derived from them are already in one merit space and are reused.
    merit_fun = profile_options.get(ProfileOption.MERIT_FUN.value)
    rescore_reason = None
    if merit_fun is None:
        if any(carries_reference_records(r) for r in results_plibs):
            rescore_reason = 'explicit_references'
        elif any(_lacks_cached_merits(r) for r in results_plibs):
            rescore_reason = 'missing_cached_merits'
        if rescore_reason is not None:
            merit_fun = _default_merit

    if _report is not None:
        # Reading/filtering succeeded even if a new merit callback later fails.
        # Do not attribute cached merits to that not-yet-executed callback.
        def raw_observations(value):
            observed = {k: v for k, v in value.items() if not k.startswith('merit_')}
            if 'results_plib_plain' in observed:
                observed['results_plib_plain'] = raw_observations(observed['results_plib_plain'])
            return observed
        observed = ([raw_observations(r) for r in results_plibs]
                    if merit_fun is not None else results_plibs)
        _report.add_results(observed, operation='load')
        _report.set_stage('numerical', 'completed')
        _report.set_stage('scoring', 'running')

    if merit_fun is not None:
        cached = [_cached_merits(r) for r in results_plibs]
        for i, results_plib in enumerate(results_plibs):
            results_plibs[i] = recompute_merits(results_plib, merit_fun)
            if 'results_plib_plain' in results_plib:
                results_plibs[i]['results_plib_plain'] = recompute_merits(results_plib['results_plib_plain'], merit_fun)
        if rescore_reason is not None and (rescore_reason == 'missing_cached_merits' or any(
                not _same_merits(before, _cached_merits(after)) for before, after in zip(cached, results_plibs))):
            # Deliberate, documented rescoring: say so instead of silently
            # reporting scores of a different merit than the archived one.
            if not profile_options.get(ProfileOption.SILENT.value, False):
                print_log_message('WARNING', 'The saved merit values were recomputed with the default merit '
                                  f'({rescore_reason.replace("_", " ")}). Pass the original `merit_fun` to '
                                  'reproduce the scores of an experiment run with a custom merit function.')
            if _report is not None:
                _report.add_diagnostic('cached_merits_recomputed', 'scoring', reason=rescore_reason,
                                       merit='default')
    
    # Count the number of selected problems
    problem_nums = 0
    for results_plib in results_plibs:
        if results_plib:
            problem_nums += results_plib['fun_histories'].shape[0]
    
    # Progress information follows `silent`, as in a benchmark run; warnings do not.
    silent = profile_options.get(ProfileOption.SILENT.value, False)

    # Check whether there is any problem to load
    if problem_nums == 0:
        # A warning, also when `silent` is true: the caller gets no scores and no new experiment.
        if not silent:
            print()
        print_log_message('WARNING', 'No problem is selected to load by the given options, so no profile is drawn and '
                          'no experiment is written. Please check your options and try again.')
        return [], profile_options
    
    # Backfill the unspecified problem-selection options from the saved
    # metadata so that the new stamp describes the loaded subset.
    problem_options = _backfill_problem_options_from_loaded(problem_options, results_plibs)

    # Print the information about the loaded experiment.
    if not silent:
        print_log_message('INFO', 'Loaded experiment successfully.')
        print()
        print_log_message('INFO', 'Information about the loaded experiment:')
        print_log_message('INFO', f'- Time stamp: {time_stamp}')
        print_log_message('INFO', f'- Path: {log_path(path_experiment)}')
        print_log_message('INFO', f'- Solvers: {", ".join(results_plibs[0]["solver_names"])}')
        if 'feature_stamp' in results_plibs[0]:
            print_log_message('INFO', f'- Feature stamp: {results_plibs[0]["feature_stamp"]}')
        print_log_message('INFO', f'- Number of selected problems: {problem_nums}')
    
    return results_plibs, profile_options


def save_results_to_h5(results_plibs: List[Dict[str, Any]], file_path: str) -> None:
    """
    Save results to an HDF5 file.
    
    This function iterates through the list of problem library results and saves them into an HDF5 file.
    It handles different data types including numpy arrays, lists of strings, and nested dictionaries.
    For data types not natively supported by HDF5 (like lists of numbers or mixed types), it uses pickle serialization.
    
    Parameters
    ----------
    results_plibs : List[Dict[str, Any]]
        A list of dictionaries, where each dictionary contains the results for a problem library.
    file_path : str
        The path to the HDF5 file where the results will be saved.
    """
    destination = Path(file_path)
    previous_mode = (stat.S_IMODE(destination.stat().st_mode)
                     if destination.exists() else None)
    # Write beside the destination, not in the system temporary directory:
    # os.replace must stay on the same filesystem. A failed/partial HDF5 write
    # must never truncate an earlier usable archive.
    # mkstemp would silently change shared archives to owner-only (0600).
    # Exclusive creation with 0666 lets the OS apply the current umask without
    # reading/changing that process-wide setting. UUIDs do not consume the
    # experiment's random stream.
    # On overwrite, do not expose a private archive through a more permissive
    # staging file while serializing. Owner access is needed for HDF5/fsync;
    # the original mode is restored before publication.
    creation_mode = 0o666 if previous_mode is None else previous_mode | 0o600
    while True:
        temporary = destination.with_name(
            f'.{destination.name}.{uuid.uuid4().hex}.tmp')
        try:
            descriptor = os.open(temporary, os.O_CREAT | os.O_EXCL | os.O_RDWR, creation_mode)
        except FileExistsError:
            continue
        os.close(descriptor)
        break
    try:
        _write_results_to_h5(results_plibs, temporary)
        # Windows requires a write-capable handle for FlushFileBuffers/fsync.
        with temporary.open('r+b') as stream:
            os.fsync(stream.fileno())
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    try:
        if previous_mode is not None:
            os.chmod(temporary, previous_mode)
        os.replace(temporary, destination)
    except OSError as exc:
        # Serialization completed. Keep this recoverable archive if publication
        # fails, but do not advertise it as a completed benchmark/load marker.
        raise OSError(
            f'Cannot publish saved results to {destination}; '
            f'the complete archive is preserved at {temporary}.'
        ) from exc


def _write_results_to_h5(results_plibs, file_path):
    """
    Serialize the existing archive schema into an unpublished file.

    HDF5 builds the archive in memory, and Python writes the finished bytes. When HDF5 writes the
    file itself and the disk is full (or a quota or a limit of the file size is reached), it
    can end the process with a segmentation fault instead of an error (seen with h5py 3.16 and
    HDF5 2.0), and the user would not learn why the results are lost.
    """
    archive = io.BytesIO()
    _write_results_to_h5_file(results_plibs, archive)
    with open(file_path, 'wb') as stream:
        stream.write(archive.getbuffer())


def _write_results_to_h5_file(results_plibs, file):
    """Write the archive to a file or a file-like object with HDF5."""
    with h5py.File(file, 'w') as f:
        # Save each problem library
        for i, plib in enumerate(results_plibs):
            plib_group = f.create_group(f'plib_{i}')
            
            # Save all fields in this problem library
            for key, value in plib.items():
                if isinstance(value, np.ndarray):
                    # Save numpy arrays directly
                    # Note: HDF5 does not support compression for scalar datasets (ndim=0).
                    if value.ndim == 0:
                        plib_group.create_dataset(key, data=value)
                    else:
                        plib_group.create_dataset(key, data=value, compression='gzip')
                elif isinstance(value, list):
                    # Convert lists to appropriate datasets
                    if all(isinstance(item, str) for item in value):
                        # List of strings
                        string_dt = h5py.special_dtype(vlen=str)
                        plib_group.create_dataset(key, data=np.array(value, dtype=string_dt))
                    else:
                        # Other lists (assuming numeric)
                        try:
                            arr = np.array(value)
                            # Handle scalar arrays resulting from single-element lists
                            if arr.ndim == 0:
                                plib_group.create_dataset(key, data=arr)
                            else:
                                plib_group.create_dataset(key, data=arr, compression='gzip')
                        except:
                            # If conversion fails (e.g., mixed types), store as pickled object
                            plib_group.create_dataset(f"{key}_pickled", data=np.void(pickle.dumps(value)))
                elif key == 'plib_options':
                    # Library options may contain arbitrary pickleable values.
                    # Store the mapping atomically so tuples, nested mappings,
                    # and library-defined scalar types survive an exact round trip.
                    plib_group.create_dataset(
                        f'{key}_pickled',
                        data=np.void(pickle.dumps(value)),
                    )
                elif isinstance(value, dict):
                    # Handle nested dictionaries
                    nested_group = plib_group.create_group(key)
                    for nested_key, nested_value in value.items():
                        if isinstance(nested_value, np.ndarray):
                            if nested_value.ndim == 0:
                                nested_group.create_dataset(nested_key, data=nested_value)
                            else:
                                nested_group.create_dataset(nested_key, data=nested_value, compression='gzip')
                        elif isinstance(nested_value, list) and all(isinstance(item, str) for item in nested_value):
                            string_dt = h5py.special_dtype(vlen=str)
                            nested_group.create_dataset(nested_key, data=np.array(nested_value, dtype=string_dt))
                        elif isinstance(nested_value, str):
                            # Same encoding as a top-level text value (for
                            # example the plain reference's feature_pipeline),
                            # not a pickled blob that only Python can read.
                            string_dt = h5py.special_dtype(vlen=str)
                            nested_group.create_dataset(nested_key, data=np.array(nested_value, dtype=string_dt))
                        else:
                            try:
                                arr = np.array(nested_value)
                                if arr.ndim == 0:
                                    nested_group.create_dataset(nested_key, data=arr)
                                else:
                                    nested_group.create_dataset(nested_key, data=arr, compression='gzip')
                            except:
                                nested_group.create_dataset(f"{nested_key}_pickled", data=np.void(pickle.dumps(nested_value)))
                else:
                    # Scalar values
                    if isinstance(value, str):
                        string_dt = h5py.special_dtype(vlen=str)
                        plib_group.create_dataset(key, data=np.array(value, dtype=string_dt))
                    else:
                        try:
                            plib_group.create_dataset(key, data=value)
                        except:
                            plib_group.create_dataset(f"{key}_pickled", data=np.void(pickle.dumps(value)))


def save_options(options: Dict[str, Any], file_path: Union[str, Path]) -> None:
    """
    Save the options dictionary to a pickle file.
    
    This is necessary because options dictionaries often contain Python objects 
    (like function handles or Enum members) that cannot be saved to HDF5 or JSON.
    
    Parameters
    ----------
    options : Dict[str, Any]
        The options dictionary to save.
    file_path : Union[str, Path]
        The path to the pickle file.
    """
    payload = pickle.dumps(options)
    with open(file_path, 'wb') as f:
        f.write(payload)
