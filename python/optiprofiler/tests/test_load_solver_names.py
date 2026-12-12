"""A load that renames the solvers uses the new names in the whole new experiment."""
import json

import h5py
import numpy as np
import pytest

from optiprofiler import benchmark


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


def half(fun, x0):
    point = np.asarray(x0, dtype=float) / 2
    fun(point)
    return point


@pytest.fixture
def saved(tmp_path, monkeypatch):
    library = tmp_path / 'names_library'
    library.mkdir()
    (library / 'names_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def names_library_select(options): return ["P", "Q"]\n'
        'def names_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    benchmark([stay, zero, half], plibs=['names_library'], custom_problem_libs_path=library, n_jobs=1, max_tol_order=1,
              max_eval_factor=2, draw_hist_plots='none', silent=True, savepath=str(tmp_path), benchmark_id='saved',
              plot_options={'rc': {'text.usetex': False}})
    monkeypatch.chdir(tmp_path)
    return tmp_path


def load(saved, name, source='saved', **options):
    """The scores of a load, the folder of the new experiment and its machine-readable report."""
    scores = benchmark(load='latest', benchmark_id=source, savepath=str(saved / name), max_tol_order=1, n_jobs=1,
                       draw_hist_plots='none', silent=True, plot_options={'rc': {'text.usetex': False}},
                       report_path=str(saved / f'{name}.json'), **options)[0]
    experiment, = (path for path in (saved / name / source).iterdir() if path.is_dir())
    return scores, experiment, json.loads((saved / f'{name}.json').read_text(encoding='utf-8'))


def archived(experiment, key):
    with h5py.File(experiment / 'test_log' / 'data_for_loading.h5', 'r') as file:
        group = file['plib_0']
        return [name.decode() if isinstance(name, bytes) else name for name in group[key][...]] if key in group else None


def test_renaming_load_uses_the_new_names_everywhere(saved, monkeypatch):
    scores, experiment, report = load(saved, 'renamed', solver_names=['first', 'second', 'third'])
    assert experiment.name.startswith('first_second_third_')
    text = (experiment / 'test_log' / 'report.txt').read_text()
    assert 'Solver names:            first, second, third\n' in text
    assert 'Source solver names:     stay, zero, half\n' in text
    assert 'stay' not in text.replace('Source solver names:     stay, zero, half\n', '')
    assert archived(experiment, 'solver_names') == ['first', 'second', 'third']
    assert archived(experiment, 'source_solver_names') == ['stay', 'zero', 'half']
    metadata, = report['configuration']['retained_result_metadata']
    assert metadata['solver_names'] == ['first', 'second', 'third']
    assert metadata['source_solver_names'] == ['stay', 'zero', 'half']
    assert report['scores']['solver_names'] == ['first', 'second', 'third']

    # A load of the new experiment shows the new names, and keeps the names of the run through a
    # selection of solvers and a second renaming.
    monkeypatch.chdir(saved / 'renamed')
    again, experiment, _ = load(saved, 'again')
    np.testing.assert_array_equal(again, scores)
    assert experiment.name.startswith('first_second_third_')
    assert archived(experiment, 'solver_names') == ['first', 'second', 'third']
    _, experiment, _ = load(saved, 'selected', solvers_to_load=[2, 0], solver_names=['c', 'a'])
    assert experiment.name.startswith('c_a_')
    assert archived(experiment, 'solver_names') == ['c', 'a']
    assert archived(experiment, 'source_solver_names') == ['half', 'stay']
    assert 'Source solver names:     half, stay\n' in (experiment / 'test_log' / 'report.txt').read_text()


def test_load_without_new_names_records_no_source_names(saved):
    _, experiment, report = load(saved, 'same')
    text = (experiment / 'test_log' / 'report.txt').read_text()
    assert 'Solver names:            stay, zero, half\n' in text
    assert 'Source solver names' not in text
    assert archived(experiment, 'source_solver_names') is None
    assert 'source_solver_names' not in report['configuration']['retained_result_metadata'][0]
    # The names of the run given again are not a renaming either.
    _, experiment, _ = load(saved, 'given', solver_names=['stay', 'zero', 'half'])
    assert archived(experiment, 'source_solver_names') is None
