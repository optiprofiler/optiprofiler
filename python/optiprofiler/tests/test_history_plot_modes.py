"""A history plot shows the same points whether it is drawn while solving, afterwards, or by a load."""
import h5py
import numpy as np
import pytest

from optiprofiler import benchmark, plotting


def walker(fun, x0):
    """Fifty evaluations per variable on the segment from the initial point to the origin."""
    point = np.asarray(x0, dtype=float)
    steps = 50 * point.size
    for k in range(steps):
        fun(point * (1.0 - k / steps))
    return np.zeros_like(point)


def stay(fun, x0):
    fun(x0)
    return x0


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'mixed_library'
    path.mkdir()
    (path / 'mixed_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def mixed_library_select(options): return ["SMALL", "LARGE"]\n'
        'def mixed_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "SMALL" else [1., 3., 2., 1., 2., 3.], name=name)\n')
    return path


@pytest.fixture
def prepared(monkeypatch):
    """The padded length and the evaluation numbers of every prepared history panel."""
    calls = []
    original = plotting.prepare_history_plot_data

    def record(y, is_cum, y_shift, n_eval, profile_options):
        result = original(y, is_cum, y_shift, n_eval, profile_options)
        calls.append((y.shape[2], tuple(tuple(int(index) for index in indices) for indices in result[0])))
        return result

    monkeypatch.setattr(plotting, 'prepare_history_plot_data', record)
    return calls


def test_history_plots_do_not_depend_on_when_they_are_drawn(tmp_path, monkeypatch, library, prepared):
    # The budget is 500 evaluations for SMALL and 1500 for LARGE; one array of length 1500 holds both
    # histories of a solver. Display aggregation starts above 1002 points.
    options = dict(n_jobs=1, max_tol_order=1, max_eval_factor=250, silent=True, plot_options={'rc': {'text.usetex': False}})
    drawn = {}
    for mode in ('parallel', 'sequential'):
        del prepared[:]
        benchmark([walker, stay], plibs=['mixed_library'], custom_problem_libs_path=library,
                  draw_hist_plots=mode, savepath=str(tmp_path / mode), **options)
        drawn[mode] = sorted(prepared)
    # The load is not given the factor of the saved run: it reads it from the archive.
    del options['max_eval_factor']
    monkeypatch.chdir(tmp_path / 'sequential')
    del prepared[:]
    benchmark(None, load='latest', benchmark_id='out', draw_hist_plots='sequential', savepath=str(tmp_path / 'loaded'), **options)
    drawn['load'] = sorted(prepared)

    assert drawn['sequential'] == drawn['parallel']
    assert drawn['load'] == drawn['parallel']
    # SMALL is below the aggregation limit: each of the 100 evaluations of the first solver has its point.
    small = [indices for length, indices in drawn['sequential'] if length == 500]
    assert small and all(set(indices[0]) == set(range(1, 101)) for indices in small)
    assert {length for length, _ in drawn['sequential']} == {500, 1500}

    # A load that keeps SMALL only still draws it from its own padded length, ...
    del prepared[:]
    benchmark(None, load='latest', benchmark_id='out', draw_hist_plots='sequential', maxdim=2, savepath=str(tmp_path / 'small'), **options)
    assert sorted(prepared) == [panel for panel in drawn['parallel'] if panel[0] == 500]

    # ... and so does a load of an archive written before the factor was recorded: the length
    # of the saved histories and the largest dimension of the library give the factor.
    archive, = (tmp_path / 'sequential' / 'out').glob('*/test_log/data_for_loading.h5')
    with h5py.File(archive, 'r+') as file:
        for group in file.values():
            assert float(group['max_eval_factor'][()]) == 250.0
            del group['max_eval_factor']
    for selection, expected in (({}, drawn['parallel']), ({'maxdim': 2}, [panel for panel in drawn['parallel'] if panel[0] == 500])):
        del prepared[:]
        benchmark(None, load='latest', benchmark_id='out', draw_hist_plots='sequential',
                  savepath=str(tmp_path / f'old{len(selection)}'), **selection, **options)
        assert sorted(prepared) == expected
