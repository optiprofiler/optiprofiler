"""The history panels of the evaluation report use the padded length of the problem itself in every drawing mode."""
import json

import pytest

from optiprofiler import benchmark


def walk(fun, x0):
    x = x0.copy()
    for k in range(120):
        x[k % x.size] -= 0.01 * (k % 7)
        fun(x)
    return x


def stay(fun, x0):
    for _ in range(40):
        fun(x0)
    return x0


@pytest.fixture
def library(tmp_path, monkeypatch):
    folder = tmp_path / 'sizes'
    folder.mkdir()
    (folder / 'sizes_tools.py').write_text(
        'import numpy as np\n'
        'from optiprofiler import Problem\n'
        'def sizes_select(options): return ["SMALL", "LARGE"]\n'
        'def sizes_load(name): return Problem(lambda x: float(x@x), np.ones(2 if name == "SMALL" else 8), name=name)\n')
    monkeypatch.chdir(tmp_path)
    return dict(plibs=['sizes'], custom_problem_libs_path=folder, n_jobs=1, max_tol_order=1, silent=True, max_eval_factor=500)


def panels(path):
    plots = json.loads(path.read_text(encoding='utf-8'))['plots']
    return {(json.loads(plot['problem_id'])[1], plot['channel'], plot['mode']): plot for plot in plots if plot['kind'] == 'history'}


def test_history_panels_do_not_depend_on_the_drawing_mode(library, tmp_path):
    found = {}
    for mode, options in (('sequential', {'draw_hist_plots': 'sequential'}), ('none', {'draw_hist_plots': 'none'}),
                          ('score_only', {'score_only': True})):
        benchmark([walk, stay], report_path=str(tmp_path / f'{mode}.json'), benchmark_id=mode, **library, **options)
        found[mode] = panels(tmp_path / f'{mode}.plot_data.json')
    benchmark(load='latest', benchmark_id='none', draw_hist_plots='none', max_tol_order=1, silent=True, report_path=str(tmp_path / 'load.json'))
    found['load'] = panels(tmp_path / 'load.plot_data.json')
    for mode, plots in found.items():
        assert {key[0]: plot['padded_length'] for key, plot in plots.items()} == {'SMALL': 1000, 'LARGE': 4000}, mode
        for key, plot in plots.items():
            assert plot['series'] == found['sequential'][key]['series'], (mode, key)
    # A problem whose own padded length is below the threshold is not thinned at all.
    assert len(found['none'][('SMALL', 'objective', 'raw')]['series'][0]['x']) == 121
