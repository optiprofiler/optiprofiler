"""A selection without any problem gives a warning and leaves no experiment folder."""
import json

import numpy as np
import pytest

from optiprofiler import benchmark

NOTHING_SELECTED = 'No problem is selected from any problem library by the given options'
NOTHING_LOADED = 'No problem is selected to load by the given options'


def stay(fun, x0):
    fun(x0)
    return x0


def zero(fun, x0):
    point = np.zeros_like(x0)
    fun(point)
    return point


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'empty_library'
    path.mkdir()
    (path / 'empty_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def empty_library_select(options):\n'
        '    return [name for name, n in (("P", 2), ("Q", 3)) if options.get("mindim", 1) <= n <= options.get("maxdim", 99)]\n'
        'def empty_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def printed(capsys):
    return ' '.join(capsys.readouterr().out.split())


@pytest.mark.parametrize('silent', [True, False])
def test_run_without_problems_warns_and_keeps_no_folder(tmp_path, capsys, library, silent):
    options = dict(plibs=['empty_library'], custom_problem_libs_path=library, n_jobs=1, max_tol_order=1, max_eval_factor=2,
                   draw_hist_plots='none', silent=silent, plot_options={'rc': {'text.usetex': False}})
    out = tmp_path / 'results'
    scores, profile_scores, curves = benchmark([stay, zero], mindim=50, maxdim=60, savepath=str(out), **options)
    np.testing.assert_array_equal(scores, [0.0, 0.0])
    assert profile_scores is None and curves is None
    assert '[WARNING] ' + NOTHING_SELECTED in printed(capsys)
    # Neither the folder of the experiment nor the folder of the benchmark, which this call created, is left.
    assert not (out / 'out').exists()

    # A folder of the benchmark that holds an earlier experiment stays as it was.
    benchmark([stay, zero], savepath=str(out), **options)
    before = sorted(path.name for path in (out / 'out').iterdir())
    assert len(before) == 1
    capsys.readouterr()
    benchmark([stay, zero], mindim=50, maxdim=60, savepath=str(out), report_path=str(tmp_path / 'empty.json'), **options)
    assert '[WARNING] ' + NOTHING_SELECTED in printed(capsys)
    assert sorted(path.name for path in (out / 'out').iterdir()) == before
    report = json.loads((tmp_path / 'empty.json').read_text(encoding='utf-8'))
    assert report['artifact_root'] is None and report['artifacts'] == []
    assert not [entry for entry in report['diagnostics'] if entry.get('code') == 'artifact_directory_ownership_changed']


@pytest.mark.parametrize('silent', [True, False])
def test_load_without_problems_warns_and_writes_nothing(tmp_path, monkeypatch, capsys, library, silent):
    options = dict(n_jobs=1, max_tol_order=1, draw_hist_plots='none', plot_options={'rc': {'text.usetex': False}})
    benchmark([stay, zero], plibs=['empty_library'], custom_problem_libs_path=library, max_eval_factor=2, silent=True,
              savepath=str(tmp_path), benchmark_id='saved', **options)
    monkeypatch.chdir(tmp_path)
    capsys.readouterr()
    scores, profile_scores, curves = benchmark(load='latest', benchmark_id='saved', mindim=50, maxdim=60, silent=silent,
                                               savepath=str(tmp_path / 'loaded'), **options)
    assert scores.size == 0 and profile_scores is None and curves is None
    assert '[WARNING] ' + NOTHING_LOADED in printed(capsys)
    # The checks of the options create `savepath`; nothing is written into it.
    assert not list((tmp_path / 'loaded').iterdir())


def test_score_only_run_without_problems_warns(tmp_path, capsys, library):
    scores = benchmark([stay, zero], plibs=['empty_library'], custom_problem_libs_path=library, mindim=50, maxdim=60, n_jobs=1,
                       max_tol_order=1, max_eval_factor=2, score_only=True, silent=True, savepath=str(tmp_path / 'results'))[0]
    np.testing.assert_array_equal(scores, [0.0, 0.0])
    assert '[WARNING] ' + NOTHING_SELECTED in printed(capsys)
    assert not list((tmp_path / 'results').iterdir())
