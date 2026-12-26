"""A load that filters the problems keeps the results of the plain feature for every problem that it keeps."""
import numpy as np
import pytest

from optiprofiler import benchmark

LIBRARY = """
from optiprofiler import Problem
def boxes_select(options): return ['B1', 'B2', 'B3']
def boxes_load(name):
    k = int(name[1:])
    return Problem(lambda x: float(100 * (x[1] - x[0] ** 2) ** 2 + (k - x[0]) ** 2), [-1.2, 1.0 * k], xl=[-2.0, -2.0], xu=[4.0, 16.0], name=name)
"""


def search(step, shrink):
    def solver(fun, x0, *constraints):
        x, h = np.array(x0, dtype=float), step
        f = fun(x)
        for _ in range(12):
            for d in (np.array([h, 0.0]), np.array([-h, 0.0]), np.array([0.0, h]), np.array([0.0, -h])):
                value = fun(x + d)
                if value < f:
                    x, f = x + d, value
                    break
            else:
                h *= shrink
        return x
    return solver


@pytest.fixture
def experiment(tmp_path, monkeypatch):
    # The rotation turns the bounds into linear constraints: the experiment records the type 'l', and the
    # results of the plain feature the type 'b'.
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'boxes').mkdir()
    (tmp_path / 'boxes' / 'boxes_tools.py').write_text(LIBRARY, encoding='utf-8')
    benchmark([search(1.0, 0.5), search(0.3, 0.7)], solver_names=['long', 'short'], plibs=['boxes'], custom_problem_libs_path=tmp_path, ptype='b',
              feature_name='linearly_transformed', condition_factor=30.0, n_runs=2, run_plain=True, max_eval_factor=30, n_jobs=1, max_tol_order=3,
              draw_hist_plots='none', silent=True)


def scores(**options):
    return benchmark(load='latest', benchmark_id='out', max_tol_order=3, score_only=True, silent=True, normalized_scores=False, **options)[1]


@pytest.mark.parametrize('filters', [{'ptype': 'l'}, {'maxb': 0}, {'minlcon': 1}, {'problem_names': ['B1', 'B2', 'B3']}])
def test_a_filter_that_keeps_every_problem_changes_nothing(experiment, filters):
    expected = scores(run_plain=True)
    # The baseline matters here.
    assert not np.array_equal(expected, scores(run_plain=False))
    np.testing.assert_array_equal(scores(run_plain=True, **filters), expected)


def test_the_baseline_follows_the_problems(experiment):
    expected = scores(run_plain=True, problem_names=['B2'])
    np.testing.assert_array_equal(scores(run_plain=True, ptype='l', excludelist=['B1', 'B3']), expected)
