"""An output obtained without any evaluation counts as one evaluation in output-based profiles."""
import numpy as np
import pytest

from optiprofiler import benchmark


def no_evaluation(fun, x0):
    return x0


def one_evaluation(fun, x0):
    fun(x0)
    return x0


@pytest.fixture
def library(tmp_path):
    path = tmp_path / 'still_library'
    path.mkdir()
    (path / 'still_library_tools.py').write_text(
        'from optiprofiler import Problem\n'
        'def still_library_select(options): return ["P", "Q"]\n'
        'def still_library_load(name):\n'
        '    return Problem(lambda x: float(x@x), [2., 1.] if name == "P" else [1., 3., 2.], name=name)\n')
    return path


def test_output_without_evaluation_has_one_unit_of_work(library):
    # No solver improves on the initial point, so both outputs pass every tolerance. The first solver
    # reaches its output with no evaluation at all: with zero work the performance ratios were 0/0 and 1/0.
    scores, profile_scores, curves = benchmark(
        [no_evaluation, one_evaluation], plibs=['still_library'], custom_problem_libs_path=library, n_jobs=1,
        max_tol_order=2, score_only=True, silent=True)
    assert np.all(np.isfinite(profile_scores))
    for curve in curves:
        for kind in ('perf', 'data'):
            for solver in curve['out'][kind]:
                for x, y in solver:
                    assert np.all(np.isfinite(x)) and np.all(np.diff(x) >= 0)
                    # Both solvers solve both problems with the same work.
                    assert y[-1] == 1.0
        for x, y in curve['out']['perf'][0] + curve['out']['perf'][1]:
            # Every performance ratio is one: the curve steps at zero on the logarithmic axis, which then
            # ends at 1.1.
            assert np.all(np.abs(x[:-1]) < 1e-12) and x[-1] == pytest.approx(1.1)
    # Equal work: the two output-based performance and data profiles coincide.
    np.testing.assert_array_equal(profile_scores[0, :, 1, :2], profile_scores[1, :, 1, :2])
