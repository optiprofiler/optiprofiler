"""The quantized feature snaps a point half way between two mesh points as MATLAB does."""
import numpy as np
import pytest

from optiprofiler import Feature, FeaturedProblem, Problem


def first(x):
    return float(x[0])


def snapped(point, **options):
    problem = Problem(first, np.zeros(1), name='first')
    featured = FeaturedProblem(problem, Feature('quantized', **options), 100, 0)
    return featured.fun(np.array([point], dtype=float))


@pytest.mark.parametrize('point, expected', [
    # Half way: away from zero (round half to even would give 0, 0.5, 0.5, 1 and their opposites).
    (0.125, 0.25), (0.375, 0.5), (0.625, 0.75), (0.875, 1.0),
    (-0.125, -0.25), (-0.375, -0.5), (-0.625, -0.75), (-0.875, -1.0),
    # Not half way: the nearest mesh point.
    (0.1, 0.0), (0.13, 0.25), (-0.37, -0.25), (0.0, 0.0), (0.25, 0.25),
    # The largest number below one half of the mesh size stays at zero.
    (0.25 * 0.49999999999999994, 0.0),
])
def test_absolute_mesh_ties_go_away_from_zero(point, expected):
    assert snapped(point, mesh_size=0.25) == expected


@pytest.mark.parametrize('point, expected', [
    # The mesh size is 0.5 * max(1, |x|): 3 * 0.5, then 2.5 / 1.25 = 2 and 3.5 / 1.75 = 2.
    (0.75, 1.0), (-0.75, -1.0), (0.25, 0.5), (2.5, 2.5), (3.5, 3.5),
])
def test_relative_mesh_ties_go_away_from_zero(point, expected):
    assert snapped(point, mesh_size=0.5, mesh_type='relative') == expected


def test_nonfinite_points_are_kept():
    assert np.isnan(snapped(np.nan, mesh_size=0.25))
    assert snapped(np.inf, mesh_size=0.25) == np.inf
