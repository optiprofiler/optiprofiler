import numpy as np
from .recording import initialize_recording_state, record_fun_and_maxcv, recorded_query
from .validation import normalize_integer
from scipy.linalg import qr
import copyreg
import re
import sys
import warnings
from collections.abc import Mapping
from decimal import Context, Decimal, InvalidOperation, ROUND_HALF_UP
from numpy.linalg import lstsq
from scipy.optimize import Bounds, LinearConstraint, NonlinearConstraint, minimize
from scipy import __version__ as _SCIPY_VERSION

from .utils import FeatureName, FeatureOption, get_logger, shorten_log_message
from .feature_definitions import (_SPEC_TYPE_MESSAGE, Declaration, fold_option_names, normalize_entries,
                                  normalize_shorthand, reject_experiment_options, reject_flat_stage_options)
from .feature_definitions import is_stochastic as _stage_is_stochastic
from .feature_definitions import retains_reference as _stage_retains_reference
from .experiment import STRATEGY_COMPOSED, select_execution_strategy
from .legacy_compat import LegacyObject, historical_effective_options


def _restore_marked_problem(cls, home):
    """What another process gets of the problem of a run: nothing but the mark, by which it refuses to evaluate."""
    instance = object.__new__(cls)
    instance._home = home
    return instance


def _restore_featured_problem(cls, state=None):
    """Restore a trusted featured-problem pickle without rebuilding its oracle.

    Building a ``FeaturedProblem`` normally evaluates every feature modifier.
    Re-running those callbacks while unpickling would be wrong for a stateful
    ``mod_affine`` callback: the saved bounds and truth could be paired with a
    different transformation.  The state was already validated when the
    object was constructed, so the trusted pickle path restores that exact
    state directly.  As with every Python pickle, the input must not be
    treated as untrusted data.

    The instance is returned empty and pickle hands its state to
    ``__setstate__`` afterwards (see ``FeaturedProblem.__reduce__``).  A
    ``state`` argument is only found in a pickle written by the first version
    of this reducer, which is still read.
    """
    instance = object.__new__(cls)
    if state is not None:
        if not isinstance(state, dict):
            raise TypeError('The featured-problem pickle does not contain an instance state dictionary.')
        # The first reducer put this dictionary among the arguments. With a
        # callback-owner cycle pickle can still be filling that very dictionary
        # when it calls us. Keep its identity: copying its current (possibly
        # empty) contents loses the state that pickle writes afterwards. New
        # reductions use the third-item state path and do not need this rule.
        object.__setattr__(instance, '__dict__', state)
    return instance


def _round_truncated(value, digits):
    """Round decimal ties using MATLAB's default away-from-zero direction."""
    # Use the decimal representation rather than scaling a binary float:
    # this preserves decimal ties (e.g. 1.005) and avoids scale overflow.
    decimal_value = Decimal(str(float(value)))
    if decimal_value.as_tuple().exponent >= -int(digits):
        return float(value)
    # A float has at most 17 significant decimal digits; allow a carry and
    # isolate rounding from the caller's global decimal context.
    return float(decimal_value.quantize(
        Decimal((0, (1,), -int(digits))), rounding=ROUND_HALF_UP,
        context=Context(prec=18, rounding=ROUND_HALF_UP, Emin=-999999, Emax=999999,
                        capitals=1, clamp=0, flags=[], traps=[InvalidOperation]),
    ))


def _scipy_version_less_than(major, minor):
    """
    Check whether the installed SciPy version is older than ``major.minor``.
    """
    match = re.match(r'(\d+)\.(\d+)', _SCIPY_VERSION)
    if match is None:
        return False
    scipy_major, scipy_minor = (int(match.group(1)), int(match.group(2)))
    return (scipy_major, scipy_minor) < (major, minor)


# Affine changes of variables ``x = A @ y + b`` (``linearly_transformed`` and
# ``custom`` with ``mod_affine``).
#
# The bounds of the transformed problem have two representations. If ``A`` is
# diagonal they stay bounds, scaled by ``diag(inv)`` (the diagonal shortcut).
# For every invertible ``A`` they can be posed as linear rows of ``A`` (the
# generic representation), which needs ``A`` only. The bounds used to be
# classified by an exact test on ``inv`` and the linear rows by an exact test on
# ``A``. A diagonal ``A`` with one roundoff-sized off-diagonal entry in ``inv``
# then made the bounds infinite while no bound row was added: the bounds left
# the posed problem without a word, and the truth channel went on scoring them.
# Hence:
#
# - one transformation per problem and seed, produced and validated once and
#   read by the initial point, the bounds, both kinds of linear constraints and
#   every evaluation (`modifier_affine`). User code may have a state, and a
#   second answer may be another map;
# - one decision, read by the bounds and by both kinds of linear constraints
#   (`_affine_is_diagonal`). It is exact. The feasible set is a box exactly when
#   ``A`` is diagonal; an off-diagonal entry couples two variables, and what it
#   moves depends on the size of the other variable, which no tolerance on the
#   entry knows (4e-16 next to bounds of 1e16 moves the set by 4). ``inv``
#   cannot change the set and decides nothing, except that the shortcut scales
#   by ``diag(inv)`` and so requires it to be the reciprocal of ``diag(A)`` to
#   roundoff. Whatever is not the shortcut is the generic representation, so
#   the decision chooses a representation and never whether a bound is posed;
# - everything the decision rests on is validated first, and what cannot be
#   represented raises instead of being approximated (`_checked_affine`,
#   `_shifted`, `_scaled_bounds`, `_composed_rows`, `_pulled_back`,
#   `_refuse_to_replace_bound_rows`). Failing closed matters here because the
#   loss is silent: the solver is handed an easier problem and is then scored
#   on the original. Representable means both ends of the range. Overflow: a
#   finite quantity has to stay finite. Underflow: a nonzero bound has to stay
#   a normal number (at least `tiny`, 2.2e-308), and an entry of a transported
#   row or right-hand side must not have all of its terms below `tiny`; below
#   it the spacing of numbers is absolute, so digits are lost, and at zero an
#   interval collapses to a point and a row to no constraint. An entry that is
#   zero because normal terms cancel has lost nothing and is not refused;
# - the initial point is verified where it is used: no tolerance on the
#   matrices bounds an error at a point (`_pulled_back`);
# - derivatives follow the same map. `FeaturedProblem.grad` and the other five
#   are those of the original callbacks in the variables of the solver, by the
#   chain rule of ``x = A @ y + b``; without a change of variables they are the
#   established passthrough, and a composition provides none.

_BOUND_OVERFLOW = ('A finite bound is not representable after the affine transformation: it overflows, '
                   'and posing it as infinite would drop it silently.')
_LINEAR_OVERFLOW = ('A linear constraint is not representable after the affine transformation: it overflows, '
                    'and a coefficient or a right-hand side that is not finite is not the constraint.')
_X0_OVERFLOW = 'The initial point is not representable after the affine transformation: it overflows.'
_BOUND_UNDERFLOW = ('A finite bound is not representable after the affine transformation: it underflows (its magnitude '
                    'falls below the smallest normal number), and posing it as zero would move it.')
_LINEAR_UNDERFLOW = ('A linear constraint is not representable after the affine transformation: a coefficient or a '
                     'right-hand side underflows (all of its terms fall below the smallest normal number).')
_X0_MISMATCH = ('The initial point is not representable after the affine transformation: the point found in the new '
                'variables is not mapped back within the componentwise rounding allowance '
                '(e.g. underflow or unresolved cancellation).')
# What counts as the rounding of a sum of products: this many times n * eps times
# the sum of the absolute values of its terms. Measured over pairs that are
# consistent to roundoff (built by formula as `linearly_transformed` builds its
# own, or by LU, condition numbers up to 1e14, NumPy 1.24 to 2.5 and MATLAB
# R2026a): at most 6.6 for the products of `_checked_affine` and 3.1 for the
# point of `_pulled_back`. An inverse that is off by 1e-9 of an entry is at 4.5e6.
_ROUNDING = 64


def _equilibrated_affine_condition(A):
    """Estimate conditioning from ``A`` itself, independently of a claimed inverse.

    Remove row and column units by powers of two before the estimate. These
    scalings are exact unless the exponent range loses information; the
    reverse scaling checks that case explicitly. In particular, a valid
    diagonal change of units need not have a small unscaled condition number.
    This is a numerical singularity check, not an exact rank certificate.
    """
    if A.shape[0] == 0:
        return 1.0
    scaled = A
    for axis in (1, 0):
        largest = np.max(np.abs(scaled), axis=axis, keepdims=True)
        if np.any(largest == 0.0):
            return np.inf
        _, powers = np.frexp(largest)
        with np.errstate(under='ignore', over='ignore', invalid='ignore'):
            normalized = np.ldexp(scaled, -powers)
            restored = np.ldexp(normalized, powers)
        if not np.array_equal(restored, scaled):
            raise ValueError('The affine transformation cannot be checked for numerical invertibility without '
                             'losing data during equilibration.')
        scaled = normalized
    try:
        return np.linalg.cond(scaled, 1)
    except np.linalg.LinAlgError:
        return np.inf


def _checked_affine(A, b, inv, n, supplied):
    """
    The change of variables ``x = A @ y + b`` as validated float arrays.

    Checked in this order, each with its own message: real arrays of shapes
    ``(n, n)``, ``(n,)`` and ``(n, n)``; finite entries (NaN fails no
    inequality, so it has to be asked for); the scale check
    ``norm(abs(inv) @ abs(A), inf) < 1 / eps``; and, if ``inv`` was
    ``supplied`` by user code, consistency from both sides (see below) and an
    independent condition estimate of the equilibrated matrix ``A``.

    The scale check on the pair preserves the established policy. When
    ``inv`` is a valid inverse, this componentwise condition estimate does not
    change when the rows of ``A`` (the units of the original variables) are
    scaled. It cannot by itself establish that a claimed inverse is valid.
    The usual ``norm(A) * norm(inv)`` would
    refuse exact transformations that are merely badly scaled: here a diagonal
    scaling has condition number 1 whatever its entries, and the scaled
    rotation of ``linearly_transformed`` at most ``n``. The framework's own
    inverse of a rotation is exact up to roundoff times the usual condition
    number and is not held to the residual test.

    Consistency: ``norm(E, 'fro') <= 1e-8 * n`` for
    ``E = max(abs(A @ inv - I) - 64 * n * eps * abs(A) @ abs(inv), 0)`` and for
    ``E = max(abs(inv @ A - I) - 64 * n * eps * abs(inv) @ abs(A), 0)``. Both
    products are needed: with ``A = diag(1e-8, 1e8)`` the first is an identity
    to 1e-16 for an ``inv`` with which the second misses it by 1. Each entry is
    measured against the terms it is summed from, which is what a change of
    units scales: a rotation with one variable in units of 1e13 misses the
    identity by 1e-3 in one of the products, new variable or original one, and
    is consistent to roundoff. The allowance is the rounding level of the
    products themselves (see `_ROUNDING`), not a relative 1e-8 tolerance on
    inverse entries. Cancellation in a nearly singular map can make this
    allowance uninformative. The default initial point is checked separately
    (`_pulled_back`); matrix acceptance is not an accuracy certificate.
    """
    def real_array(value, what, shape):
        try:
            array = np.asarray(value)
        except Exception as exc:
            raise ValueError(f'The {what} must be a real array of shape {shape}.') from exc
        if array.dtype.kind not in ('f', 'i', 'u', 'b'):
            raise ValueError(f'The {what} must be a real array of shape {shape}, not of type {array.dtype}.')
        array = array.astype(float)
        array = np.atleast_2d(array) if len(shape) == 2 else np.atleast_1d(np.squeeze(array))
        if array.shape != shape:
            size = f'shape {shape}' if len(shape) == 2 else f'size {shape[0]}'
            raise ValueError(f'The {what} must be a real array of {size}, not of shape {array.shape}.')
        if not np.all(np.isfinite(array)):
            raise ValueError(f'The {what} must be finite.')
        return array

    def residual(product, terms):
        # What rounding cannot explain: each entry is forgiven the rounding
        # level of the products it is summed from, and nothing more.
        if not np.all(np.isfinite(terms)):
            return np.nan
        return np.linalg.norm(np.maximum(np.abs(product - np.eye(n)) - _ROUNDING * n * np.finfo(float).eps * terms, 0.0))

    A = real_array(A, 'affine transformation matrix', (n, n))
    b = real_array(b, 'affine transformation vector', (n,))
    inv = real_array(inv, 'inverse of the affine transformation matrix', (n, n))
    # Finite entries can still overflow in a product. All tests are written so
    # that an infinite or NaN result fails them.
    with np.errstate(over='ignore', invalid='ignore'):
        terms = np.abs(inv) @ np.abs(A)
        condition = np.max(np.sum(terms, axis=1), initial=0.0)  # the infinity norm, 0 if n is 0
        residuals = (residual(A @ inv, np.abs(A) @ np.abs(inv)), residual(inv @ A, terms)) if supplied else (0.0, 0.0)
    if not condition * np.finfo(float).eps < 1.0:
        raise ValueError(f'The affine transformation is numerically singular: norm(abs(inv) @ abs(A), inf) is '
                         f'{condition:.3g}, not below 1 / eps.')
    if not (residuals[0] <= 1e-8 * n and residuals[1] <= 1e-8 * n):
        raise ValueError('The multiplication of the affine transformation matrix and its inverse is not an identity matrix.')
    if supplied:
        # A claimed inverse cannot certify that A is invertible: a large
        # matrix in the nullspace of a singular A makes both products zero,
        # yet their rounding allowances can erase the identity residual.
        # Check A independently, after the established checks so their error
        # messages and scale policy remain unchanged. Internal rotations and
        # nonzero diagonal scalings are invertible by construction and do not
        # need another cubic-cost factorization.
        independent_condition = _equilibrated_affine_condition(A)
        # Working-precision cutoff for this independent condition estimate;
        # this is not an SVD rank tolerance and carries no extra factor n.
        # An n*eps cutoff would reject otherwise supported ill-conditioned
        # maps merely when their dimension increases (covered through n=200).
        if not independent_condition * np.finfo(float).eps < 1.0:
            raise ValueError('The affine transformation is numerically singular after equilibration: '
                             f'its independently estimated 1-norm condition number is {independent_condition:.3g}, '
                             'not below 1 / eps.')
    return A, b, inv


def _affine_is_diagonal(A, inv):
    """
    The one structural decision: whether the bounds stay bounds.

    They do if ``A`` is diagonal, exactly, and ``diag(inv)`` is the reciprocal
    of ``diag(A)`` to roundoff, ``abs(inv[i, i] * A[i, i] - 1) <= 8 * eps``.
    The first is what makes the feasible set a box. The second is what makes
    ``diag(inv)`` times a bound that bound in the new variables: two factors
    that are each rounded to within two units in the last place differ from
    exact reciprocals by less than ``5 * eps`` (the pair that
    ``linearly_transformed`` builds is within ``1.5 * eps``), whereas a supplied
    inverse is only held to 1e-8, and a bound may be of any size. Off-diagonal
    entries of ``inv`` change no feasible set and are not read. Everything else
    takes the generic representation, which poses the bounds exactly whatever
    ``inv`` is.
    """
    if np.count_nonzero(A - np.diag(np.diagonal(A))) > 0:
        return False
    with np.errstate(over='ignore', invalid='ignore'):
        reciprocal = np.abs(np.diagonal(inv) * np.diagonal(A) - 1.0)
    return bool(np.all(reciprocal <= 8.0 * np.finfo(float).eps))


def _shifted(values, b, message):
    """``values - b`` for bounds, where an infinite entry means "none"; a finite entry has to stay finite."""
    with np.errstate(over='ignore', invalid='ignore'):
        shifted = values - b
    if np.any(np.isfinite(values) & ~np.isfinite(shifted)):
        raise ValueError(message)
    return shifted


def _shifted_bounds(problem, b):
    """Transport the box as a pair, whether it becomes bounds or linear rows."""
    lower = _shifted(problem.xl, b, _BOUND_OVERFLOW)
    upper = _shifted(problem.xu, b, _BOUND_OVERFLOW)
    # Individually finite endpoints are insufficient: [0, 1] - 1e16 is a
    # single floating-point number. Do not silently turn an interval into an
    # equality. A genuinely fixed original variable remains valid.
    if np.any((problem.xl < problem.xu) & (lower == upper)):
        raise ValueError('A finite bound interval collapses after the affine translation; its endpoints are not '
                         'distinguishable in floating-point arithmetic.')
    return lower, upper


def _scaled_bounds(scale, lower, upper):
    """
    Bounds of the diagonal shortcut, ``scale * [lower, upper]``, swapped where
    the scale is negative. A finite bound has to stay finite, and a nonzero one
    a normal number: ``1e-200 * [1e-200, 2e-200]`` is ``[0, 0]``.
    """
    with np.errstate(over='ignore'):  # an overflow is detected and raised just below
        scaled_lower, scaled_upper = scale * lower, scale * upper
    # A finite bound times a finite scale can overflow. It would then be
    # posed as "no bound", which is the silent loss this module rules out.
    if np.any(np.isfinite(lower) & ~np.isfinite(scaled_lower)) or np.any(np.isfinite(upper) & ~np.isfinite(scaled_upper)):
        raise ValueError(_BOUND_OVERFLOW)
    # And it can underflow: a nonzero bound below the smallest normal number
    # has lost its digits or is zero, and an interval can collapse to a point.
    tiny = np.finfo(float).tiny
    if np.any((lower != 0.0) & (np.abs(scaled_lower) < tiny)) or np.any((upper != 0.0) & (np.abs(scaled_upper) < tiny)):
        raise ValueError(_BOUND_UNDERFLOW)
    if np.any((lower < upper) & (scaled_lower == scaled_upper)):
        raise ValueError('A finite bound interval collapses after the affine scaling; its endpoints are not '
                         'distinguishable in floating-point arithmetic.')
    return np.minimum(scaled_lower, scaled_upper), np.maximum(scaled_lower, scaled_upper)


def _composed_rows(matrix, rhs, A, b=None):
    """
    The linear constraints with coefficients ``matrix`` and right-hand side
    ``rhs`` in the new variables: ``matrix @ A`` and ``rhs - matrix @ b``
    (``rhs`` itself if there is no shift). A row of finite data has to stay
    finite: an infinite right-hand side is counted as no constraint, a
    negative one is satisfied nowhere, and NaN compares as satisfied. And no
    entry may be lost to underflow: a coefficient or a right-hand side that
    has a product of nonzero factors among its terms while the sum of the
    absolute terms is below the smallest normal number (the right-hand side
    itself counts as a term of the shifted one).
    """
    with np.errstate(over='ignore', invalid='ignore'):
        rows = matrix @ A
        moved = rhs if b is None else rhs - matrix @ b
    finite = np.all(np.isfinite(matrix), axis=1) & np.isfinite(rhs)
    if not (np.all(np.isfinite(rows[finite])) and np.all(np.isfinite(moved[finite]))):
        raise ValueError(_LINEAR_OVERFLOW)
    # Underflow: an entry that has a product of nonzero factors among its
    # terms while the sum of the absolute terms is below the smallest normal
    # number is lost (a row of zeros is no constraint). Cancellation is not
    # underflow: it leaves the absolute terms normal.
    tiny = np.finfo(float).tiny
    with np.errstate(under='ignore'):
        nonzero = matrix[finite] != 0.0
        lost = ((nonzero.astype(float) @ (A != 0.0).astype(float)) > 0.0) & (np.abs(matrix[finite]) @ np.abs(A) < tiny)
        if b is not None:
            terms = np.abs(rhs[finite]) + np.abs(matrix[finite]) @ np.abs(b)
            lost_rhs = ((nonzero.astype(float) @ (b != 0.0).astype(float)) > 0.0) & (terms < tiny)
        else:
            lost_rhs = np.zeros(0, dtype=bool)
    if np.any(lost) or np.any(lost_rhs):
        raise ValueError(_LINEAR_UNDERFLOW)
    return rows, moved


def _pulled_back(A, inv, x0, b=None, supplied_inverse=True):
    """
    Recover the initial point without trusting an inaccurate inverse candidate.

    A finite original point must be recovered within a rounding allowance:
    ``abs(A @ y + b - x0) <= 64 * n * eps * (abs(A) @ abs(y) + abs(b) + abs(x0))``.
    That allowance alone is insufficient for a supplied candidate: an
    inaccurate inverse can inflate both the candidate and its error budget.
    Keep the candidate bitwise only if its image also differs from ``x0`` by
    at most ``sqrt(eps) * min(abs(x0), abs(x0 - b))`` per coordinate. Otherwise solve
    ``A @ y = x0 - b`` independently and verify the finite/rounding checks.
    The local threshold depends neither on the claimed inverse nor on an
    unrelated large coordinate, and is a solve trigger, not a promise about
    the final forward error. Requiring it after the solve would also refuse
    well-conditioned rotations that mix small and very large input entries.
    There is no absolute floor: changing units must not hide an inaccurate
    candidate. Check both the target and right-hand-side scales: a large
    target must not mask error in a centering map, nor a large shift mask error
    at a zero target. If either scale is zero, any nonzero error requests a solve.

    The independently solved point is subject to the established evaluation
    rounding policy: even an honest map may not represent the original point
    exactly. Refuse nonfinite or unverifiable results; do not claim exact
    feasibility or a universal forward-accuracy guarantee for such maps.
    Internally generated rotations/scalings need no additional check of an
    untrusted inverse: their caller disables only this solve trigger, keeping
    all finite/rounding checks and the established built-in results.
    """
    shift = np.zeros(x0.size) if b is None else b

    def mapped_back(point, check_accuracy=False):
        if not np.all(np.isfinite(point)):
            return False
        mapped = A @ point + shift
        if not np.all(np.isfinite(mapped)):
            return False
        error = np.abs(mapped - x0)
        alpha = _ROUNDING * x0.size * np.finfo(float).eps
        # Scale each nonnegative term before adding: the valid identity at
        # x0=1e308 otherwise overflows the unscaled sum. An overflowing
        # absolute matrix product is still unverifiable, not evidence that
        # the point maps back correctly. In particular Inf <= Inf is true.
        allowed = alpha * (np.abs(A) @ np.abs(point)) + alpha * np.abs(shift) + alpha * np.abs(x0)
        if not (np.all(np.isfinite(allowed)) and np.all(error <= allowed)):
            return False
        accuracy = np.sqrt(np.finfo(float).eps) * np.minimum(np.abs(x0), np.abs(x0 - shift))
        return not check_accuracy or bool(np.all(error <= accuracy))

    with np.errstate(over='ignore', invalid='ignore', under='ignore'):
        point = inv @ (x0 if b is None else x0 - b)
        if not np.all(np.isfinite(x0)) or mapped_back(point, check_accuracy=supplied_inverse):
            return point  # (a point that is not finite is the user's: it is transported as it is)
        try:
            point = np.linalg.solve(A, x0 - shift)
        except np.linalg.LinAlgError as exc:
            raise ValueError(_X0_MISMATCH) from exc
        if not np.all(np.isfinite(point)):
            raise ValueError(_X0_OVERFLOW)
        if not mapped_back(point):
            raise ValueError(_X0_MISMATCH)
    return point


class _StageRuntime:
    """
    Runtime implementation of one stage kind (private).

    Holds the validated stage-local options of one stage and implements the
    numerical modifiers the recorder and the composition views call. It is
    created fresh for every trial from a stage record of a ``Feature``
    specification; it never owns experiment state and is never a public type.
    """

    def __init__(self, name, options):
        self._name = name
        self._options = dict(options)
        self._kept_affine = None  # (problem, seed, (A, b, inv)): see modifier_affine

    def __setstate__(self, state):
        """Restore this runtime's cache without inspecting the user's objects."""
        self.__dict__.update(state)
        # NumPy pickle/deepcopy does not retain WRITEABLE=False. Restore only
        # the cache we own, after its arrays have been loaded; a general object
        # graph walk also visits callback metadata that pickle never saved.
        cached = state.get('_kept_affine')  # older runtimes had no cache
        if cached is not None:
            for array in cached[2]:
                array.setflags(write=False)

    @property
    def name(self):
        """
        Name of the feature.

        Returns
        -------
        str
            Name of the feature.
        """
        return self._name

    @property
    def options(self):
        """
        Options of the feature.

        Returns
        -------
        dict
            Options of the feature.
        """
        return dict(self._options)

    @property
    def is_stochastic(self):
        return _stage_is_stochastic(self._name, self._options)

    @property
    def changes_variables(self):
        """Whether the stage is a change of variables ``x = A @ y + b`` other than the identity by construction."""
        return self._name in (FeatureName.PERMUTED, FeatureName.LINEARLY_TRANSFORMED) or \
            (self._name == FeatureName.CUSTOM and FeatureOption.MOD_AFFINE in self._options)

    def modifier_x0(self, seed, problem):
        """
        Modify the initial point.

        Parameters
        ----------
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the initial point is modified.

        Returns
        -------
        `numpy.ndarray`
            Modified initial point.
        """

        if self._name == FeatureName.CUSTOM:
            # If the user specifies a custom modifier for the initial point, use it.
            if FeatureOption.MOD_X0 in self._options:
                rng_custom = self.get_default_rng(seed)
                return _custom_point(self._options[FeatureOption.MOD_X0](rng_custom, problem), problem.n)
            # If the user does not specify a custom modifier for the initial point but specifies
            # a custom affine transformation, we need to apply the inverse of the affine
            # transformation to the initial point.
            if FeatureOption.MOD_AFFINE in self._options:
                A, b, inv = self.modifier_affine(seed, problem)
                return _pulled_back(A, inv, problem.x0, b)
            else:
                return problem.x0
        elif self._name == FeatureName.PERTURBED_X0:
            # Use max(1, norm(x0)) to avoid no perturbation when x0 is zero.
            rng_perturbed_x0 = self.get_default_rng(seed)
            level = self._options[FeatureOption.PERTURBATION_LEVEL]
            # NumPy vectors historically give coordinatewise amplitudes. Keep
            # that behavior, validate their dimension here (unknown in Feature),
            # and make finite list/tuple vectors work like their array form.
            if isinstance(level, (list, tuple, np.ndarray)):
                level = np.asarray(level)
                if level.ndim == 1 and level.size not in (1, problem.n):
                    raise ValueError('Option `perturbation_level` must have length 1 or problem.n.')
            perturbation_level = level * max(1, np.linalg.norm(problem.x0))
            if self._options[FeatureOption.DISTRIBUTION] == 'gaussian':
                return problem.x0 + perturbation_level * rng_perturbed_x0.standard_normal(problem.n)
            elif self._options[FeatureOption.DISTRIBUTION] == 'spherical':
                perturbation = rng_perturbed_x0.standard_normal(problem.n)
                return problem.x0 + perturbation_level * perturbation / np.linalg.norm(perturbation)
            else:
                return problem.x0 + perturbation_level * self._options[FeatureOption.DISTRIBUTION](rng_perturbed_x0, problem.n)
        elif self._name == FeatureName.PERMUTED:
            # Note that we need to apply the reverse permutation to the initial point so that
            # the new problem is mathematically equivalent to the original one.
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.x0[reverse_permutation]
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Apply the inverse of the affine transformation to the initial point.
            A, __, inv = self.modifier_affine(seed, problem)
            # Unlike a custom callback's claimed inverse, this inverse was
            # constructed with the map. Preserve its established start unless
            # the finite/rounding verification itself calls for a solve.
            return _pulled_back(A, inv, problem.x0, supplied_inverse=False)
        else:
            return problem.x0

    def modifier_affine(self, seed, problem):
        """
        Generate an invertible matrix A and a vector b for the affine transformation applied to the variables.

        Parameters
        ----------
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the affine transformation is generated.

        Returns
        -------
        `numpy.ndarray`, `numpy.ndarray`, `numpy.ndarray`
            Matrix A, vector b, and inverse of the matrix A, as read-only arrays.

        Notes
        -----
        The triple is produced once per problem and seed and kept: the initial
        point, the bounds, both kinds of linear constraints and every
        evaluation read the same one. A ``mod_affine`` with a state (a counter,
        a generator of its own) may answer differently when asked again, and
        the bounds of one map with the linear constraints of another are the
        structure of no problem. A specification keeps nothing: a runtime
        serves one trial.
        """
        kept = getattr(self, '_kept_affine', None)  # a runtime pickled by an earlier version has none
        if kept is not None and kept[0] is problem and kept[1] == seed:
            return kept[2]
        triple = self._generate_affine(seed, problem)
        for array in triple:
            array.setflags(write=False)  # it is shared from here on
        self._kept_affine = (problem, seed, triple)
        return triple

    def _generate_affine(self, seed, problem):
        """The triple of `modifier_affine`, produced anew: the only place that calls ``mod_affine``."""
        # Default values
        A = np.eye(problem.n)
        b = np.zeros(problem.n)
        inv = np.eye(problem.n)

        if self._name == FeatureName.CUSTOM:
            if FeatureOption.MOD_AFFINE in self._options:
                rng_custom = self.get_default_rng(seed)
                A, b, inv = _custom_tuple('mod_affine', self._options[FeatureOption.MOD_AFFINE](rng_custom, problem),
                                          ('A', 'b', 'inv'))
                # The inverse is supplied by user code: validate the triple,
                # including that A @ inv is an identity matrix.
                A, b, inv = _checked_affine(A, b, inv, problem.n, supplied=True)
        elif self._name == FeatureName.PERMUTED:
            # Generate a random permutation matrix.
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            A = np.eye(problem.n)
            A = A[permutation, :]
            inv = A.T
            b = np.zeros(problem.n)
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Generate A in the form D * Q' with D being a diagonal matrix and Q being an
            # orthogonal matrix.

            # Generate a random rotation matrix Q if the 'rotated' option is set to true.
            if self._options[FeatureOption.ROTATED]:
                """
                We generate a random orthogonal matrix Q following the uniform distribution
                on O(n). The method refers to a note written by the late Professor Nicholas
                Higham, see:
                https://nhigham.com/2020/04/22/what-is-a-random-orthogonal-matrix/
                and an answer from MathStackExchange, see:
                https://math.stackexchange.com/a/4891933/1088047
                """
                rng_linearly_transformed = self.get_default_rng(seed)
                rand_matrix = rng_linearly_transformed.standard_normal((problem.n, problem.n))
                q, r = qr(rand_matrix)
                q[:, np.diag(r) < 0] *= -1
            else:
                q = np.eye(problem.n)
            # The extreme exponents differ by sqrt(condition_factor * n / 2),
            # so cond(A) is 2**sqrt(condition_factor * n / 2) for n >= 2.
            # Orthogonal rotation does not change the singular values; n=1 has cond(A)=1.
            log_condition_number = np.sqrt(self._options[FeatureOption.CONDITION_FACTOR] * problem.n / 2)
            if problem.n == 1:
                # There is no conditioning to set, but the variable is scaled: by definition with the
                # largest factor of the range, 2**sqrt(condition_factor / 8), as MATLAB has always done.
                # (One point of linspace is the first end in NumPy and the last end in MATLAB.)
                power = np.array([log_condition_number/2])
            else:
                power = np.linspace(-log_condition_number/2, log_condition_number/2, problem.n)
            with np.errstate(over='ignore', invalid='ignore'):
                A = np.diag(2**power) @ q.T
                inv = q @ np.diag(2**(-power))
            # A huge condition factor overflows: name the option, which the check of the
            # transformation below cannot do.
            if not (np.all(np.isfinite(A)) and np.all(np.isfinite(inv))):
                raise ValueError(f'Option `condition_factor` = {self._options[FeatureOption.CONDITION_FACTOR]:g} is too '
                                 f'large for a problem of dimension {problem.n}: the entries of the transformation must be '
                                 f'finite, but its condition number, 2**sqrt(condition_factor * n / 2) = '
                                 f'2**{log_condition_number:g}, overflows.')
            # Built here, so consistent by construction; a large condition
            # factor can still be singular to working precision.
            A, b, inv = _checked_affine(A, b, inv, problem.n, supplied=False)
        return A, b, inv

    def _affine_pair(self, seed, problem):
        """``(A, b, inv, diagonal)``: the pair and the one structural decision that every modifier reads."""
        A, b, inv = self.modifier_affine(seed, problem)
        return A, b, inv, _affine_is_diagonal(A, inv)

    def _refuse_to_replace_bound_rows(self, seed, problem, key, fixed):
        """
        A supplied linear modifier replaces the linear constraints verbatim.
        Under a custom affine map that is not diagonal, and without
        ``mod_bounds``, the framework poses the bounds as exactly those
        constraints (``fixed`` variables as equalities, the other finite
        bounds as inequalities), so replacing them would drop the bounds
        silently. There is then no representation left for them: raise.
        """
        if FeatureOption.MOD_AFFINE not in self._options or FeatureOption.MOD_BOUNDS in self._options:
            return
        if self._affine_pair(seed, problem)[3]:
            return  # diagonal: the bounds stay bounds
        is_fixed = problem.xl == problem.xu
        at_stake = is_fixed if fixed else (np.isfinite(problem.xl) | np.isfinite(problem.xu)) & ~is_fixed
        if np.any(at_stake):
            raise ValueError(f'The affine transformation is not diagonal (or the diagonal of its inverse is not the '
                             f'reciprocal of its diagonal to roundoff), so the finite bounds of the problem are posed '
                             f'as linear constraints, which `{key}` replaces: the bounds would be dropped silently. '
                             f'Supply `mod_bounds` as well, or a diagonal transformation with its exact inverse.')

    def modifier_bounds(self, seed, problem):
        """
        Modify the bounds.

        Parameters
        ----------
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the bounds are modified.

        Returns
        -------
        `numpy.ndarray`, `numpy.ndarray`
            Lower bounds and upper bounds of the modified problem.
        """

        if self._name == FeatureName.CUSTOM:
            # If the user specifies a custom modifier for the bounds, use it.
            if FeatureOption.MOD_BOUNDS in self._options:
                rng_custom = self.get_default_rng(seed)
                return _custom_tuple('mod_bounds', self._options[FeatureOption.MOD_BOUNDS](rng_custom, problem), ('xl', 'xu'))
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.xl, problem.xu
            # If the user does not specify a custom modifier for the bounds but specifies a
            # custom affine transformation, we need to specially handle the bounds.
            _, b, inv, diagonal = self._affine_pair(seed, problem)
            if not diagonal:
                # Generic representation: the bounds are posed as linear rows
                # (see modifier_linear_ub and modifier_linear_eq, which read
                # the same decision).
                return np.full(problem.n, -np.inf), np.full(problem.n, np.inf)
            # Diagonal shortcut: the bounds stay bounds, scaled by the inverse.
            return _scaled_bounds(np.diag(inv), *_shifted_bounds(problem, b))
        elif self._name == FeatureName.PERMUTED:
            # Note that we need to apply the reverse permutation to the bounds so that the new
            # problem is mathematically equivalent to the original one.
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.xl[reverse_permutation], problem.xu[reverse_permutation]
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Apply the inverse of the affine transformation to the bounds.
            _, b, inv, diagonal = self._affine_pair(seed, problem)
            if not diagonal:
                return np.full(problem.n, -np.inf), np.full(problem.n, np.inf)
            return _scaled_bounds(np.diag(inv), *_shifted_bounds(problem, b))
        else:
            return problem.xl, problem.xu

    def modifier_linear_ub(self, seed, problem):
        """
        Modify the linear inequality constraints.

        Parameters
        ----------
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the linear inequality constraints are modified.

        Returns
        -------
        `numpy.ndarray`, `numpy.ndarray`
            Coefficients of the linear inequality constraints and the right-hand side values of the modified problem.
        """

        if self._name == FeatureName.CUSTOM:
            # If the user specifies a custom modifier for the linear inequality constraints, use it.
            if FeatureOption.MOD_LINEAR_UB in self._options:
                self._refuse_to_replace_bound_rows(seed, problem, 'mod_linear_ub', fixed=False)
                rng_custom = self.get_default_rng(seed)
                return _custom_tuple('mod_linear_ub', self._options[FeatureOption.MOD_LINEAR_UB](rng_custom, problem),
                                     ('aub', 'bub'))
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.aub, problem.bub
            # If the user does not specify a custom modifier for the linear inequality
            # constraints but specifies a custom affine transformation, we need to specially
            # handle the linear inequality constraints.
            A, b, _, diagonal = self._affine_pair(seed, problem)
            aub, bub = _composed_rows(problem.aub, problem.bub, A, b)
            if FeatureOption.MOD_BOUNDS in self._options:
                # ``mod_bounds`` owns the logical original box.  Do not add
                # that box again as affine rows merely because this map is
                # non-diagonal; doing so made the meaning of a replacement
                # depend on the chosen structural representation.
                return aub, bub
            if diagonal:  # the bounds stayed bounds (modifier_bounds read the same decision)
                return aub, bub
            """
            We need to specially handle bound constraints and linear inequality constraints.

            Bound constraints
            xl <= A @ x + b <= xu
            should be modified to
            A @ x <= xu - b
            and
            -A @ x <= -xl + b
            when A is not diagonal.

            Linear inequality constraints
            turn out to be
            (aub @ A) @ x <= bub - aub @ b
            """

            # Pick out the indices of lower bounds who are not -Inf and upper bounds who are
            # not Inf since later we will not transform them into linear inequality constraints.
            idx_lb = ~np.isinf(problem.xl)
            idx_ub = ~np.isinf(problem.xu)
            # Remove the indices, of which the lower and upper bound are equal, since later
            # we will put them into the linear equality constraints.
            idx_eq = np.where(problem.xl == problem.xu)[0]
            idx_lb[idx_eq] = False
            idx_ub[idx_eq] = False
            lower, upper = _shifted_bounds(problem, b)
            lower, upper = lower[idx_lb], upper[idx_ub]
            if problem.aub.size == 0:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :]]), np.concatenate([upper, -lower])
            else:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :], aub]), np.concatenate([upper, -lower, bub])
        elif self._name == FeatureName.PERMUTED:
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.aub[:, reverse_permutation], problem.bub
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Similar to the case in the custom feature where a custom affine transformation
            # is specified.
            A, _, __, diagonal = self._affine_pair(seed, problem)
            aub, bub = _composed_rows(problem.aub, problem.bub, A)
            if diagonal:
                return aub, bub
            idx_lb = ~np.isinf(problem.xl)
            idx_ub = ~np.isinf(problem.xu)
            idx_eq = np.where(problem.xl == problem.xu)[0]
            idx_lb[idx_eq] = False
            idx_ub[idx_eq] = False
            if problem.aub.size == 0:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :]]), \
                       np.concatenate([problem.xu[idx_ub], -problem.xl[idx_lb]])
            else:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :], aub]), \
                       np.concatenate([problem.xu[idx_ub], -problem.xl[idx_lb], bub])
        else:
            return problem.aub, problem.bub

    def modifier_linear_eq(self, seed, problem):
        """
        Modify the linear equality constraints.

        Parameters
        ----------
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the linear equality constraints are modified.

        Returns
        -------
        `numpy.ndarray`, `numpy.ndarray`
            Coefficients of the linear equality constraints and the right-hand side values of the modified problem.
        """

        if self._name == FeatureName.CUSTOM:
            # If the user specifies a custom modifier for the linear equality constraints, use it.
            if FeatureOption.MOD_LINEAR_EQ in self._options:
                self._refuse_to_replace_bound_rows(seed, problem, 'mod_linear_eq', fixed=True)
                rng_custom = self.get_default_rng(seed)
                return _custom_tuple('mod_linear_eq', self._options[FeatureOption.MOD_LINEAR_EQ](rng_custom, problem),
                                     ('aeq', 'beq'))
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.aeq, problem.beq
            # If the user does not specify a custom modifier for the linear equality
            # constraints but specifies a custom affine transformation, we need to specially
            # handle the linear equality constraints.
            A, b, _, diagonal = self._affine_pair(seed, problem)
            aeq, beq = _composed_rows(problem.aeq, problem.beq, A, b)
            if FeatureOption.MOD_BOUNDS in self._options:
                # Fixed original bounds are part of the replaced box too.
                return aeq, beq
            if diagonal:  # the bounds stayed bounds (modifier_bounds read the same decision)
                return aeq, beq
            """
            We need to specially handle bound constraints and linear equality constraints.

            Bound constraints
            xl <= A @ x + b <= xu
            with xl = xu should be modified to
            A @ x = xu - b
            when A is not diagonal.

            Linear equality constraints
            turn out to be
            (aeq @ A) @ x = beq - aeq @ b
            """

            # Pick out the indices, of which the lower and upper bound are equal.
            idx_eq = np.where(problem.xl == problem.xu)[0]
            fixed = _shifted(problem.xu, b, _BOUND_OVERFLOW)[idx_eq]
            if problem.aeq.size == 0:
                return A[idx_eq, :], fixed
            else:
                return np.vstack([A[idx_eq, :], aeq]), np.concatenate([fixed, beq])
        elif self._name == FeatureName.PERMUTED:
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.aeq[:, reverse_permutation], problem.beq
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Similar to the case in the custom feature where a custom affine transformation
            # is specified.
            A, _, __, diagonal = self._affine_pair(seed, problem)
            aeq, beq = _composed_rows(problem.aeq, problem.beq, A)
            if diagonal:
                return aeq, beq
            idx_eq = np.where(problem.xl == problem.xu)[0]
            if problem.aeq.size == 0:
                return A[idx_eq, :], problem.xu[idx_eq]
            else:
                return np.vstack([A[idx_eq, :], aeq]), \
                       np.concatenate([problem.xu[idx_eq], beq])
        else:
            return problem.aeq, problem.beq

    def modifier_fun(self, x, seed, problem, n_eval):
        """
        Modify the objective function value.

        Parameters
        ----------
        x : `numpy.ndarray`, shape (n,)
            Point at which the objective function is evaluated.
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the objective function is modified.
        n_eval: int
            Number of evaluations of the objective function.
            (We will use it to generate random streams so that evaluating
            the same point multiple times will not lead to the same
            random numbers.)

        Returns
        -------
        float
            Modified objective function value.
        """

        return self.observe_fun(x, seed, problem, n_eval)[0]

    # The three methods below return what a solver observes and, beside it, the value of the
    # problem at `x` from which the observation was made: this is the value that the histories
    # record, so it is not computed a second time. It is None if the problem was not evaluated
    # at `x` (the feature 'quantized' evaluates it at another point).
    def observe_fun(self, x, seed, problem, n_eval):
        if self._name == FeatureName.QUANTIZED:
            return problem.fun(self._quantize_point(x)), None
        base = f = problem.fun(x)
        if self._name == FeatureName.CUSTOM:
            if FeatureOption.MOD_FUN in self._options:
                rng_custom = self.get_default_rng(seed, f, *x, n_eval)
                return self._options[FeatureOption.MOD_FUN](x, rng_custom, problem), base
            else:
                return f, base
        elif self._name == FeatureName.NOISY:
            noise = self._compute_noise(x, seed, n_eval, f)
            return self._apply_noise(f, noise), base
        elif self._name == FeatureName.RANDOM_NAN:
            return self._random_nan_scalar(f, x, seed, n_eval), base
        elif self._name == FeatureName.TRUNCATED:
            return self._truncate_scalar(f, x, seed, n_eval), base
        elif self._name == FeatureName.UNRELAXABLE_CONSTRAINTS:
            _, maxcv_bounds, maxcv_linear, maxcv_nonlinear = problem._maxcv(x)
            if self._options[FeatureOption.UNRELAXABLE_BOUNDS] and maxcv_bounds > 0.0:
                return np.inf, base
            elif self._options[FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS] and maxcv_linear > 0.0:
                return np.inf, base
            elif self._options[FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS] and maxcv_nonlinear > 0.0:
                return np.inf, base
            else:
                return f, base
        else:
            return f, base

    def modifier_cub(self, x, seed, problem, n_eval_cub):
        """
        Modify the values of the nonlinear inequality constraints.

        Parameters
        ----------
        x : `numpy.ndarray`, shape (n,)
            Point at which the nonlinear inequality constraints are evaluated.
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the nonlinear inequality constraints are modified.
        n_eval_cub : int
            Number of evaluations of the nonlinear inequality constraints.
            (We will use it to generate random streams so that evaluating
            the same point multiple times will not lead to the same
            random numbers.)

        Returns
        -------
        `numpy.ndarray`
            Modified values of the nonlinear inequality constraints.
        """

        return self.observe_cub(x, seed, problem, n_eval_cub)[0]

    def observe_cub(self, x, seed, problem, n_eval_cub):
        if self._name == FeatureName.QUANTIZED:
            return problem.cub(self._quantize_point(x)), None
        cub = problem.cub(x)
        # The helpers of the value features change their argument in place.
        base = cub.copy()
        if cub.size == 0:
            return cub, base
        elif self._name == FeatureName.CUSTOM:
            if FeatureOption.MOD_CUB in self._options:
                rng_custom = self.get_default_rng(seed, *cub, *x, n_eval_cub)
                return self._options[FeatureOption.MOD_CUB](x, rng_custom, problem), base
            else:
                return cub, base
        elif self._name == FeatureName.NOISY:
            # Similar to the case in the modifier_fun method.
            noise = self._compute_noise(x, seed, n_eval_cub, cub, cub.size)
            return self._apply_noise(cub, noise), base
        elif self._name == FeatureName.RANDOM_NAN:
            # Similar to the case in the modifier_fun method.
            return self._random_nan_vector(cub, x, seed, n_eval_cub), base
        elif self._name == FeatureName.TRUNCATED:
            # Similar to the case in the modifier_fun method.
            return self._truncate_vector(cub, x, seed, n_eval_cub), base
        elif self._name == FeatureName.NONQUANTIFIABLE_CONSTRAINTS:
            return self._nonquantifiable_cub(cub), base
        else:
            return cub, base

    def modifier_ceq(self, x, seed, problem, n_eval_ceq):
        """
        Modify the values of the nonlinear equality constraints.

        Parameters
        ----------
        x : `numpy.ndarray`, shape (n,)
            Point at which the nonlinear equality constraints are evaluated.
        seed : int
            Seed used to generate random numbers.
        problem : `Problem`
            Problem for which the nonlinear equality constraints are modified.
        n_eval_ceq : int
            Number of evaluations of the nonlinear equality constraints.
            (We will use it to generate random streams so that evaluating
            the same point multiple times will not lead to the same
            random numbers.)

        Returns
        -------
        `numpy.ndarray`
            Modified values of the nonlinear equality constraints.
        """

        return self.observe_ceq(x, seed, problem, n_eval_ceq)[0]

    def observe_ceq(self, x, seed, problem, n_eval_ceq):
        if self._name == FeatureName.QUANTIZED:
            return problem.ceq(self._quantize_point(x)), None
        ceq = problem.ceq(x)
        # The helpers of the value features change their argument in place.
        base = ceq.copy()
        if ceq.size == 0:
            return ceq, base
        elif self._name == FeatureName.CUSTOM:
            if FeatureOption.MOD_CEQ in self._options:
                rng_custom = self.get_default_rng(seed, *ceq, *x, n_eval_ceq)
                return self._options[FeatureOption.MOD_CEQ](x, rng_custom, problem), base
            else:
                return ceq, base
        elif self._name == FeatureName.NOISY:
            # Similar to the case in the modifier_fun method.
            noise = self._compute_noise(x, seed, n_eval_ceq, ceq, ceq.size)
            return self._apply_noise(ceq, noise), base
        elif self._name == FeatureName.RANDOM_NAN:
            # Similar to the case in the modifier_fun method.
            return self._random_nan_vector(ceq, x, seed, n_eval_ceq), base
        elif self._name == FeatureName.TRUNCATED:
            # Similar to the case in the modifier_fun method.
            return self._truncate_vector(ceq, x, seed, n_eval_ceq), base
        elif self._name == FeatureName.NONQUANTIFIABLE_CONSTRAINTS:
            return self._nonquantifiable_ceq(ceq), base
        else:
            return ceq, base

    # The value helpers below hold the arithmetic of the value features. The
    # modifiers above apply them to a value they evaluated themselves; the
    # views of ``optiprofiler.composition`` apply them to the value served by
    # a predecessor. Vector helpers modify their argument in place.

    def _random_nan_scalar(self, f, x, seed, n_eval):
        rng_random_nan = self.get_default_rng(seed, f, *x, n_eval)
        if rng_random_nan.random() < self._options[FeatureOption.NAN_RATE]:
            return np.nan
        else:
            return f

    def _random_nan_vector(self, values, x, seed, n_eval):
        rng_random_nan = self.get_default_rng(seed, *values, *x, n_eval)
        values[rng_random_nan.random(values.size) < self._options[FeatureOption.NAN_RATE]] = np.nan
        return values

    def _truncate_scalar(self, f, x, seed, n_eval):
        if np.isnan(f) or np.isinf(f):
            # If f is NaN or Inf, we do not need to truncate it.
            # Note that if f is NaN or Inf, digits will be set to NaN or Inf respectively, which will lead
            # to an error when calling 'round(f, digits)'.
            return f
        rng_truncated = self.get_default_rng(seed, f, *x, n_eval)
        if f == 0.0:
            digits = self._options[FeatureOption.SIGNIFICANT_DIGITS] - 1
        else:
            # Floor matters below one: int would truncate a negative logarithm toward zero.
            digits = self._options[FeatureOption.SIGNIFICANT_DIGITS] - int(np.floor(np.log10(np.abs(f)))) - 1
        f = _round_truncated(f, digits)
        # Round f to the desired number of significant digits.
        if self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
            if f >= 0.0:
                f += rng_truncated.uniform(0.0, 10.0 ** (-digits))
            else:
                f -= rng_truncated.uniform(0.0, 10.0 ** (-digits))
        return f

    def _truncate_vector(self, values, x, seed, n_eval):
        rng_truncated = self.get_default_rng(seed, *values, *x, n_eval)
        digits = np.zeros(values.size, dtype=int)
        finite = np.isfinite(values)
        nonzero = finite & (values != 0.0)
        digits[values == 0.0] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - 1
        # Do not cast NaN/Inf exponents to integers or perturb them.
        digits[nonzero] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - np.floor(np.log10(np.abs(values[nonzero]))).astype(int) - 1
        for i in range(values.size):
            if not np.isnan(values[i]) and not np.isinf(values[i]):
                values[i] = _round_truncated(values[i], digits[i])
        if self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
            positive = finite & (values >= 0.0)
            negative = finite & (values < 0.0)
            values[positive] += rng_truncated.uniform(0.0, 10.0 ** (-digits[positive]))
            values[negative] -= rng_truncated.uniform(0.0, 10.0 ** (-digits[negative]))
        return values

    @staticmethod
    def _nonquantifiable_cub(values):
        # Set the elements whose value are less than or equal to 0 to 0.
        values[values <= 0.0] = 0.0
        # Set the rest to 1.
        values[values > 0.0] = 1.0
        return values

    @staticmethod
    def _nonquantifiable_ceq(values):
        # Set the elements whose absolute value are less than or equal to 10^(-6) to 0.
        values[np.abs(values) <= 1e-6] = 0.0
        # Set the rest to 1.
        values[np.abs(values) > 1e-6] = 1.0
        return values

    def _quantize_point(self, x):
        mesh_size = self._options[FeatureOption.MESH_SIZE]
        if self._options[FeatureOption.MESH_TYPE] == 'relative':
            mesh_size *= np.maximum(1, np.abs(x))
        # A point half way between two mesh points goes to the one farther from zero, as
        # MATLAB's round does. np.round would send it to the even multiple, and the same
        # experiment then differed between the two languages.
        scaled = x / mesh_size
        whole = np.trunc(scaled)
        with np.errstate(invalid='ignore'):
            # An infinite coordinate has no fractional part to compare.
            away = (np.abs(scaled - whole) >= 0.5) * np.sign(scaled)
        return mesh_size * (whole + away)

    def _compute_noise(self, x, seed, n_eval, base_values, noise_size=None):
        if self._options[FeatureOption.NOISE_MODE] == 'deterministic':
            noise = self._evaluate_noise_map(x)
            if noise_size is None:
                return noise
            return np.full(noise_size, noise)

        base_values = np.asarray(base_values, dtype=float).ravel()
        rng_noisy = self.get_default_rng(seed, *base_values, *x, n_eval)
        if self._options[FeatureOption.DISTRIBUTION] == 'gaussian':
            if noise_size is None:
                return rng_noisy.standard_normal()
            return rng_noisy.standard_normal(noise_size)
        elif self._options[FeatureOption.DISTRIBUTION] == 'uniform':
            if noise_size is None:
                return rng_noisy.uniform(-1, 1)
            return rng_noisy.uniform(-1, 1, noise_size)
        elif noise_size is None:
            return self._sample_scalar_distribution(rng_noisy)
        else:
            return self._options[FeatureOption.DISTRIBUTION](rng_noisy, noise_size)

    def _apply_noise(self, value, noise):
        if self._options[FeatureOption.NOISE_TYPE] == 'absolute':
            return value + self._options[FeatureOption.NOISE_LEVEL] * noise
        elif self._options[FeatureOption.NOISE_TYPE] == 'relative':
            return value * (1.0 + self._options[FeatureOption.NOISE_LEVEL] * noise)
        else:
            return value + np.maximum(1, np.abs(value)) * self._options[FeatureOption.NOISE_LEVEL] * noise

    def _sample_scalar_distribution(self, rng):
        distribution = self._options[FeatureOption.DISTRIBUTION]
        try:
            noise = distribution(rng, 1)
        except TypeError:
            noise = distribution(rng)

        noise = np.asarray(noise)
        if noise.shape == ():
            return float(noise)
        if noise.size == 1:
            return float(noise.ravel()[0])
        raise ValueError('The output of `distribution` must be scalar for objective noise.')

    def _evaluate_noise_map(self, x):
        noise_map = self._options[FeatureOption.NOISE_MAP]
        if callable(noise_map):
            noise = noise_map(x)
        elif noise_map == 'chebyshev':
            noise = self.chebyshev_noise_map(x)
        else:
            raise ValueError('Option `noise_map` must be "chebyshev" or it must be callable.')

        noise = np.asarray(noise)
        if noise.shape != () or not np.isrealobj(noise):
            raise ValueError('The output of `noise_map` must be a real scalar.')
        return float(noise)

    @staticmethod
    def chebyshev_noise_map(x):
        # Deterministic noise map from Moré and Wild, "Benchmarking
        # derivative-free optimization algorithms" (2009).
        alpha = 0.9 * np.sin(100 * np.linalg.norm(x, 1)) * np.cos(100 * np.linalg.norm(x, np.inf)) + 0.1 * np.cos(np.linalg.norm(x, 2))
        return alpha * (4 * alpha ** 2 - 3)

    @staticmethod
    def get_default_rng(seed, *args):
        """
        Generate a random number generator.

        Parameters
        ----------
        seed : int
            Seed used to generate an initial random number generator.
        *args : tuple of int or float
            Arguments used to generate the returned random number generator.

        Returns
        -------
        `numpy.random.Generator`
            Random number generator.
        """
        # Preprocess the seed.
        if seed is not None:
            if np.isnan(seed) or np.isinf(seed):
                seed = 0
            seed = normalize_integer(seed)
            if not isinstance(seed, int):
                raise TypeError('The argument seed must be an integer.')
            if seed < 0:
                raise ValueError('The argument seed must be nonnegative.')

        # Convert the arguments to numbers.
        args = [float(arg) for arg in args if isinstance(arg, (int, float)) and not np.isnan(arg) and not np.isinf(arg)]

        # Create a random number generator based on the specified seed.
        rng = np.random.default_rng(seed if seed is not None else 0)

        # Generate a new seed based on the initial rand_stream and the additional arguments
        try:
            rand_val = rng.standard_normal()
            if not np.isfinite(rand_val):
                rand_val = 0.0
            sin_rand = np.sin(1e5 * rand_val)
            sin_args = sum(np.sin(1e5 * arg) for arg in args if np.isfinite(arg))

            new_seed = 1e9 * np.abs(sin_rand + sin_args)
            if not np.isfinite(new_seed):
                new_seed = 42
            new_seed = int(new_seed) % 2**32
        except:
            new_seed = 42

        return np.random.default_rng(new_seed)


FEATURE_NATIVE_VERSION = 1


def _rebuild_feature(version, route, declared_entries, effective_entries):
    """
    Rebuild a pickled ``Feature`` from its native form: the canonical effective
    stages (every validated local option explicit, so the defaults of the
    loading version cannot change the numbers) and, separately, the declaration
    as provenance. The effective entries are validated again; an identity
    pipeline has none.
    """
    if version != FEATURE_NATIVE_VERSION:
        raise ValueError(f'Unsupported native Feature form version {version!r} (this version reads {FEATURE_NATIVE_VERSION}).')
    if effective_entries:
        _, stages = normalize_entries([
            {'name': name, 'options': historical_effective_options(name, options)}
            for name, options in effective_entries])
    else:
        stages = ()
    feature = Feature.__new__(Feature)
    object.__setattr__(feature, '_declared', Declaration(route, declared_entries))
    object.__setattr__(feature, '_stages', stages)
    return feature


def _brief(value):
    """A short description of what a function of the user returned, for an error message."""
    if isinstance(value, np.ndarray):
        return f'an array of the shape {value.shape}'
    text = repr(value)
    return text if len(text) <= 60 else text[:57] + '...'


def _custom_tuple(option, value, names):
    """
    What a modifier of the custom feature returned, as the tuple that it must be.

    The values are returned as they are. A result that is not such a tuple is an error that
    names the option; the unpacking of Python would only say "cannot unpack ...".
    """
    try:
        values = tuple(value)
    except TypeError:
        values = None
    if values is None or len(values) != len(names):
        raise TypeError(f'Option `{option}` of the custom feature must return the {len(names)} values '
                        f'({", ".join(names)}); it returned {_brief(value)}.')
    return values


def _custom_point(value, n):
    """
    The initial point that `mod_x0` of the custom feature returned, which must have n real entries.

    The value is returned as it is. A point of another size failed later, in a matrix product
    that named neither the option nor the feature.
    """
    try:
        entries = np.asarray(value)
        valid = entries.dtype.kind in 'iuf' and entries.ndim <= 2 and entries.size == n
    except Exception:
        valid = False
    if not valid:
        raise ValueError(f'Option `mod_x0` of the custom feature must return the initial point of the modified '
                         f'problem, a vector of {n} real numbers (the dimension of the problem); it returned '
                         f'{_brief(value)}.')
    return value


class Feature:
    """
    Specification of the feature applied to the benchmarked problems: an
    ordered pipeline of stages, each with its own validated stage-local options.

    A single feature is a one-stage pipeline; ``'plain'`` is the identity with
    no effective stage. The specification is immutable and carries no experiment
    state: the number of runs belongs to ``benchmark(..., n_runs=N)``, and every
    trial builds fresh runtime state from the records.

    Parameters
    ----------
    name : str, dict, list, tuple or Feature
        Either a feature name, several names joined with ``+`` to apply them in
        order (``'noisy+truncated'`` adds noise first and truncates the noisy
        value afterwards; keyword options are broadcast to every stage that
        accepts them), or a structured specification: one stage entry
        ``{'name': ..., 'options': {...}}`` or an ordered list/tuple of such
        entries and bare names, each stage owning the options inside its entry
        (no keyword option is accepted then). An existing ``Feature`` is
        accepted as it is, without reparsing. The available stage names are
        ``'plain'``, ``'perturbed_x0'``, ``'noisy'``, ``'truncated'``,
        ``'permuted'``, ``'linearly_transformed'``, ``'random_nan'``,
        ``'unrelaxable_constraints'``, ``'nonquantifiable_constraints'``,
        ``'quantized'`` and ``'custom'``.

    Other Parameters
    ----------------
    distribution : str or callable, optional
        Distribution used by the 'noisy' feature ('gaussian' or 'uniform')
        and the 'perturbed_x0' feature ('spherical' or 'gaussian'), or a
        callable ``distribution(rng, size)``.
    noise_level, noise_type, noise_mode, noise_map : optional
        Options of the 'noisy' feature; ``noise_map`` is 'chebyshev' or a
        callable deterministic scalar map. ``noise_level`` is a finite,
        nonnegative real scalar.
    perturbation_level : float or array_like, optional
        Finite, nonnegative amplitude for 'perturbed_x0': a scalar or a
        one-dimensional vector of length 1 or problem.n (coordinatewise).
        Zero leaves the initial point unchanged; NaN and infinity are invalid.
    significant_digits, perturbed_trailing_digits : optional
        Options of the 'truncated' feature.
    nan_rate : int or float, optional
        Finite real scalar in [0, 1] for the 'random_nan' feature.
    rotated, condition_factor : optional
        Options of 'linearly_transformed'; ``condition_factor`` is a finite,
        nonnegative real scalar. The condition number of the transformation is
        ``2**sqrt(condition_factor * n / 2)`` for dimension n >= 2; for n = 1
        the variable is multiplied by ``2**sqrt(condition_factor / 8)``.
    unrelaxable_bounds, unrelaxable_linear_constraints, unrelaxable_nonlinear_constraints : bool, optional
        Options of the 'unrelaxable_constraints' feature.
    mesh_size, mesh_type, ground_truth : optional
        Options of 'quantized'. ``mesh_size`` is a finite, positive real scalar;
        ``mesh_type`` is 'absolute' or 'relative' (case-insensitive, stored in
        lowercase). Booleans are not numeric magnitude/count options. NumPy
        real scalar magnitudes are accepted. Only ``perturbation_level`` also
        accepts vectors; other magnitude options must be scalars. Option names
        are case-insensitive; two spellings of one name in the same call or
        stage entry are rejected as a duplicate.
    mod_x0, mod_affine, mod_bounds, mod_linear_ub, mod_linear_eq, mod_fun, mod_cub, mod_ceq : callable, optional
        Callbacks of the 'custom' feature.

    Attributes
    ----------
    stages : tuple
        The effective stages in order. Each record has ``name``, ``occurrence``,
        ``identity`` (``'noisy#0'``), ``code`` and a read-only ``options`` view
        of its validated, defaulted stage-local options.
    name : str
        Effective name (``'noisy+truncated'``; ``'plain'`` for the identity).
    declared_name, declared : str or None, Declaration
        The declaration as given (declaration route and entries before
        defaults). A specification imported from a historical object that
        recorded no declaration has route ``None``, no entries and
        ``declared_name`` ``None``; its effective stages are complete.
    is_stochastic, is_identity : bool

    Raises
    ------
    TypeError
        If an argument received an invalid value.
    ValueError
        If the arguments are inconsistent, or if an experiment option such as
        ``n_runs`` is given here instead of to ``benchmark``.

    Notes
    -----
    ``options`` and the ``modifier_*`` methods remain as deprecated one-stage
    conveniences only; the benchmark, the recorder, the archives and the
    reports use ``stages``. Each call of such a method builds a runtime of its
    own. A runtime keeps the transformation of ``mod_affine`` for one problem
    and seed (one entry: asking it about another problem or seed replaces it),
    so that the initial point, the bounds, the linear constraints, the
    derivatives and every evaluation of a `FeaturedProblem` share one map,
    whereas each of these conveniences asks ``mod_affine`` again: a callback
    with a state can give two of them two different maps. The kept
    transformation belongs to the problem object it was asked for; a problem
    is not to be changed in place while a featured problem is built on it.

    Ownership of option values: exact built-in data containers (``list``,
    ``tuple``, ``dict``) and exact ``numpy.ndarray`` values are copied at
    construction (arrays as read-only copies) and the inspection views hand
    out isolated read-only array copies, fresh container copies and read-only
    mappings, so changing such a container or array after construction, or
    changing what a view returned, never changes the specification. Opaque
    values are retained by identity and are not copied: callables, container
    subclasses, any other object and the elements of object-dtype arrays; the
    specification never mutates them, but their own state stays the caller's.
    No copy, iteration or reduction hook of a user object is invoked.

    Examples
    --------
    .. code-block:: python

        from optiprofiler import Feature

        feature = Feature('noisy', noise_level=1e-2)
        feature.stages[0].options['noise_level']   # 0.01

        pipeline = Feature([
            {'name': 'noisy', 'options': {'distribution': 'uniform'}},
            {'name': 'perturbed_x0', 'options': {'distribution': 'gaussian'}},
        ])
        [stage.identity for stage in pipeline.stages]   # ['noisy#0', 'perturbed_x0#0']
    """

    def __init__(self, name, **options):
        lowered = fold_option_names(options, 'Feature options')
        if isinstance(name, Feature):
            reject_experiment_options(lowered)
            reject_flat_stage_options(lowered)
            declared, stages = name._declared, name._stages
        elif isinstance(name, LegacyObject):
            raise TypeError(f'{type(name).__name__} is a historical feature object decoded by the trusted loader; '
                            'convert it with optiprofiler.legacy_compat.import_legacy_feature(...) and pass the '
                            'returned feature and n_runs to benchmark.')
        elif isinstance(name, str):
            declared, stages = normalize_shorthand(name, lowered)
        elif name is None:
            raise TypeError(_SPEC_TYPE_MESSAGE)
        else:
            reject_experiment_options(lowered)
            reject_flat_stage_options(lowered)
            declared, stages = normalize_entries(name)
        object.__setattr__(self, '_declared', declared)
        object.__setattr__(self, '_stages', stages)

    def __setattr__(self, key, value):
        raise AttributeError('Feature is immutable; build a new Feature instead.')

    def __delattr__(self, key):
        raise AttributeError('Feature is immutable; build a new Feature instead.')

    def __reduce__(self):
        # The native form is versioned: the canonical effective stages with all
        # validated local options explicit, plus the declaration as provenance.
        # No run count and no runtime state; unpickling validates again.
        effective = tuple((stage.name, stage.native_options()) for stage in self._stages)
        return _rebuild_feature, (FEATURE_NATIVE_VERSION, self._declared.route, self._declared.native_entries(), effective)

    def __setstate__(self, state):
        # Current pickles rebuild through ``__reduce__`` and never carry a
        # state dictionary; one only arrives when plain pickle restores an
        # OptiProfiler 1.x layout. Refuse it here instead of returning a
        # half-built object whose first attribute access fails.
        raise TypeError('This pickle holds an OptiProfiler 1.x Feature layout, which plain pickle cannot restore; read '
                        'it with optiprofiler.legacy_compat.load_trusted (or loads_trusted) and convert it with '
                        'optiprofiler.legacy_compat.import_legacy_feature.')

    def __repr__(self):
        return f'Feature({self.name!r})'

    @property
    def stages(self):
        """The effective stages, in order (empty for the identity)."""
        return self._stages

    @property
    def name(self):
        """The effective name; ``'plain'`` for the identity."""
        return '+'.join(stage.name for stage in self._stages) or FeatureName.PLAIN.value

    @property
    def declared_name(self):
        """The declared name, ``plain`` tokens included."""
        return self._declared.name

    @property
    def declared(self):
        """The declaration as given: input route and entries before defaults."""
        return self._declared

    @property
    def is_identity(self):
        return not self._stages

    @property
    def is_stochastic(self):
        """Whether any stage draws random numbers."""
        return any(stage.is_stochastic for stage in self._stages)

    def _single_stage_runtime(self):
        """Fresh runtime of the only stage (identity: a plain runtime); compositions have none."""
        if len(self._stages) > 1:
            raise ValueError('This feature has several stages; use `stages` (a composition has no single modifier).')
        if self._stages:
            return _StageRuntime(self._stages[0].name, self._stages[0].options)
        return _StageRuntime(FeatureName.PLAIN.value, {})

    def _deprecated_runtime(self, what):
        if len(self._stages) > 1:
            raise ValueError(f'`Feature.{what}` is available for one-stage features only; use `stages` for a composition.')
        warnings.warn(f'`Feature.{what}` is a deprecated single-stage convenience; the specification is `Feature.stages` '
                      f'(OptiProfiler 2.0).', DeprecationWarning, stacklevel=3)
        return self._single_stage_runtime()

    @property
    def options(self):
        """
        Deprecated: the stage-local options of a one-stage feature (``{}`` for
        the identity). Use ``stages``; a composition raises ``ValueError``.
        """
        runtime = self._deprecated_runtime('options')
        return dict(runtime._options)

    def modifier_x0(self, seed, problem):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_x0').modifier_x0(seed, problem)

    def modifier_affine(self, seed, problem):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_affine').modifier_affine(seed, problem)

    def modifier_bounds(self, seed, problem):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_bounds').modifier_bounds(seed, problem)

    def modifier_linear_ub(self, seed, problem):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_linear_ub').modifier_linear_ub(seed, problem)

    def modifier_linear_eq(self, seed, problem):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_linear_eq').modifier_linear_eq(seed, problem)

    def modifier_fun(self, x, seed, problem, n_eval):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_fun').modifier_fun(x, seed, problem, n_eval)

    def modifier_cub(self, x, seed, problem, n_eval_cub):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_cub').modifier_cub(x, seed, problem, n_eval_cub)

    def modifier_ceq(self, x, seed, problem, n_eval_ceq):
        """Deprecated one-stage convenience; see ``stages``."""
        return self._deprecated_runtime('modifier_ceq').modifier_ceq(x, seed, problem, n_eval_ceq)

    # Shared numerical utilities of the stage kinds (stateless).
    chebyshev_noise_map = staticmethod(_StageRuntime.chebyshev_noise_map)
    get_default_rng = staticmethod(_StageRuntime.get_default_rng)


# The kinds and the closed mapping registry of a reference record. Validation
# reads these module-private literals, never an attribute of the class or of
# an instance, so neither a subclass nor an assignment to
# ``ProblemReference.MAPPINGS`` can add a mapping. A changed reading of the
# scalar gets a new token here, never a new meaning for an old one.
_REFERENCE_KINDS = ('feasible', 'merit')
# Read earlier provider records and saved experiments without keeping their
# four-way claim taxonomy in the convergence API. These aliases do not add
# new scoring modes: every record still supplies raw objective/violation.
_REFERENCE_KIND_ALIASES = {'lower_bound': 'feasible', 'optimum': 'feasible',
                           'best_known': 'merit', 'target': 'merit'}
_REFERENCE_MAPPINGS = ('feasible_objective/1', 'objective_violation/1')


def _reference_text(value, key):
    """
    A text field of a reference record as an exact ``str``.

    The content of a ``str`` subclass is copied with ``str.__str__``, so an
    overridden ``__eq__``, ``__hash__`` or ``__str__`` can neither pass the
    registry check nor change what is stored.
    """
    if not isinstance(value, str):
        raise TypeError(f'The field `{key}` of a problem reference must be a string.')
    return value if type(value) is str else str.__str__(value)


def _reference_merit(value, field='fun'):
    """
    One raw scalar field of a reference record as a finite ``float``.

    Booleans, strings, arrays with a dimension, complex and object values are
    rejected with ``TypeError``; NaN, infinities and numbers that a float
    cannot hold exactly are rejected with ``ValueError``. The stored scalar is
    therefore exactly the scalar that was given: nothing is rounded, clipped
    or replaced.
    """
    message = f'The field `{field}` of a problem reference must be a real scalar.'
    if isinstance(value, (bool, np.bool_, str, bytes)):
        raise TypeError(message)
    try:
        array = np.asarray(value)
    except Exception as exc:
        raise TypeError(message) from exc
    if array.ndim != 0 or array.dtype.kind not in 'iuf':
        raise TypeError(message)
    merit = float(array)
    if not np.isfinite(merit):
        raise ValueError(f'The field `{field}` of a problem reference must be finite.')
    # An integer beyond 2**53 or an extended-precision value would be stored
    # as a different number; that is a silent reinterpretation, so reject it.
    exact = int(array) == int(merit) if array.dtype.kind in 'iu' else bool(array.dtype.type(merit) == array)
    if not exact:
        raise ValueError(f'The field `{field}` of a problem reference cannot be represented exactly as a float.')
    return merit


def _restore_problem_reference(record):
    """
    Rebuild a serialized `ProblemReference` (the callable named by its pickle).

    The record is validated again under the contract of the running version.
    A record this version does not accept (an unknown mapping token written by
    another version, a non-finite merit, a foreign field) is read as *unknown*:
    ``None`` is returned with a ``RuntimeWarning``. It is never reinterpreted,
    for example by guessing a mapping or by reading another field as the merit.
    """
    try:
        if not isinstance(record, Mapping):
            raise TypeError('the serialized record is not a mapping')
        return ProblemReference.from_record(record)
    except (TypeError, ValueError) as exc:
        warnings.warn('A serialized problem reference is not valid under the reference contract of this version; it is '
                      f'read as unknown and is not reinterpreted ({exc}).', RuntimeWarning, stacklevel=2)
        return None


class ProblemReference:
    """
    Reference value of a problem: an objective value and a constraint violation.

    The record holds ``fun``, ``maxcv``, ``kind`` and ``source``;
    an optional reference point ``x_ref`` may accompany them. Standard profiles
    use the reference, as the features leave it, as their convergence target.
    If no reference remains after the features, they use the default target:
    the least merit value observed in the experiment (solver histories, initial
    point and, with ``run_plain``, the plain run).

    Parameters
    ----------
    fun : float
        Finite objective value, not a precomputed custom merit.
    kind : {'feasible', 'merit'}
        ``feasible`` supplies a feasible-objective target and requires
        ``maxcv=0``. ``merit`` may specify nonzero violation; the user is
        responsible for choosing a target appropriate to the current merit
        function. Neither kind asks the engine to prove optimality.
    source : str
        Non-empty provenance of the value (for example ``'author'`` or a
        citation). A reference without provenance is rejected.
    mapping : str, optional
        Accepted only for compatibility with earlier records (see Notes).
        New records omit it.
    maxcv : float, optional (keyword only)
        Finite nonnegative total constraint violation; default is zero.
    x_ref : array_like, optional (keyword only)
        Finite reference point in the original problem's coordinates. It is
        information about the source: features never transport it, and the
        problem is never evaluated at it. It is not a featured initial point.

    Notes
    -----
    The target is recomputed as ``merit_fun(fun, maxcv, maxcv_init)`` for each
    run, including on load with a different merit function. A custom merit
    need not preserve objective ordering. Run values below the
    reference are never clamped. Validation calls no objective or constraint.

    Compatibility: the optional fourth positional argument ``mapping``
    accepts the earlier
    ``feasible_objective/1`` and ``objective_violation/1`` tokens only. It is
    not a feature callback or a new reference mode. New records omit it;
    normalized records contain ``fun``, ``maxcv``, ``kind``, ``source`` and
    optional ``x_ref``. Earlier kinds ``lower_bound``/``optimum`` normalize to
    ``feasible``; ``best_known``/``target`` normalize to ``merit``. Unknown
    tokens and callables are rejected rather than assigned a guessed meaning.

    See Also
    --------
    Problem : Optimization problem carrying an optional reference.
    FeaturedProblem : Which features retain the reference.
    """

    #: Kinds describing the raw fact, not the implicit cohort minimum.
    KINDS = _REFERENCE_KINDS
    #: Legacy mapping tokens, retained only for compatibility. New records do
    #: not emit them; assigning to this attribute does not extend validation.
    MAPPINGS = _REFERENCE_MAPPINGS
    #: The fields of the record, in order.
    FIELDS = ('fun', 'maxcv', 'kind', 'source')
    # The superseded draft stored a point. Name it for a clear rejection;
    # its coordinate convention was not the original-coordinate x_ref contract.
    _LEGACY_FIELDS = ('point',)

    __slots__ = ('_fun', '_maxcv', '_kind', '_source', '_mapping', '_x_ref')

    def __init_subclass__(cls, **kwargs):
        # A subclass could redefine the registry, a property or the
        # validation, which would be a user-defined mapping by another name.
        raise TypeError('ProblemReference cannot be subclassed: the record and its mapping registry are closed.')

    def __init__(self, fun, kind, source, mapping=None, *, maxcv=0.0, x_ref=None):
        fun = _reference_merit(fun)
        maxcv = _reference_merit(maxcv, 'maxcv')
        if maxcv < 0:
            raise ValueError('The field `maxcv` of a problem reference must be nonnegative.')
        kind = _reference_text(kind, 'kind')
        kind = _REFERENCE_KIND_ALIASES.get(kind, kind)
        if kind not in _REFERENCE_KINDS:
            raise ValueError(f'The field `kind` of a problem reference must be one of {_REFERENCE_KINDS}, not {kind!r}.')
        source = _reference_text(source, 'source')
        if not source.strip():
            raise ValueError('The field `source` of a problem reference must be a non-empty provenance string.')
        if callable(mapping):
            raise TypeError('The field `mapping` of a problem reference must be a token of the closed registry '
                            f'{_REFERENCE_MAPPINGS}; callables and user-defined mappings are not accepted.')
        if mapping is not None and not isinstance(mapping, str):
            raise TypeError('The field `mapping` of a problem reference must be a string token of the closed registry '
                            f'{_REFERENCE_MAPPINGS}.')
        mapping = 'objective_violation/1' if mapping is None else _reference_text(mapping, 'mapping')
        if mapping not in _REFERENCE_MAPPINGS:
            raise ValueError(f'Unknown problem reference mapping {mapping!r}; the closed registry is '
                             f'{_REFERENCE_MAPPINGS}. An unknown mapping is rejected, never guessed.')
        if maxcv != 0 and (kind == 'feasible' or mapping == 'feasible_objective/1'):
            raise ValueError('The field `maxcv` must be zero for feasible references and legacy feasible_objective/1 records.')
        object.__setattr__(self, '_fun', fun)
        object.__setattr__(self, '_maxcv', maxcv)
        object.__setattr__(self, '_kind', kind)
        object.__setattr__(self, '_source', source)
        object.__setattr__(self, '_mapping', 'objective_violation/1')
        if x_ref is not None:
            # Same type rule as the scalar fields (and as MATLAB): booleans,
            # strings, complex and object values are not coordinates and are
            # not coerced with astype(float).
            if isinstance(x_ref, (str, bytes)):
                raise TypeError('The reference `x_ref` must be a real one-dimensional array.')
            try:
                raw_point = np.asarray(x_ref)
            except Exception as exc:
                raise TypeError('The reference `x_ref` must be a real one-dimensional array.') from exc
            if raw_point.dtype.kind not in 'iuf':
                raise TypeError('The reference `x_ref` must be a real one-dimensional array.')
            point = _process_1d_array(x_ref, 'The reference `x_ref` must be a real one-dimensional array.')
            if point.size == 0 or not np.all(np.isfinite(point)):
                raise ValueError('The reference `x_ref` must be nonempty and finite.')
            # A tuple owns the data and preserves the immutable/hashable fact
            # contract. Public reads return a copy; provider buffers cannot
            # mutate a target after the problem has been constructed.
            x_ref = tuple(float(value) for value in point)
        object.__setattr__(self, '_x_ref', x_ref)

    @classmethod
    def from_record(cls, value):
        """
        Normalize a validated instance or a complete raw four-field record.
        The exact earlier feasible-objective draft is migrated explicitly;
        missing required fields and unknown legacy mappings are rejected. ``x_ref``
        is optional; the former ambiguous ``point`` layout is still rejected.
        """
        if isinstance(value, cls):
            return value
        if not isinstance(value, Mapping):
            raise TypeError('The argument `reference` for problem must be a ProblemReference or a mapping with the '
                            f'fields {cls.FIELDS}; a naked scalar has no kind or provenance and is rejected.')
        # The earlier four-field draft has an unambiguous feasible-objective
        # token. Accept that exact layout as (fun=merit, maxcv=0), never an
        # arbitrary precomputed merit or a record containing a reference point.
        if set(value) == {'merit', 'kind', 'source', 'mapping'}:
            if callable(value['mapping']):
                raise TypeError('Reference mappings use a closed registry; callables and user-defined mappings are not accepted.')
            if value['mapping'] != 'feasible_objective/1':
                raise ValueError('The closed registry requires feasible_objective/1 for a legacy merit record; its meaning cannot be guessed.')
            return cls(value['merit'], value['kind'], value['source'], value['mapping'])
        legacy = [key for key in cls._LEGACY_FIELDS if key in value]
        if legacy:
            raise ValueError(f'The problem reference field(s) {legacy} belong to a superseded record layout. Such a '
                             f'record is rejected and never reinterpreted; state the fields {cls.FIELDS}.')
        unknown = [key for key in value if key not in (*cls.FIELDS, 'x_ref', 'mapping')]
        if unknown:
            raise ValueError(f'Unknown problem reference field(s) {unknown!r}; the fields are {cls.FIELDS}.')
        missing = [key for key in cls.FIELDS if key not in value]
        if missing:
            raise ValueError(f'The problem reference is missing the required field(s) {missing}; all of {cls.FIELDS} '
                             'are required.')
        if 'mapping' in value and value['mapping'] is None:
            raise TypeError('A legacy reference mapping must be a string token, not None.')
        return cls(value['fun'], value['kind'], value['source'], value.get('mapping'),
                   maxcv=value['maxcv'], x_ref=value.get('x_ref'))

    def __setattr__(self, key, value):
        raise AttributeError('ProblemReference is immutable.')

    def __delattr__(self, key):
        raise AttributeError('ProblemReference is immutable.')

    def __reduce__(self):
        # Serialized as raw native fields. Loading validates them again
        # and yields unknown (``None``) for a record this version rejects.
        return _restore_problem_reference, (self.as_dict(),)

    def __setstate__(self, state):
        # Never reached by a stream this class writes (see ``__reduce__``). A
        # stream that restores instance state directly was written for another
        # record layout, so its content is not read at all.
        raise TypeError('This serialized ProblemReference uses a superseded record layout; it is rejected and never '
                        f'reinterpreted. Build the record again with the fields {self.FIELDS}.')

    def __eq__(self, other):
        if not isinstance(other, ProblemReference):
            return NotImplemented
        return self._key() == other._key()

    def __ne__(self, other):
        result = self.__eq__(other)
        return result if result is NotImplemented else not result

    def __hash__(self):
        return hash(self._key())

    def __repr__(self):
        point = '' if self._x_ref is None else f', x_ref={self.x_ref!r}'
        return (f'ProblemReference(fun={self._fun!r}, maxcv={self._maxcv!r}, kind={self._kind!r}, '
                f'source={self._source!r}{point})')

    def _key(self):
        return self._fun, self._maxcv, self._kind, self._source, self._x_ref

    @property
    def x_ref(self):
        """Owned copy of the optional witness in the original coordinates."""
        return None if self._x_ref is None else np.array(self._x_ref, dtype=float)

    @property
    def merit(self):
        """Earlier draft alias for ``fun``; this is NOT a computed merit."""
        return self._fun

    @property
    def fun(self):
        """Raw objective value at the reference, or a feasible objective bound."""
        return self._fun

    @property
    def maxcv(self):
        """Total constraint violation paired with ``fun``."""
        return self._maxcv

    @property
    def kind(self):
        """The kind of the raw objective/violation fact."""
        return self._kind

    @property
    def source(self):
        """Provenance of the record."""
        return self._source

    @property
    def mapping(self):
        """Compatibility token for the raw pair; new records omit this field."""
        return self._mapping

    def as_dict(self):
        """Native copy of the raw facts and optional witness, not cached merit."""
        record = {'fun': self._fun, 'maxcv': self._maxcv, 'kind': self._kind,
                  'source': self._source}
        if self._x_ref is not None:
            record['x_ref'] = list(self._x_ref)
        return record


def _propagated_reference(reference, stages, reason=None):
    """
    The reference fact behind ``stages``, given as ``(name, options)`` pairs in
    order: return the retained reference and no reason, or None and the first
    fallback reason. A later stage never restores an invalidated reference; see
    `optiprofiler.feature_definitions.retains_reference`.
    """
    if reference is None:
        return None, reason
    for name, options in stages:
        if not _stage_retains_reference(name, options):
            reason = ('custom_feature' if name == FeatureName.CUSTOM else
                      'quantized_ground_truth' if name == FeatureName.QUANTIZED else 'unsupported_feature')
            return None, reason
    # Scoring truth evaluates residuals in the predecessor/original
    # coordinates, not the transformed constraints handed to a solver.
    # Consequently even a nonzero reference maxcv survives a built-in
    # change of variables. x_ref is source metadata in original coordinates;
    # transporting it here adds work but cannot improve convergence targets.
    return reference, None


class Problem:
    r"""
    Optimization problem to be used in the benchmarking.

    ``Problem`` describes an optimization problem with the following
    structure:

    .. math::

        \min \quad & \mathrm{fun}(x) \\
        \text{s.t.} \quad & x_l \le x \le x_u, \\
        & A_{\mathrm{ub}} x \le b_{\mathrm{ub}}, \\
        & A_{\mathrm{eq}} x = b_{\mathrm{eq}}, \\
        & c_{\mathrm{ub}}(x) \le 0, \\
        & c_{\mathrm{eq}}(x) = 0, \\
        & \text{with initial point } x_0,

    where ``fun`` is the objective function, ``x`` is the variable to
    optimize, ``xl`` and ``xu`` are the lower and upper bounds, ``aub`` and
    ``bub`` are the coefficient matrix and right-hand side vector of the
    linear inequality constraints, ``aeq`` and ``beq`` are the coefficient
    matrix and right-hand side vector of the linear equality constraints,
    ``cub`` is the function of nonlinear inequality constraints, and ``ceq``
    is the function of nonlinear equality constraints.

    Parameters
    ----------
    fun : callable
        Objective function to be minimized: ``fun(x) -> float``, where
        ``x`` is an array with shape ``(n,)``.
    x0 : array_like, shape (n,)
        Initial guess.
    name : str, optional
        Name of the problem. Default is ``'Unnamed Problem'``.
    xl : array_like, shape (n,), optional
        Lower bounds on the variables ``xl <= x``. Default is ``-numpy.inf``
        for each component, which means no bound. NaN and ``+inf`` are
        rejected.
    xu : array_like, shape (n,), optional
        Upper bounds on the variables ``x <= xu``. Default is ``numpy.inf``
        for each component, which means no bound. NaN and ``-inf`` are
        rejected.
    aub : array_like, shape (bub.size, n), optional
        Coefficient matrix of the linear inequality constraints
        ``aub @ x <= bub``. Default is an empty matrix. Its entries must be
        finite.
    bub : array_like, optional
        Right-hand side of the linear inequality constraints
        ``aub @ x <= bub``. Default is an empty vector. ``+inf`` means that
        the row imposes no constraint: it stays in ``aub`` and ``bub`` and
        ``m_linear_ub`` does not count it. NaN and ``-inf`` are rejected.
    aeq : array_like, shape (m_linear_eq, n), optional
        Coefficient matrix of the linear equality constraints
        ``aeq @ x == beq``. Default is an empty matrix. Its entries must be
        finite.
    beq : array_like, shape (m_linear_eq,), optional
        Right-hand side of the linear equality constraints
        ``aeq @ x == beq``. Default is an empty vector. Its entries must be
        finite.
    cub : callable, optional
        Nonlinear inequality constraints ``cub(x) <= 0``:
        ``cub(x) -> array_like, shape (m_nonlinear_ub,)``. Default returns
        an empty array.
    ceq : callable, optional
        Nonlinear equality constraints ``ceq(x) == 0``:
        ``ceq(x) -> array_like, shape (m_nonlinear_eq,)``. Default returns
        an empty array.
    grad : callable, optional
        Gradient of the objective function: ``grad(x) -> array, shape (n,)``.
        Default returns an empty array.
    hess : callable, optional
        Hessian of the objective function:
        ``hess(x) -> array, shape (n, n)``. Default returns an empty matrix.
    jcub : callable, optional
        Jacobian of the nonlinear inequality constraints:
        ``jcub(x) -> array, shape (m_nonlinear_ub, n)``. The number of
        columns must equal ``n`` and the number of rows must equal
        ``m_nonlinear_ub``. Default returns an empty matrix.
    jceq : callable, optional
        Jacobian of the nonlinear equality constraints:
        ``jceq(x) -> array, shape (m_nonlinear_eq, n)``. Default returns
        an empty matrix.
    hcub : callable, optional
        Hessians of the nonlinear inequality constraints:
        ``hcub(x) -> list of arrays, each shape (n, n)``. The *i*-th
        element is the Hessian of the *i*-th constraint in ``cub``. Default
        returns an empty list.
    hceq : callable, optional
        Hessians of the nonlinear equality constraints:
        ``hceq(x) -> list of arrays, each shape (n, n)``. Default returns
        an empty list.
    reference : ProblemReference or dict, optional
        Optional raw reference fact of the problem, stated by its author
        or provider: a `ProblemReference` or a dict with exactly the fields
        ``fun``, ``maxcv``, ``kind`` and ``source``, with optional original-coordinate
        ``x_ref``. New records need no mapping token. A naked scalar, a
        record with unknown fields and an unknown legacy mapping are rejected. Omitted
        means unknown. The record is validated structurally, first of all the
        arguments and without evaluating anything, so a reference adds no
        callback call to building or loading a problem.

    Attributes
    ----------
    name : str
        Name of the problem.
    x0 : numpy.ndarray, shape (n,)
        Initial guess.
    xl : numpy.ndarray, shape (n,)
        Lower bounds on the variables.
    xu : numpy.ndarray, shape (n,)
        Upper bounds on the variables.
    aub : numpy.ndarray, shape (bub.size, n)
        Coefficient matrix of the linear inequality constraints.
    bub : numpy.ndarray
        Right-hand side of the linear inequality constraints.
    aeq : numpy.ndarray, shape (m_linear_eq, n)
        Coefficient matrix of the linear equality constraints.
    beq : numpy.ndarray, shape (m_linear_eq,)
        Right-hand side of the linear equality constraints.
    ptype : str
        Type of the problem: ``'u'`` (unconstrained), ``'b'``
        (bound-constrained), ``'l'`` (linearly constrained), or ``'n'``
        (nonlinearly constrained).
    n : int
        Dimension of the problem (length of ``x``).
    mb : int
        Number of finite bound constraints.
    m_linear_ub : int
        Number of linear inequality constraints: the rows of ``aub`` whose
        right-hand side is not ``+inf``.
    m_linear_eq : int
        Number of linear equality constraints.
    m_nonlinear_ub : int
        Number of nonlinear inequality constraints.
    m_nonlinear_eq : int
        Number of nonlinear equality constraints.
    mlcon : int
        Total number of linear constraints (``m_linear_ub + m_linear_eq``).
    mnlcon : int
        Total number of nonlinear constraints
        (``m_nonlinear_ub + m_nonlinear_eq``).
    mcon : int
        Total number of constraints (``mlcon + mnlcon``).
    reference : ProblemReference or None
        Raw author/provider fact, or ``None`` when unknown. Standard profiles
        convert the effective featured record with the current merit function.
        Unknown references keep the V1 cohort minimum. It is not a floor:
        measured run merits can fall below it and are never clamped.

    Methods
    -------
    fun(x)
        Evaluate the objective function.
    grad(x)
        Evaluate the gradient of the objective function.
    hess(x)
        Evaluate the Hessian of the objective function.
    cub(x)
        Evaluate the nonlinear inequality constraints.
    ceq(x)
        Evaluate the nonlinear equality constraints.
    jcub(x)
        Evaluate the Jacobian of the nonlinear inequality constraints.
    jceq(x)
        Evaluate the Jacobian of the nonlinear equality constraints.
    hcub(x)
        Evaluate the Hessians of the nonlinear inequality constraints.
    hceq(x)
        Evaluate the Hessians of the nonlinear equality constraints.
    maxcv(x)
        Compute the maximum constraint violation at ``x``, defined as the
        maximum of the infinity norms of ``max(xl - x, 0)``,
        ``max(x - xu, 0)``, ``max(aub @ x - bub, 0)``,
        ``aeq @ x - beq``, ``max(cub(x), 0)``, and ``ceq(x)``.
    project_x0()
        Attempt to project the initial guess ``x0`` onto the feasible
        region (may fail).

    See Also
    --------
    Feature : Feature applied to problems during benchmarking.
    FeaturedProblem : Problem equipped with a specific feature.
    benchmark : Main benchmarking function.

    Examples
    --------
    Consider the unconstrained problem of minimizing the Rosenbrock function

    .. math::

        f(x) = 100 (x_2 - x_1^2)^2 + (1 - x_1)^2.

    To create an instance of the class ``Problem`` for this problem:

    .. code-block:: python

        from optiprofiler import Problem

        def rosen(x):
            return 100 * (x[1] - x[0] ** 2) ** 2 + (1 - x[0]) ** 2

        problem = Problem(rosen, [0, 0])

    The second argument ``[0, 0]`` is the initial guess. This instance can
    now be used to evaluate the objective function at any point and access
    extra information about the problem:

    .. code-block:: python

        problem.fun(problem.x0)  # returns 1.0
        problem.xl               # array([-inf, -inf])
        problem.xu               # array([inf, inf])

    The optional arguments of the constructor can be used to specify
    constraints. For example, to specify that the variables must be
    nonnegative:

    .. code-block:: python

        problem = Problem(rosen, [0, 0], xl=[0, 0])
        problem.xl  # array([0., 0.])

    Nonlinear inequality constraints can be specified using ``cub``. For
    example, to require :math:`x_1^2 + x_2^2 \le 1` and
    :math:`x_1^3 - x_2^2 \le 1`:

    .. code-block:: python

        def cub(x):
            return [x[0] ** 2 + x[1] ** 2 - 1, x[0] ** 3 - x[1] ** 2 - 1]

        problem = Problem(rosen, [0, 0], cub=cub)
        problem.cub(problem.x0)  # array([-1., -1.])

    The number of nonlinear inequality constraints is inferred
    automatically from the return value of ``cub`` at ``x0``. Nonlinear
    equality constraints can be specified in a similar way using ``ceq``.
    """

    def __init__(self, fun, x0, name=None, xl=None, xu=None, aub=None, bub=None, aeq=None, beq=None, cub=None, ceq=None, grad=None, hess=None, jcub=None, jceq=None, hcub=None, hceq=None, reference=None):
        """
        Initialize an optimization problem.

        Parameters
        ----------
        fun : callable
            Objective function to be minimized.

                ``fun(x) -> float``

            where ``x`` is an array with shape (n,).
        x0 : array_like, shape (n,)
            Initial guess.
        xl : array_like, shape (n,), optional
            Lower bounds on the variables ``xl <= x``.
        xu : array_like, shape (n,), optional
            Upper bounds on the variables ``x <= xu``.
        aub : array_like, shape (bub.size, n), optional
            Coefficient matrix of the linear constraints ``aub @ x <= bub``.
        bub : array_like, optional
            Right-hand side of the linear constraints ``aub @ x <= bub``.
        aeq : array_like, shape (m_linear_eq, n), optional
            Coefficient matrix of the linear constraints ``aeq @ x == beq``.
        beq : array_like, shape (m_linear_eq,), optional
            Right-hand side of the linear constraints ``aeq @ x == beq``.
        cub : callable, optional
            Nonlinear inequality constraint ``cub(x) <= 0``.

                ``cub(x) -> array_like, shape (m_nonlinear_ub,)``

            where ``x`` is an array with shape (n,).
        ceq : callable, optional
            Nonlinear equality constraint ``ceq(x) == 0``.

                ``ceq(x) -> array_like, shape (m_nonlinear_eq,)``

            where ``x`` is an array with shape (n,).
        reference : `optiprofiler.opclasses.ProblemReference` or dict, optional
            Raw reference fact: fields ``fun``, ``maxcv``, ``kind``, ``source``
            and optional original-coordinate ``x_ref``. Omitted means
            unknown. See the class documentation.

        Raises
        ------
        TypeError
            If an argument received an invalid value.
        ValueError
            If the arguments are inconsistent.
        """

        # Preprocess the optional reference fact, before anything
        # else: the check is purely structural (raw scalars, provenance,
        # a registry token) and evaluates nothing, so a malformed record is
        # rejected before any callback of the problem is touched. The
        # constraint callbacks are probed at `x0` further below, for their
        # dimensions; that happens with or without a reference, which
        # therefore adds no callback call.
        self._reference = None if reference is None else ProblemReference.from_record(reference)
        self._reference_fallback_reason = None

        # Preprocess the objective function.
        self._fun = fun
        if not callable(self._fun):
            raise TypeError('The argument `fun` for problem must be callable.')

        # Preprocess the initial guess.
        self._x0 = _process_1d_array(x0, 'The argument `x0` for problem must be a one-dimensional array.')
        if self._reference is not None and self._reference.x_ref is not None \
                and self._reference.x_ref.size != self._x0.size:
            raise ValueError('The reference `x_ref` must have the same dimension as `x0`.')

        # Preprocess the name.
        self._name = name
        if self._name is not None and not isinstance(self._name, str):
            raise TypeError('The argument `name` for problem must be a string.')

        # Preprocess the bound constraints.
        self._xl = xl
        if self._xl is not None:
            self._xl = _process_1d_array(self._xl, 'The argument `xl` for problem must be a one-dimensional array.')
        self._xu = xu
        if self._xu is not None:
            self._xu = _process_1d_array(self._xu, 'The argument `xu` for problem must be a one-dimensional array.')

        # Preprocess the linear constraints.
        self._aub = aub
        if self._aub is not None:
            self._aub = _process_2d_array(self._aub, 'The argument `aub` for problem must be a two-dimensional array.')
        self._bub = bub
        if self._bub is not None:
            self._bub = _process_1d_array(self._bub, 'The argument `bub` for problem must be a one-dimensional array.')
        self._aeq = aeq
        if self._aeq is not None:
            self._aeq = _process_2d_array(self._aeq, 'The argument `aeq` for problem must be a two-dimensional array.')
        self._beq = beq
        if self._beq is not None:
            self._beq = _process_1d_array(self._beq, 'The argument `beq` for problem must be a one-dimensional array.')
        for key, value in (('xl', self._xl), ('xu', self._xu), ('aub', self._aub),
                           ('bub', self._bub), ('aeq', self._aeq), ('beq', self._beq)):
            _check_constraint_values(key, value, f'The argument `{key}` for problem')

        # Preprocess the nonlinear constraints.
        self._m_nonlinear_ub = 0
        self._cub = cub
        if self._cub is not None:
            if not callable(self._cub):
                raise TypeError('The argument `cub` for problem must be callable.')
            else:
                try:
                    c = _process_1d_array(self._cub(self._x0), 'The return value of the argument `cub` for problem must be a one-dimensional array.')
                    self._m_nonlinear_ub = c.size
                except Exception as err:
                    raise ValueError('Failed to determine the number of nonlinear inequality constraints at the initial guess.') from err
        self._m_nonlinear_eq = 0
        self._ceq = ceq
        if self._ceq is not None:
            if not callable(self._ceq):
                raise TypeError('The argument `ceq` for problem must be callable.')
            else:
                try:
                    c = _process_1d_array(self._ceq(self._x0), 'The return value of the argument `ceq` for problem must be a one-dimensional array.')
                    self._m_nonlinear_eq = c.size
                except Exception as err:
                    raise ValueError('Failed to determine the number of nonlinear equality constraints at the initial guess.') from err

        # Preprocess the gradient and the Hessian of the objective function.
        self._grad = grad
        if self._grad is not None:
            if not callable(self._grad):
                raise TypeError('The argument `grad` for problem must be callable.')
        self._hess = hess
        if self._hess is not None:
            if not callable(self._hess):
                raise TypeError('The argument `hess` for problem must be callable.')

        # Preprocess the Jacobian and the Hessian of the nonlinear constraints.
        self._jcub = jcub
        if self._jcub is not None:
            if not callable(self._jcub):
                raise TypeError('The argument `jcub` for problem must be callable.')
        self._jceq = jceq
        if self._jceq is not None:
            if not callable(self._jceq):
                raise TypeError('The argument `jceq` for problem must be callable.')
        self._hcub = hcub
        if self._hcub is not None:
            if not callable(self._hcub):
                raise TypeError('The argument `hcub` for problem must be callable.')
        self._hceq = hceq
        if self._hceq is not None:
            if not callable(self._hceq):
                raise TypeError('The argument `hceq` for problem must be callable.')

        # Check that the arguments are consistent.
        if self.xl.size != self.n:
            raise ValueError(f'The argument `xl` for problem must have size {self.n}.')
        if self.xu.size != self.n:
            raise ValueError(f'The argument `xu` for problem must have size {self.n}.')
        if self.aub.shape != (self.bub.size, self.n):
            raise ValueError(f'The argument `aub` for problem must have shape {(self.bub.size, self.n)}.')
        if self.aeq.shape != (self.beq.size, self.n):
            raise ValueError(f'The argument `aeq` for problem must have shape {(self.beq.size, self.n)}.')

    @property
    def n(self):
        """
        Dimension of the problem.

        Returns
        -------
        int
            Dimension of the problem.
        """
        return self.x0.size

    @property
    def mb(self):
        """
        Number of bound constraints.

        Returns
        -------
        int
            Number of bound constraints.
        """
        return sum(self.xl > -np.inf) + sum(self.xu < np.inf)

    @property
    def m_linear_ub(self):
        """
        Number of linear inequality constraints.

        A row whose right-hand side is ``+inf`` imposes no constraint and is
        not counted.

        Returns
        -------
        int
            Number of linear inequality constraints.
        """
        return sum(~np.isinf(self.bub))

    @property
    def m_linear_eq(self):
        """
        Number of linear equality constraints.

        Returns
        -------
        int
            Number of linear equality constraints.
        """
        return self.beq.size

    @property
    def m_nonlinear_ub(self):
        """
        Number of nonlinear inequality constraints.

        Returns
        -------
        int
            Number of nonlinear inequality constraints.
        """
        return self._m_nonlinear_ub

    @property
    def m_nonlinear_eq(self):
        """
        Number of nonlinear equality constraints.

        Returns
        -------
        int
            Number of nonlinear equality constraints.
        """
        return self._m_nonlinear_eq

    @property
    def mlcon(self):
        """
        Total number of linear constraints (inequality and equality).

        Returns
        -------
        int
            Total number of linear constraints.
        """
        return self.m_linear_ub + self.m_linear_eq

    @property
    def mnlcon(self):
        """
        Total number of nonlinear constraints (inequality and equality).

        Returns
        -------
        int
            Total number of nonlinear constraints.
        """
        return self.m_nonlinear_ub + self.m_nonlinear_eq

    @property
    def mcon(self):
        """
        Total number of constraints (linear and nonlinear).

        Returns
        -------
        int
            Total number of constraints.
        """
        return self.mlcon + self.mnlcon

    @property
    def ptype(self):
        """
        Type of the problem.

        Returns
        -------
        str
            Type of the problem.
        """
        try:
            if self.mnlcon > 0:
                return 'n'
            elif self.mlcon > 0:
                return 'l'
            elif self.mb > 0:
                return 'b'
            else:
                return 'u'
        except ValueError:
            return 'n'

    @property
    def name(self):
        """
        Name of the problem.

        Returns
        -------
        str
            Name of the problem.
        """
        return self._name if self._name is not None else 'Unnamed Problem'

    @property
    def x0(self):
        """
        Initial guess.

        Returns
        -------
        `numpy.ndarray`, shape (n,)
            Initial guess.
        """
        return np.copy(self._x0)

    @property
    def xl(self):
        """
        Lower bounds on the variables.

        Returns
        -------
        `numpy.ndarray`, shape (n,)
            Lower bounds on the variables.
        """
        return np.copy(self._xl) if self._xl is not None else np.full(self.n, -np.inf)

    @property
    def xu(self):
        """
        Upper bounds on the variables.

        Returns
        -------
        `numpy.ndarray`, shape (n,)
            Upper bounds on the variables.
        """
        return np.copy(self._xu) if self._xu is not None else np.full(self.n, np.inf)

    @property
    def aub(self):
        """
        Coefficient matrix of the linear constraints ``aub @ x <= bub``.

        Returns
        -------
        `numpy.ndarray`, shape (bub.size, n)
            Coefficient matrix of the linear inequality constraints.
        """
        return np.copy(self._aub) if self._aub is not None else np.empty((0, self.n))

    @property
    def bub(self):
        """
        Right-hand side of the linear constraints ``aub @ x <= bub``.

        Returns
        -------
        `numpy.ndarray`
            Right-hand side of the linear inequality constraints.
        """
        return np.copy(self._bub) if self._bub is not None else np.empty(0)

    @property
    def aeq(self):
        """
        Coefficient matrix of the linear constraints ``aeq @ x == beq``.

        Returns
        -------
        `numpy.ndarray`, shape (m_linear_eq, n)
            Coefficient matrix of the linear equality constraints.
        """
        return np.copy(self._aeq) if self._aeq is not None else np.empty((0, self.n))

    @property
    def beq(self):
        """
        Right-hand side of the linear constraints ``aeq @ x == beq``.

        Returns
        -------
        `numpy.ndarray`, shape (m_linear_eq,)
            Right-hand side of the linear equality constraints.
        """
        return np.copy(self._beq) if self._beq is not None else np.empty(0)

    @property
    def reference(self):
        """
        Raw objective/total-violation reference fact of the problem.

        Returns
        -------
        `ProblemReference` or None
            The author/provider record, or ``None`` when unknown. An object
            serialized before the record existed, or holding anything that is
            not a validated record, reads as unknown.
        """
        # Only a validated, immutable record is ever handed out: whatever a
        # foreign or older serialization left in the instance reads as
        # unknown and is never reinterpreted.
        reference = getattr(self, '_reference', None)
        return reference if isinstance(reference, ProblemReference) else None

    def fun(self, x):
        """
        Evaluate the objective function.

        The optimization problem is to minimize the objective function.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the objective function.

        Returns
        -------
        float
            Value of the objective function at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `fun` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `fun` in problem must have size {self.n}.')
        try:
            f = self._fun(x)
            # NumPy complex scalars can be cast to float while silently
            # discarding their imaginary component. A real-domain violation
            # must remain an invalid evaluation, not a plausible real score.
            if np.iscomplexobj(f):
                raise ValueError('The objective function must return a real scalar.')
            f = float(f)
        except Exception as err:
            logger = get_logger(__name__)
            logger.warning(f'Failed to evaluate the objective function: {shorten_log_message(err)}')
            f = np.nan
        return f

    def grad(self, x):
        """
        Evaluate the gradient of the objective function.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the gradient of the objective function.

        Returns
        -------
        `numpy.ndarray`, shape (n,)
            Gradient of the objective function at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `grad` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `grad` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `grad` in problem must have size {self.n}.')
        if self._grad is None:
            g = np.empty(0)
        else:
            try:
                g = self._grad(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the gradient of the objective function: {shorten_log_message(err)}')
                g = np.full(self.n, np.nan)
            g = _process_1d_array(g, 'The return value of the argument `grad` for problem must be a one-dimensional array.')
            if g.size != 0 and g.size != self.n:
                raise ValueError(f'The return value of the argument `grad` for problem must have size {self.n}.')
        return g

    def hess(self, x):
        """
        Evaluate the Hessian of the objective function.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the Hessian of the objective function.

        Returns
        -------
        `numpy.ndarray`, shape (n, n)
            Hessian of the objective function at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `hess` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `hess` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `hess` in problem must have size {self.n}.')
        if self._hess is None:
            h = np.empty((0, 0))
        else:
            try:
                h = self._hess(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the Hessian of the objective function: {shorten_log_message(err)}')
                h = np.full((self.n, self.n), np.nan)
            h = _process_2d_array(h, 'The return value of the argument `hess` for problem must be a two-dimensional array.')
            if h.size != 0 and h.shape != (self.n, self.n):
                raise ValueError(f'The return value of the argument `hess` for problem must have shape {(self.n, self.n)}.')
        return h

    def cub(self, x):
        """
        Evaluate the nonlinear constraints ``cub(x) <= 0``.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the nonlinear inequality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_ub,)
            Values of the nonlinear inequality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `cub` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `cub` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `cub` in problem must have size {self.n}.')
        if self._cub is None:
            c = np.empty(0)
        else:
            try:
                c = self._cub(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the nonlinear inequality constraint function: {shorten_log_message(err)}')
                c = np.full(self.m_nonlinear_ub, np.nan)
            c = _process_1d_array(c, 'The return value of the argument `cub` for problem must be a one-dimensional array.')
            if c.size != 0 and c.size != self.m_nonlinear_ub:
                raise ValueError(f'The return value of the argument `cub` for problem must have size {self.m_nonlinear_ub}.')
        return c

    def ceq(self, x):
        """
        Evaluate the nonlinear constraints ``ceq(x) == 0``.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the nonlinear equality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_eq,)
            Values of the nonlinear equality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `ceq` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `ceq` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `ceq` in problem must have size {self.n}.')
        if self._ceq is None:
            c = np.empty(0)
        else:
            try:
                c = self._ceq(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the nonlinear equality constraint function: {shorten_log_message(err)}')
                c = np.full(self.m_nonlinear_eq, np.nan)
            c = _process_1d_array(c, 'The return value of the argument `ceq` for problem must be a one-dimensional array.')
            if c.size != 0 and c.size != self.m_nonlinear_eq:
                raise ValueError(f'The return value of the argument `ceq` for problem must have size {self.m_nonlinear_eq}.')
        return c

    def jcub(self, x):
        """
        Evaluate the Jacobian of the nonlinear inequality constraints.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the Jacobian of the nonlinear inequality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_ub, n)
            Jacobian of the nonlinear inequality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `jcub` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `jcub` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `jcub` in problem must have size {self.n}.')
        if self._jcub is None:
            j = np.empty((0, 0))
        else:
            try:
                j = self._jcub(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the Jacobian of the nonlinear inequality constraint function: {shorten_log_message(err)}')
                j = np.full((self.m_nonlinear_ub, self.n), np.nan)
            j = _process_2d_array(j, 'The return value of the argument `jcub` for problem must be a two-dimensional array.')
            if j.size != 0 and j.shape != (self.m_nonlinear_ub, self.n):
                raise ValueError(f'The return value of the argument `jcub` for problem must have shape {(self.m_nonlinear_ub, self.n)}.')
        return j

    def jceq(self, x):
        """
        Evaluate the Jacobian of the nonlinear equality constraints.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the Jacobian of the nonlinear equality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_eq, n)
            Jacobian of the nonlinear equality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `jceq` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `jceq` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `jceq` in problem must have size {self.n}.')
        if self._jceq is None:
            j = np.empty((0, 0))
        else:
            try:
                j = self._jceq(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the Jacobian of the nonlinear equality constraint function: {shorten_log_message(err)}')
                j = np.full((self.m_nonlinear_eq, self.n), np.nan)
            j = _process_2d_array(j, 'The return value of the argument `jceq` for problem must be a two-dimensional array.')
            if j.size != 0 and j.shape != (self.m_nonlinear_eq, self.n):
                raise ValueError(f'The return value of the argument `jceq` for problem must have shape {(self.m_nonlinear_eq, self.n)}.')
        return j

    def hcub(self, x):
        """
        Evaluate the Hessian of the nonlinear inequality constraints.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the Hessian of the nonlinear inequality constraints.

        Returns
        -------
        `list` of `numpy.ndarray`, shape (m_nonlinear_ub,)
            List of Hessians of the nonlinear inequality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `hcub` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `hcub` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `hcub` in problem must have size {self.n}.')
        if self._hcub is None:
            h = []
        else:
            try:
                h = self._hcub(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the Hessian of the nonlinear inequality constraint function: {shorten_log_message(err)}')
                h = [np.full((self.n, self.n), np.nan)] * self.m_nonlinear_ub
            h = [_process_2d_array(h_i, 'Each element of the return value of the argument `hcub` for problem must be a two-dimensional array.') for h_i in h]
            if len(h) != self.m_nonlinear_ub:
                raise ValueError(f'The return value of the argument `hcub` for problem must have {self.m_nonlinear_ub} elements.')
            for h_i in h:
                if h_i.size != 0 and h_i.shape != (self.n, self.n):
                    raise ValueError(f'Each element of the return value of the argument `hcub` for problem must have shape {(self.n, self.n)}.')
        return h

    def hceq(self, x):
        """
        Evaluate the Hessian of the nonlinear equality constraints.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the Hessian of the nonlinear equality constraints.

        Returns
        -------
        `list` of `numpy.ndarray`, shape (m_nonlinear_eq,)
            List of Hessians of the nonlinear equality constraints at `x`.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `hceq` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `hceq` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `hceq` in problem must have size {self.n}.')
        if self._hceq is None:
            h = []
        else:
            try:
                h = self._hceq(x)
            except Exception as err:
                logger = get_logger(__name__)
                logger.warning(f'Failed to evaluate the Hessian of the nonlinear equality constraint function: {shorten_log_message(err)}')
                h = [np.full((self.n, self.n), np.nan)] * self.m_nonlinear_eq
            h = [_process_2d_array(h_i, 'Each element of the return value of the argument `hceq` for problem must be a two-dimensional array.') for h_i in h]
            if len(h) != self.m_nonlinear_eq:
                raise ValueError(f'The return value of the argument `hceq` for problem must have {self.m_nonlinear_eq} elements.')
            for h_i in h:
                if h_i.size != 0 and h_i.shape != (self.n, self.n):
                    raise ValueError(f'Each element of the return value of the argument `hceq` for problem must have shape {(self.n, self.n)}.')
        return h

    def _maxcv(self, x):
        """
        Evaluate the maximum constraint violations.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the maximum constraint violation.

        Returns
        -------
        float
            Maximum constraint violation.
        float
            Maximum constraint violation for the bound constraints.
        float
            Maximum constraint violation for the linear constraints.
        float
            Maximum constraint violation for the nonlinear constraints.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape.
        """
        x = _process_1d_array(x, 'The argument `x` for method `maxcv` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `maxcv` in problem must have size {self.n}.')
        
        cv = 0.0
        cv_bounds = 0.0
        cv_linear = 0.0
        cv_nonlinear = 0.0

        if self.ptype == 'u':
            return cv, cv_bounds, cv_linear, cv_nonlinear

        if np.any(np.isfinite(self.xl)):
            cv_bounds = np.max(self.xl - x, initial=0.0)
        if np.any(np.isfinite(self.xu)):
            cv_bounds = np.max(x - self.xu, initial=cv_bounds)
        if self.ptype == 'b':
            cv = cv_bounds
            return cv, cv_bounds, cv_linear, cv_nonlinear
        
        if self.aub.size > 0:
            cv_linear = np.max(self.aub @ x - self.bub, initial=0.0)
        if self.aeq.size > 0:
            cv_linear = np.max(np.abs(self.aeq @ x - self.beq), initial=cv_linear)
        if self.ptype == 'l':
            cv = np.maximum(cv_bounds, cv_linear)
            return cv, cv_bounds, cv_linear, cv_nonlinear
        
        if self.m_nonlinear_ub > 0:
            cv_nonlinear = np.max(self.cub(x), initial=0.0)
        if self.m_nonlinear_eq > 0:
            cv_nonlinear = np.max(np.abs(self.ceq(x)), initial=cv_nonlinear)
        cv = np.max([cv_bounds, cv_linear, cv_nonlinear])
        return cv, cv_bounds, cv_linear, cv_nonlinear

    def maxcv(self, x):
        """
        Evaluate the maximum constraint violation.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the maximum constraint violation.

        Returns
        -------
        float
            Maximum constraint violation.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape.
        """
        return self._maxcv(x)[0]

    def project_x0(self):
        """
        Project the initial guess onto the feasible region.
        """
        if self.ptype == 'b':
            self._x0 = np.clip(self._x0, self.xl, self.xu)
        elif self.ptype == 'l' and self.m_linear_ub == 0 and np.all(self.xl == -np.inf) and np.all(self.xu == np.inf):
            self._x0 = self.x0 + lstsq(self.aeq, self.beq - self.aeq @ self.x0)[0]
        elif self.ptype != 'u':
            bounds = Bounds(self.xl, self.xu)
            constraints = []
            if self.m_linear_ub > 0:
                constraints.append(LinearConstraint(self.aub, -np.inf, self.bub))
            if self.m_linear_eq > 0:
                constraints.append(LinearConstraint(self.aeq, self.beq, self.beq))
            if self.m_nonlinear_ub > 0:
                constraints.append(NonlinearConstraint(self.cub, -np.inf, np.zeros(self.m_nonlinear_ub)))
            if self.m_nonlinear_eq > 0:
                constraints.append(NonlinearConstraint(self.ceq, np.zeros(self.m_nonlinear_eq), np.zeros(self.m_nonlinear_eq)))

            def dist_x0_sq(x):
                g = x - self.x0
                return 0.5 * (g @ g), g
            def hessp(x, p):
                return p

            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                minimize_options = {}
                # In SciPy < 1.16, constrained ``minimize`` chooses SLSQP
                # when ``method`` is not specified.  On Python 3.10, SciPy
                # cannot be upgraded past 1.15.x, and the old f2py/Fortran
                # SLSQP wrapper can corrupt native memory for overdetermined
                # equality systems (``m_eq > n``).  The solver still reports
                # status 2 ("More equality constraints than independent
                # variables"), but the process may later abort or segfault
                # during garbage collection.  This is exactly the failure
                # chain observed for PyCUTEst problem JENSMPNE
                # (n = 2, m_eq = 10) when ``project_x0=True``.  Keep the
                # workaround narrow: only this Python/SciPy/version/shape
                # combination avoids the unsafe default SLSQP path.  In the
                # same overdetermined equality case, ``trust-constr`` also
                # needs the SVD projection factorization; otherwise SciPy can
                # fail before returning a projected point with
                # "expected square matrix".
                if (
                    sys.version_info[:2] == (3, 10)
                    and _scipy_version_less_than(1, 16)
                    and self.m_linear_eq + self.m_nonlinear_eq > self.n
                ):
                    minimize_options['method'] = 'trust-constr'
                    minimize_options['options'] = {'factorization_method': 'SVDFactorization'}
                res = minimize(
                    dist_x0_sq,
                    self.x0,
                    jac=True,
                    hessp=hessp,
                    bounds=bounds,
                    constraints=constraints,
                    tol=1e-16,
                    **minimize_options,
                )
            self._x0 = res.x

class FeaturedProblem(Problem):
    r"""
    Subclass of `Problem` that equips an optimization problem with a feature.

    ``Problem`` and its subclass ``FeaturedProblem`` describe the following
    optimization problem:

    .. math::

        \min \quad & \mathrm{fun}(x) \\
        \text{s.t.} \quad & x_l \le x \le x_u, \\
        & A_{\mathrm{ub}} x \le b_{\mathrm{ub}}, \\
        & A_{\mathrm{eq}} x = b_{\mathrm{eq}}, \\
        & c_{\mathrm{ub}}(x) \le 0, \\
        & c_{\mathrm{eq}}(x) = 0, \\
        & \text{with initial point } x_0.

    Parameters
    ----------
    problem : Problem
        The original optimization problem.
    feature : Feature
        The feature to apply to the problem.
    max_eval : int
        Maximum number of function evaluations.
    seed : int, optional
        Nonnegative integer seed for the random number generator.

    Attributes
    ----------
    problem : Problem
        The original (unmodified) optimization problem.
    feature : Feature
        The feature applied to the optimization problem.
    max_eval : int
        Maximum number of function evaluations.
    seed : int
        Seed for the random number generator.
    fun_hist : list of float
        History of evaluated objective function values.
    cub_hist : list of numpy.ndarray
        History of evaluated nonlinear inequality constraint values.
    ceq_hist : list of numpy.ndarray
        History of evaluated nonlinear equality constraint values.
    maxcv_hist : list of float
        History of maximum constraint violations.
    n_eval_fun : int
        Minimum of the number of objective function evaluations and
        ``max_eval``.
    n_eval_cub : int
        Minimum of the number of nonlinear inequality constraint
        evaluations and ``max_eval``.
    n_eval_ceq : int
        Minimum of the number of nonlinear equality constraint evaluations
        and ``max_eval``.
    fun_init : float
        Objective function value at the initial point.
    maxcv_init : float
        Maximum constraint violation at the initial point.
    reference : ProblemReference or None
        The original problem's raw reference fact if the feature retains
        it, otherwise ``None`` (unknown). The record is retained unchanged or
        dropped; nothing is transported or derived, and the rule is the same
        for every kind. Retaining stages: those that change only observations
        (``noisy``, ``truncated``, ``random_nan``,
        ``nonquantifiable_constraints``, ``unrelaxable_constraints``, and
        ``quantized`` with ``ground_truth=False``), ``perturbed_x0``,
        ``permuted`` and ``linearly_transformed``. Every ``custom`` stage uses
        the default target; this release has no reference-conversion callback.
        ``quantized`` with
        ``ground_truth=True`` (the default) makes it unknown, because the
        truth is then the mesh problem. A composition retains the record only
        if every stage does. Nonzero ``maxcv`` survives built-in affine maps
        because scoring keeps original-coordinate residuals. Optional ``x_ref``
        always stays in original coordinates; it is not transported or queried.
        Standard profiles use the current merit function
        to convert a retained record to a per-run target; unknown keeps the
        V1 empirical cohort minimum.

    Notes
    -----
    ``FeaturedProblem`` inherits all methods of ``Problem``, but the
    methods ``fun``, ``cub``, ``ceq``, and ``maxcv`` are modified by the
    input ``Feature``.

    1. When the number of function evaluations reaches ``max_eval``, the
       methods ``fun``, ``cub``, and ``ceq`` will return the values at the
       point where the maximum number of function evaluations was reached.
    2. When the number of function evaluations reaches
       ``termination_eval`` (used internally by ``benchmark``), the
       methods ``fun``, ``cub``, and ``ceq`` will raise an error to
       terminate the optimization process.
    3. The derivative methods ``grad``, ``hess``, ``jcub``, ``jceq``,
       ``hcub`` and ``hceq`` return the derivatives of the callbacks of the
       original problem with respect to the variables the solver works in.
       A feature that changes the variables by ``x = A @ y + b``
       (``permuted``, ``linearly_transformed``, ``custom`` with
       ``mod_affine``) applies the chain rule at the point ``x``: ``grad``
       is ``A.T @ grad(x)``, ``hess`` is ``A.T @ hess(x) @ A``, ``jcub`` and
       ``jceq`` are ``J(x) @ A``, and every element of ``hcub`` and ``hceq``
       is ``A.T @ H(x) @ A``. Every other single feature leaves them as they
       are. They are never derivatives of the observed values: noise,
       truncation, NaN, a mesh or a custom ``mod_fun``, ``mod_cub`` or
       ``mod_ceq`` do not enter them. They cost no evaluation and record no
       history, and a derivative the problem does not provide stays absent
       (empty). A composition of features provides no derivatives
       (``NotImplementedError``).
    4. A single ``quantized`` feature reads the callback of a query once,
       at the snapped point, which is also the recorded truth with
       ``ground_truth=True``. With ``ground_truth=False`` the truth takes
       one more read, at the point of the solver.

    .. note::

        For consistency with the rest of OptiProfiler, we recommend
        defining callables (such as ``fun``) with ``def`` rather than
        ``lambda``. Lambda expressions are not picklable, which prevents
        parallel execution when such callables are eventually passed to
        :func:`~optiprofiler.benchmark` with ``n_jobs > 1``. See
        :ref:`py_callable_picklability` for details.

    See Also
    --------
    Problem : Optimization problem.
    Feature : Feature applied to problems during benchmarking.
    benchmark : Main benchmarking function.

    Examples
    --------
    Create a featured problem with a noisy feature:

    .. code-block:: python

        import numpy as np
        from optiprofiler import Problem, Feature, FeaturedProblem

        def fun(x):
            return np.sum(x ** 2)

        problem = Problem(fun, [1.0, 2.0])
        feature = Feature('noisy')
        fp = FeaturedProblem(problem, feature, max_eval=100, seed=0)
    """

    def __init__(self, problem, feature, max_eval, seed=None):
        """
        Initialize an optimization problem.

        Parameters
        ----------
        problem : `optiprofiler.opclasses.Problem`
            Problem to be used in the benchmarking.
        feature : `optiprofiler.opclasses.Feature`
            Feature to be used in the benchmarking.
        max_eval : int
            Maximum number of function evaluations.
        seed : int, optional
            Seed for the random number generator.

        Raises
        ------
        TypeError
            If an argument received an invalid value.
        """

        self._problem = problem
        _check_problem_constraints(problem)
        # Preprocess the feature.
        self._feature = feature
        if not isinstance(self._feature, Feature):
            raise TypeError('The argument `feature` for featured problem must be an instance of the class Feature.')
        # Explicit execution strategy (recorded in provenance) and a fresh
        # runtime of the only stage for this trial; the specification itself
        # never carries runtime state.
        self.execution_strategy = select_execution_strategy(feature)
        self._runtime = feature._single_stage_runtime()

        # Preprocess the maximum number of function evaluations.
        self._max_eval = _validate_max_eval(max_eval)

        # Preprocess the seed.
        self._seed = _validate_seed(seed)

        # Record the real evaluation numbers.
        self._real_n_eval_fun = 0
        self._real_n_eval_cub = 0
        self._real_n_eval_ceq = 0
        # Whether an evaluation was refused at two times the maximum number of evaluations.
        self._evaluation_limit_reached = False

        # Modify the problem according to the feature.
        self._x0 = self._runtime.modifier_x0(self._seed, self._problem)
        self._xl, self._xu = self._runtime.modifier_bounds(self._seed, self._problem)
        self._aub, self._bub = self._runtime.modifier_linear_ub(self._seed, self._problem)
        self._aeq, self._beq = self._runtime.modifier_linear_eq(self._seed, self._problem)
        for key in ('xl', 'xu', 'aub', 'bub', 'aeq', 'beq'):
            _check_constraint_values(key, getattr(self, key), f'The `{key}` posed by the feature `{self._runtime.name}`')

        # The reference fact is never copied blindly (``__new__`` copied the
        # original problem's attributes): the stage either retains the record
        # unchanged or makes it unknown. Only the stage name and its option
        # names are read, so no callback is called for this.
        self._reference, self._reference_fallback_reason = _propagated_reference(
            self._problem.reference, [(self._runtime.name, self._runtime._options)])
        # Store the histories of the objective function values, nonlinear
        # constraints, and maximum constraint violations.
        initialize_recording_state(self)

        self._fun_init, self._maxcv_init = self._evaluate_truth(self._x0)

    def _evaluate_truth(self, x):
        """Evaluate scoring truth at solver coordinates, without recording an oracle call."""
        A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]
        # True means the quantized problem itself is the ground truth. False
        # (and all other features) keeps base truth. Never snap the returned
        # solver point or call self.fun here: bookkeeping must not consume its
        # budget, append a synthetic history entry, or update last-value caches.
        if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
            f = self._runtime.modifier_fun(A @ x + b, self._seed, self._problem, self.n_eval_fun)
            cv = self.maxcv(x)
        else:
            f = self._problem.fun(A @ x + b)
            cv = self._problem.maxcv(A @ x + b)
        return f, cv


    def __new__(cls, problem, feature, max_eval, seed=None):
        # Preprocess the problem.
        if not isinstance(problem, Problem):
            raise TypeError('The argument `problem` for featured problem must be an instance of the class Problem.')

        # Single dispatch boundary: a feature with at least two effective
        # stages is applied through lazy problem views and the recorder of
        # ``optiprofiler.composition``; everything else keeps this class.
        if cls is FeaturedProblem and isinstance(feature, Feature) and select_execution_strategy(feature) == STRATEGY_COMPOSED:
            from .composition import ComposedFeaturedProblem
            return object.__new__(ComposedFeaturedProblem)

        # Create a new instance of the class `FeaturedProblem` by copying the
        # attributes of the problem passed to the __init__ method.
        instance = super().__new__(cls)
        for k, v in problem.__dict__.items():
            instance.__dict__[k] = v
        return instance

    def __getstate__(self):
        """Keep ordinary instance and inherited slot state, as default pickle does."""
        # Use pickle's own slot-name collector: it includes every base class,
        # mangles private names and omits __dict__/__weakref__. This also works
        # on Python 3.8, before object.__getstate__ became public in Python 3.11.
        slots = {}
        for name in copyreg._slotnames(type(self)):
            try:
                slots[name] = getattr(self, name)
            except AttributeError:
                pass  # an uninitialized slot must stay uninitialized
        return (self.__dict__, slots) if slots else self.__dict__

    def __reduce__(self):
        """Serialize the built featured problem without re-running callbacks.

        The affine safeguard deliberately snapshots a user callback once per
        trial.  Reconstructing through ``FeaturedProblem.__init__`` during
        unpickling would call that callback again and could produce a different
        feasible set.  Persist the already validated runtime and histories
        instead.  This is a trusted-pickle compatibility path, just like the
        existing Feature and ProblemReference pickle paths.

        The state is the third item, not an argument of the reconstructor.
        ``pickle`` and ``copy`` register an object after its reconstructor
        returned and before its state is restored, so a reference back to this
        object from within its state (a callback that keeps the problem it
        serves) is restored as this object.  Among the arguments, which are
        restored before the object exists, such a reference made
        ``pickle.loads`` return an object without any state, silently, and
        ``copy.deepcopy`` a copy whose callback kept a second, half-built one.
        """
        if self.__dict__.get('_home') is not None:
            # A solver sends its functions to another process, or copies them. The copy has to refuse
            # every evaluation (see `recorded_run`), so it gets the mark only. The functions of the
            # problem would be useless there, and a process that cannot import them, such as those
            # of a custom library, would never answer the pool of the solver.
            return _restore_marked_problem, (type(self), self._home)
        return _restore_featured_problem, (type(self),), self.__getstate__()

    def __setstate__(self, state):
        """Restore state from current and legacy pickles without resampling."""
        slots = {}
        if isinstance(state, tuple) and len(state) == 2:
            state, slots = state
        if not isinstance(state, dict):
            raise TypeError('The featured-problem pickle does not contain an instance state dictionary.')
        if not isinstance(slots, dict):
            raise TypeError('The featured-problem pickle does not contain a slot state dictionary.')
        self.__dict__.update(state)
        for name, value in slots.items():
            object.__setattr__(self, name, value)

    @property
    def problem(self):
        """
        The original (unmodified) optimization problem.

        Returns
        -------
        `optiprofiler.opclasses.Problem`
            The problem given at construction.
        """
        return self._problem

    @property
    def feature(self):
        """
        The feature applied to the optimization problem.

        Returns
        -------
        `optiprofiler.opclasses.Feature`
            The feature given at construction.
        """
        return self._feature

    @property
    def max_eval(self):
        """
        Maximum number of function evaluations.

        Returns
        -------
        int
            Maximum number of function evaluations.
        """
        return self._max_eval

    @property
    def seed(self):
        """
        Seed for the random number generator.

        Returns
        -------
        int
            Seed for the random number generator.
        """
        return self._seed

    @property
    def fun_init(self):
        """
        Objective function value at the initial point.

        Returns
        -------
        float
            Objective function value at the initial point.
        """
        return self._fun_init
    
    @property
    def maxcv_init(self):
        """
        Maximum constraint violation at the initial point.

        Returns
        -------
        float
            Maximum constraint violation at the initial point.
        """
        return self._maxcv_init

    @property
    def n_eval_fun(self):
        """
        Number of objective function evaluations.

        Returns
        -------
        int
            Number of objective function evaluations.
        """
        return len(self._fun_hist)
    
    @property
    def n_eval_cub(self):
        """
        Number of nonlinear inequality constraint evaluations.

        Returns
        -------
        int
            Number of nonlinear inequality constraint evaluations.
        """
        return len(self._cub_hist)
    
    @property
    def n_eval_ceq(self):
        """
        Number of nonlinear equality constraint evaluations.

        Returns
        -------
        int
            Number of nonlinear equality constraint evaluations.
        """
        return len(self._ceq_hist)

    @property
    def fun_hist(self):
        """
        History of objective function values.

        Returns
        -------
        `numpy.ndarray`, shape (n_eval_fun,)
            History of objective function values.
        """
        return np.array(self._fun_hist)

    @property
    def cub_hist(self):
        """
        History of nonlinear inequality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (n_eval_cub, m_nonlinear_ub)
            History of nonlinear inequality constraints.
        """
        return np.array(self._cub_hist)

    @property
    def ceq_hist(self):
        """
        History of nonlinear equality constraints.

        Returns
        -------
        `numpy.ndarray`, shape (n_eval_ceq, m_nonlinear_eq)
            History of nonlinear equality constraints.
        """
        return np.array(self._ceq_hist)

    @property
    def maxcv_hist(self):
        """
        History of maximum constraint violations.

        Returns
        -------
        `numpy.ndarray`, shape (n_eval_fun,)
            History of maximum constraint violations.
        """
        return np.array(self._maxcv_hist)

    def _solver_point(self, x, method):
        """
        The point at which a solver asks for `fun`, `cub` or `ceq`, as a vector of floats.

        A point of another size failed in the product with the matrix of the change of variables
        ("matmul: Input operand 1 has a mismatch in its core dimension 0 ..."), which told the
        author of the solver nothing about the point. The messages are those of `Problem`.
        """
        x = _process_1d_array(x, f'The argument `x` for method `{method}` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `{method}` in problem must have size {self.n}.')
        return x

    @recorded_query
    def fun(self, x):
        """
        Evaluate the objective function.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the objective function.

        Returns
        -------
        float
            Value of the objective function at `x` if maximum number of evaluations has not been reached,
            otherwise returns the last evaluated objective function value.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape.
        StopIteration
            If the number of the objective function evaluations has reached two times the maximum function evaluations.
        """
        if not _begin_featured_query(self, 'fun'):
            # If the maximum number of evaluations has been reached, return
            # the last evaluated objective function value.
            return self._last_fun

        x = self._solver_point(x, 'fun')

        # Generate the affine transformation.
        A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified the objective function value according to the feature and return the
        # modified value.
        f, f_true = self._runtime.observe_fun(A @ x + b, self._seed, self._problem, self.n_eval_fun)
        self._last_fun = f

        # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
        # truth is f. Otherwise it is the value of the original objective function, which the
        # feature has computed already unless it evaluated the function at another point.
        if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
            f_true = f
        elif f_true is None:
            f_true = super().fun(A @ x + b)

        # We should not store the modified value because the performance of an optimization solver
        # should be measured using the original objective function.
        record_fun_and_maxcv(self, f_true, self.maxcv, x)

        return f

    @recorded_query
    def cub(self, x, record_hist=True):
        """
        Evaluate the nonlinear constraints ``cub(x) <= 0``.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the nonlinear inequality constraints.
        record_hist : bool, optional
            Whether to evaluate and record the reference (truth) value. False
            skips that evaluation and the history entry; the solver-visible
            value is still computed and the call still counts toward the
            limit of two times the maximum function evaluations.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_ub,)
            Values of the nonlinear inequality constraints at `x` if maximum number of evaluations has not been reached,
            otherwise returns the last evaluated nonlinear inequality constraints.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `cub` has an invalid shape.
        StopIteration
            If the number of the nonlinear inequality constraint evaluations has reached two times the maximum function evaluations.
        """
        if not _begin_featured_query(self, 'cub'):
            # If the maximum number of evaluations has been reached, return
            # the last evaluated nonlinear inequality constraints.
            return self._last_cub

        x = self._solver_point(x, 'cub')

        # Generate the affine transformation.
        A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified nonlinear inequality constraints and store the results.
        c, c_true = self._runtime.observe_cub(A @ x + b, self._seed, self._problem, len(self._cub_hist))
        self._last_cub = c

        # Record the history of the nonlinear inequality constraints only when `record_hist` is true.
        if record_hist:
            # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
            # truth is c. Otherwise, evaluate the nonlinear inequality constraints.
            if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
                c_true = c
            elif c_true is None:
                c_true = super().cub(A @ x + b)
            self._cub_hist.append(c_true)

        return c

    @recorded_query
    def ceq(self, x, record_hist=True):
        """
        Evaluate the nonlinear constraints ``ceq(x) == 0``.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the nonlinear equality constraints.
        record_hist : bool, optional
            Whether to evaluate and record the reference (truth) value. False
            skips that evaluation and the history entry; the solver-visible
            value is still computed and the call still counts toward the
            limit of two times the maximum function evaluations.

        Returns
        -------
        `numpy.ndarray`, shape (m_nonlinear_eq,)
            Values of the nonlinear equality constraints at `x` if maximum number of evaluations has not been reached,
            otherwise returns the last evaluated nonlinear equality constraints.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape or if the return value of
            the argument `ceq` has an invalid shape.
        StopIteration
            If the number of the nonlinear equality constraint evaluations has reached two times the maximum function evaluations.
        """
        if not _begin_featured_query(self, 'ceq'):
            # If the maximum number of evaluations has been reached, return
            # the last evaluated nonlinear equality constraints.
            return self._last_ceq

        x = self._solver_point(x, 'ceq')

        # Generate the affine transformation.
        A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified nonlinear equality constraints and store the results.
        c, c_true = self._runtime.observe_ceq(A @ x + b, self._seed, self._problem, len(self._ceq_hist))
        self._last_ceq = c

        # Record the history of the nonlinear equality constraints only when `record_hist` is true.
        if record_hist:
            # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
            # truth is c. Otherwise, evaluate the nonlinear equality constraints.
            if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
                c_true = c
            elif c_true is None:
                c_true = super().ceq(A @ x + b)
            self._ceq_hist.append(c_true)

        return c

    def _maxcv(self, x):
        """Detailed reference violation without consuming observed evaluations."""
        if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
            raise NotImplementedError('Detailed quantized reference violation is unsupported by the legacy recorder.')
        _, point = self._original_point(x, '_maxcv')
        return self._problem._maxcv(point)

    def maxcv(self, x):
        """
        Evaluate the maximum constraint violation.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the maximum constraint violation.

        Returns
        -------
        float
            Maximum constraint violation.

        Raises
        ------
        ValueError
            If the argument `x` has an invalid shape.
        """

        x = _process_1d_array(x, 'The argument `x` for method `maxcv` must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `maxcv` must have size {self.n}.')

        # If the Feature is ``quantized'' and the option ``ground_truth'' is set to true, we should
        # use the modified constraint violation.
        if self._runtime.name == 'quantized' and self._runtime.options[FeatureOption.GROUND_TRUTH]:
            if self.ptype == 'u':
                cv = 0.0
                return cv
            
            if np.any(np.isfinite(self.xl)):
                cv_bounds = np.max(self.xl - x, initial=0.0)
            else:
                cv_bounds = 0.0
            if np.any(np.isfinite(self.xu)):
                cv_bounds = np.max(x - self.xu, initial=cv_bounds)
            if self.ptype == 'b':
                cv = cv_bounds
                return cv
            
            if self.aub.size > 0:
                cv_linear = np.max(self.aub @ x - self.bub, initial=0.0)
            else:
                cv_linear = 0.0
            if self.aeq.size > 0:
                cv_linear = np.max(np.abs(self.aeq @ x - self.beq), initial=cv_linear)
            if self.ptype == 'l':
                cv = np.maximum(cv_bounds, cv_linear)
                return cv
            
            # Quantized modifiers are deterministic. Calling the public cub/ceq
            # oracle even with record_hist=False would still consume its real
            # evaluation budget and may reuse a cached last value after exhaustion.
            if self.m_nonlinear_ub > 0:
                cub = self._runtime.modifier_cub(x, self._seed, self._problem, self.n_eval_cub)
                cv_nonlinear = np.max(cub, initial=0.0)
            else:
                cv_nonlinear = 0.0
            if self.m_nonlinear_eq > 0:
                ceq = self._runtime.modifier_ceq(x, self._seed, self._problem, self.n_eval_ceq)
                cv_nonlinear = np.max(np.abs(ceq), initial=cv_nonlinear)
            cv = np.max([cv_bounds, cv_linear, cv_nonlinear])
            return cv
        else:
            # Generate the affine transformation.
            A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]
            return self._problem.maxcv(A @ x + b)
        
    # Derivatives. They are those of the ORIGINAL callbacks in the variables
    # the solver works in: with x = A @ y + b, grad is A.T @ grad(x), hess is
    # A.T @ hess(x) @ A, jcub and jceq are J(x) @ A, hcub and hceq are
    # A.T @ H_i(x) @ A. A feature that only changes values (noise, truncation,
    # NaN, a mesh, custom mod_fun/mod_cub/mod_ceq) does not change them: they
    # are never derivatives of the observed values. They cost no evaluation
    # and record no history, an absent derivative stays absent (empty), and a
    # composition provides none (`ComposedFeaturedProblem`).

    def _original_point(self, x, method):
        x = _process_1d_array(x, f'The argument `x` for method `{method}` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `{method}` in problem must have size {self.n}.')
        A, b = self._runtime.modifier_affine(self._seed, self._problem)[:2]
        return A, A @ x + b

    def grad(self, x):
        if not self._runtime.changes_variables:
            return super().grad(x)
        A, point = self._original_point(x, 'grad')
        g = self._problem.grad(point)
        return A.T @ g if g.size else g

    def hess(self, x):
        if not self._runtime.changes_variables:
            return super().hess(x)
        A, point = self._original_point(x, 'hess')
        h = self._problem.hess(point)
        return A.T @ h @ A if h.size else h

    def jcub(self, x):
        if not self._runtime.changes_variables:
            return super().jcub(x)
        A, point = self._original_point(x, 'jcub')
        j = self._problem.jcub(point)
        return j @ A if j.size else j

    def jceq(self, x):
        if not self._runtime.changes_variables:
            return super().jceq(x)
        A, point = self._original_point(x, 'jceq')
        j = self._problem.jceq(point)
        return j @ A if j.size else j

    def hcub(self, x):
        if not self._runtime.changes_variables:
            return super().hcub(x)
        A, point = self._original_point(x, 'hcub')
        return [A.T @ h @ A if h.size else h for h in self._problem.hcub(point)]

    def hceq(self, x):
        if not self._runtime.changes_variables:
            return super().hceq(x)
        A, point = self._original_point(x, 'hceq')
        return [A.T @ h @ A if h.size else h for h in self._problem.hceq(point)]

def _validate_max_eval(max_eval):
    """Validate the evaluation budget of a featured problem and return it as an ``int``."""
    max_eval = normalize_integer(max_eval)
    if not isinstance(max_eval, int):
        raise TypeError('The argument `max_eval` for featured problem must be an integer.')
    if max_eval < 1:
        raise ValueError('The argument `max_eval` for featured problem must be positive.')
    return max_eval


def _validate_seed(seed):
    """Validate the seed of a featured problem (``None`` is allowed) and return it as an ``int``."""
    if seed is not None:
        seed = normalize_integer(seed)
        if not isinstance(seed, int):
            raise TypeError('The argument seed must be an integer.')
        if seed < 0:
            raise ValueError('The argument seed must be nonnegative.')
    return seed


# What an entry of the static constraint data may be: the sentinel that means
# "no constraint" (None if there is none) besides a finite number, and the rule
# reported otherwise. Everything else has no meaning as a constraint and used to
# be measured as if it had one: `xl = NaN` compares false and read as no bound,
# `xl = +inf` as a bound that holds at every point, and a coefficient of `-inf`
# satisfies its row at every positive point. Violations of finite data, such as
# `xl > xu`, are measured and are not refused here.
_CONSTRAINT_VALUES = {
    'xl': (-np.inf, 'a lower bound must be finite, or -inf for no bound'),
    'xu': (np.inf, 'an upper bound must be finite, or +inf for no bound'),
    'aub': (None, 'a coefficient must be finite'),
    'bub': (np.inf, 'a right-hand side must be finite, or +inf for no constraint'),
    'aeq': (None, 'a coefficient must be finite'),
    'beq': (None, 'an equality right-hand side must be finite'),
}


def _check_constraint_values(key, value, prefix):
    """Raise ``ValueError`` if ``value`` holds an entry with no meaning as the constraint data ``key``."""
    if value is None:
        return
    value = np.asarray(value, dtype=float)
    sentinel, rule = _CONSTRAINT_VALUES[key]
    valid = np.isfinite(value)
    if sentinel is not None:
        valid = valid | (value == sentinel)
    if not np.all(valid):
        raise ValueError(f'{prefix} has the invalid entry {value[~valid][0]}: {rule}.')


def _check_problem_constraints(problem):
    """
    Refuse a problem that a file written before these checks left with malformed
    data. A feature must not get to hide them: a rotation poses only finite
    bounds, so ``xl = inf`` would disappear from the problem it hands on.
    """
    for key in _CONSTRAINT_VALUES:
        _check_constraint_values(key, getattr(problem, key), f'The `{key}` of the problem')


def _process_1d_array(x, message):
    """
    Preprocess a one-dimensional array.

    Parameters
    ----------
    x : array_like
        Array to preprocess.
    message : str
        Error message to raise if the array is invalid.

    Returns
    -------
    `numpy.ndarray`
        Preprocessed array.

    Raises
    ------
    ValueError
        If the array is invalid.
    """
    if x is None:
        return np.empty(0)
    elif isinstance(x, np.ndarray) and x.size == 0:
        return x
    # astype(float) otherwise drops imaginary components with only a warning.
    # Reject them before conversion: changing a point, bound, or constraint
    # to its real part would silently define a different optimization problem.
    if np.iscomplexobj(x):
        raise ValueError(message + ' Values must be real.')
    x = np.atleast_1d(np.squeeze(x)).astype(float)
    if x.ndim != 1:
        raise ValueError(message)
    return x

def _process_2d_array(x, message):
    """
    Preprocess a two-dimensional array.

    Parameters
    ----------
    x : array_like
        Array to preprocess.
    message : str
        Error message to raise if the array is invalid.

    Returns
    -------
    `numpy.ndarray`
        Preprocessed array.

    Raises
    ------
    ValueError
        If the array is invalid.
    """
    if x is None:
        return np.empty(0)
    elif isinstance(x, np.ndarray) and x.size == 0:
        return x
    # Same real-valued contract as vector inputs, including derivatives and
    # linear-constraint matrices; never discard an imaginary component.
    if np.iscomplexobj(x):
        raise ValueError(message + ' Values must be real.')
    x = np.atleast_2d(x).astype(float)
    if x.ndim != 2:
        raise ValueError(message)
    return x


def _begin_featured_query(owner, channel):
    """Apply the shared observed-query budget before either recorder executes."""
    real_count = '_real_n_eval_' + channel
    if getattr(owner, real_count) >= 2 * owner._max_eval:
        label = {'fun': 'objective function',
                 'cub': 'nonlinear inequality constraint',
                 'ceq': 'nonlinear equality constraint'}[channel]
        # `benchmark` reports a run that ends this way apart from the failures of a solver.
        owner._evaluation_limit_reached = True
        message = (f'The number of the {label} evaluations has reached '
                   f'{2 * owner._max_eval} (two times the maximum function evaluations).')
        # Python takes a StopIteration raised inside `map` for the end of the points: a solver that
        # evaluates `list(map(fun, points))` gets a shorter list, goes on, and would never stop.
        refused = owner.__dict__.setdefault('_refused_channels', [])
        if channel in refused:
            raise RuntimeError(message)
        refused.append(channel)
        raise StopIteration(message)
    setattr(owner, real_count, getattr(owner, real_count) + 1)
    return getattr(owner, 'n_eval_' + channel) < owner._max_eval
