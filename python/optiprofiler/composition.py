"""
Ordered composition of features as lightweight problem views.

A composed feature is written as ``feature_name='a+b+c'``. Stage ``a`` is
applied to the original problem first, then ``b``, then ``c``, so the problem
handed to a solver is ``c(b(a(P)))``. Each stage is a lazy *view* of its
predecessor: it exposes the structure of a problem (initial point, bounds,
linear and nonlinear constraints) together with two evaluation channels.

- The *observed* channel is what a solver sees. A query made to the final
  view descends outer-to-inner: an outer value transform first asks its
  predecessor for the value it needs and then modifies it; a point map such
  as ``quantized`` first moves the point and then queries its predecessor
  once at the moved point. No stage evaluates the original problem itself,
  and each stage reads its predecessor exactly as its operation requires, so
  a chain performs no unused or exponentially repeated reads. There is no
  universal count of original reads per query: ``custom`` probes, the
  ``unrelaxable_constraints`` gate's constraint queries, and the recorder's
  reference reads for the initial point, the histories and the final scoring
  add reads legitimately.
- The *reference* channel is the scoring truth. Value transforms (``noisy``,
  ``truncated``, ``random_nan``, ``nonquantifiable_constraints``) leave the
  inherited reference untouched; coordinate transforms transport it; and
  ``quantized`` with ``ground_truth=True`` snaps the inherited reference
  queries as well. Reference reads never advance any random stream.

The *reference channel* above is the scoring truth of the run and must not be
confused with the problem's *reference fact* (``Problem.reference``), which is
author/provider metadata. Every view carries that fact forward only if its
stage retains it (:func:`optiprofiler.feature_definitions.retains_reference`);
otherwise the view, and everything after it, reports it as unknown. The fact
is retained unchanged or dropped. Its optional x_ref always stays in the
original problem's coordinates; scoring never needs to transport that metadata.

Exactly one recorder, :class:`ComposedFeaturedProblem`, owns the evaluation
budget, the histories, the cached last values and the termination rule. The
views own no accounting at all. A feature name whose effective pipeline has
at most one stage (``plain`` tokens are removed) does not use this module:
it runs through the established single-feature path of
:class:`optiprofiler.opclasses.FeaturedProblem`, including its seeds, its
callback pattern and its stamp.

Random streams (policy ``seedsequence-v2``). Every channel of every stage
of a composition receives its own 32-bit seed: the first word of
``SeedSequence(run_seed, spawn_key=(code, occurrence, tag)).generate_state(1)``
where ``code`` is the stage's frozen numeric code (:data:`STAGE_CODES`),
``occurrence`` its index among stages of the same name, and ``tag`` the
frozen channel tag (:data:`CHANNEL_TAGS`: ``fun`` 0, ``cub`` 1, ``ceq`` 2,
``construction`` 3). A run seed of ``None`` counts as 0. Inserting or
removing ``plain`` therefore does not change the derivation identity of any
other stage, repeated stages have distinct identities, and the objective and
constraint channels of one stage have distinct identities even when they see
equal values at equal points with equal counters: the distinct identities
remove the structural alias that omitting the channel tag would cause. The
identity is reduced to a 32-bit seed, so generator outputs can still
coincide by chance. The ``construction`` channel seeds draws made
when the problem is built (initial point perturbations, permutations,
rotations and custom structure callbacks). Within a stage, the served-query
counter of each channel plays the role that the outer history length plays
for a single feature: it advances on every observed query the stage serves,
including probes made by a later ``custom`` or ``unrelaxable_constraints``
stage, and it is separate from the solver budget kept by the recorder.
Reference reads never advance any counter. None of this is a statistical
independence proof of the generator. Single and effective-single features
keep the legacy run-seed streams.
"""

import copy

import numpy as np
from .recording import initialize_recording_state, record_fun_and_maxcv, recorded_query

from .experiment import STRATEGY_COMPOSED
# Keep the established module-level names for seed-policy readers.
from .feature_definitions import STAGE_CODES as STAGE_CODES
from .feature_definitions import SEED_POLICY_COMPOSED as SEED_POLICY  # noqa: F401 (compatibility export)
from .opclasses import (Feature, FeatureOption, FeaturedProblem, Problem, _StageRuntime,
                        _begin_featured_query, _check_constraint_values, _check_problem_constraints,
                        _process_1d_array, _propagated_reference,
                        _validate_max_eval, _validate_seed)
from .utils import get_logger, shorten_log_message

# Frozen channel tags of the seed derivation. Never renumber.
CHANNEL_TAGS = {'fun': 0, 'cub': 1, 'ceq': 2, 'construction': 3}

# Observed-query channels; construction has a seed but no served-query counter.
CHANNELS = ('fun', 'cub', 'ceq')

_DERIVATIVE_MESSAGE = ('Derivatives of a composed feature are not provided: the composed problem '
                       'is not the original problem and its derivatives are not those of the '
                       'original callbacks.')


def stage_seed(run_seed, stage, channel):
    """
    Derive the 32-bit seed of one channel of a stage (policy ``seedsequence-v2``).

    The spawn key is ``(stage code, occurrence, channel tag)``; a run seed of
    ``None`` counts as 0. The result is the first unsigned 32-bit word of the
    sequence state.
    """
    entropy = 0 if run_seed is None else int(run_seed)
    sequence = np.random.SeedSequence(entropy, spawn_key=(stage.code, stage.occurrence, CHANNEL_TAGS[channel]))
    return int(sequence.generate_state(1, dtype=np.uint32)[0])


class StageContext:
    """Private per-run context of one stage: its channel seeds and served-query counters."""

    __slots__ = ('seeds', 'served')

    def __init__(self, seeds):
        self.seeds = dict(seeds)
        self.served = {channel: 0 for channel in CHANNELS}

    def seed_for(self, channel):
        return self.seeds[channel]

    def next_index(self, channel):
        index = self.served[channel]
        self.served[channel] = index + 1
        return index


def _structural_violation(view, x):
    """Bound and linear violations of ``view``'s own structure at ``x`` (legacy formulas)."""
    xl, xu = view.xl, view.xu
    cv_bounds = 0.0
    if np.any(np.isfinite(xl)):
        cv_bounds = np.max(xl - x, initial=0.0)
    if np.any(np.isfinite(xu)):
        cv_bounds = np.max(x - xu, initial=cv_bounds)
    aub, bub, aeq, beq = view.aub, view.bub, view.aeq, view.beq
    cv_linear = 0.0
    if aub.size > 0:
        cv_linear = np.max(aub @ x - bub, initial=0.0)
    if aeq.size > 0:
        cv_linear = np.max(np.abs(aeq @ x - beq), initial=cv_linear)
    return cv_bounds, cv_linear


def _nonlinear_violation(cub, ceq, m_ub, m_eq, x):
    """Nonlinear violation from the given constraint evaluators (legacy formulas)."""
    cv_nonlinear = 0.0
    if m_ub > 0:
        cv_nonlinear = np.max(cub(x), initial=0.0)
    if m_eq > 0:
        cv_nonlinear = np.max(np.abs(ceq(x)), initial=cv_nonlinear)
    return cv_nonlinear


def _point_of(view, x, method):
    """``Problem``'s input contract for a view method: a one-dimensional float array of size ``view.n``."""
    x = _process_1d_array(x, f'The argument `x` for method `{method}` in problem must be a one-dimensional array.')
    if x.size != view.n:
        raise ValueError(f'The argument `x` for method `{method}` in problem must have size {view.n}.')
    return x


class ProblemView(Problem):
    """
    Lazy view of a predecessor problem.

    The base view is the identity: structure and both channels are delegated
    to the predecessor. Subclasses override only what their stage changes.
    ``Problem.__init__`` is deliberately not called: it probes the nonlinear
    constraints at ``x0``, which would be a hidden query. The Problem-facing
    methods ``fun``, ``cub``, ``ceq`` and ``maxcv`` expose the observed
    channel, which is what a custom callback handed this view should see.
    """

    def __init__(self, predecessor, stage=None, context=None, runtime=None):
        self._predecessor = predecessor
        self._stage = stage
        self._runtime = runtime
        self._context = context
        self._name = predecessor._name
        self._x0 = predecessor.x0
        self._xl = predecessor.xl
        self._xu = predecessor.xu
        self._aub = predecessor.aub
        self._bub = predecessor.bub
        self._aeq = predecessor.aeq
        self._beq = predecessor.beq
        self._m_nonlinear_ub = predecessor.m_nonlinear_ub
        self._m_nonlinear_eq = predecessor.m_nonlinear_eq
        self._fun = self._cub = self._ceq = None
        self._grad = self._hess = self._jcub = self._jceq = self._hcub = self._hceq = None
        # Reference fact of the problem: inherited only if this stage retains
        # it, otherwise unknown from here on. Once a predecessor reports
        # unknown no later stage can restore it, so a composition is safe
        # exactly when every stage is. Only the stage name and its option
        # names are read; no callback runs for this.
        self._reference = None
        self._reference_fallback_reason = getattr(predecessor, '_reference_fallback_reason', None)
        if stage is None:
            self._reference = predecessor.reference
        else:
            self._reference, self._reference_fallback_reason = _propagated_reference(
                predecessor.reference, [(stage.name, stage.options)], self._reference_fallback_reason)

    # Problem-facing API: the observed channel. Input is normalized exactly
    # as ``Problem.fun`` does (a list is a legal point for a Problem), so a
    # custom callback probing its predecessor never hands a list to a stage.
    def fun(self, x):
        return self.observed_fun(_point_of(self, x, 'fun'))

    def cub(self, x):
        return self.observed_cub(_point_of(self, x, 'cub'))

    def ceq(self, x):
        return self.observed_ceq(_point_of(self, x, 'ceq'))

    def maxcv(self, x):
        return self.observed_maxcv_detailed(_point_of(self, x, 'maxcv'))[0]

    def _maxcv(self, x):
        return self.observed_maxcv_detailed(x)

    def _no_derivatives(self, x):
        raise NotImplementedError(_DERIVATIVE_MESSAGE)

    grad = hess = jcub = jceq = hcub = hceq = _no_derivatives

    # Observed channel (identity by default).
    def observed_fun(self, x):
        return self._predecessor.observed_fun(x)

    def observed_cub(self, x):
        return self._predecessor.observed_cub(x)

    def observed_ceq(self, x):
        return self._predecessor.observed_ceq(x)

    def observed_violation_structural(self, x):
        return _structural_violation(self, x)

    def observed_violation_nonlinear(self, x):
        return _nonlinear_violation(self.observed_cub, self.observed_ceq, self.m_nonlinear_ub, self.m_nonlinear_eq, x)

    def observed_maxcv_detailed(self, x):
        cv_bounds, cv_linear = self.observed_violation_structural(x)
        cv_nonlinear = self.observed_violation_nonlinear(x)
        return np.max([cv_bounds, cv_linear, cv_nonlinear]), cv_bounds, cv_linear, cv_nonlinear

    # Reference channel (inherited by default).
    def reference_fun(self, x):
        return self._predecessor.reference_fun(x)

    def reference_cub(self, x):
        return self._predecessor.reference_cub(x)

    def reference_ceq(self, x):
        return self._predecessor.reference_ceq(x)

    def reference_violation_structural(self, x):
        return self._predecessor.reference_violation_structural(x)

    def reference_violation_nonlinear(self, x):
        return self._predecessor.reference_violation_nonlinear(x)

    def reference_maxcv_detailed(self, x):
        cv_bounds, cv_linear = self.reference_violation_structural(x)
        cv_nonlinear = self.reference_violation_nonlinear(x)
        return np.max([cv_bounds, cv_linear, cv_nonlinear]), cv_bounds, cv_linear, cv_nonlinear

    def reference_maxcv(self, x):
        return self.reference_maxcv_detailed(x)[0]


class RootView(ProblemView):
    """
    The original problem seen as a view: both channels are its own callbacks.

    One query of the solver reads both channels, nearly always at the same
    original point. The first value that the observed channel reads in a query
    is kept until ``end_query``, and the reference channel takes it instead of
    calling the function a second time. A mesh that observes another point is
    recognized by the point itself.
    """

    def __init__(self, problem):
        self._problem = problem
        self._read = {}
        self._predecessor = None
        self._stage = None
        self._runtime = None
        self._context = None
        self._name = problem._name
        self._x0 = problem.x0
        self._xl = problem.xl
        self._xu = problem.xu
        self._aub = problem.aub
        self._bub = problem.bub
        self._aeq = problem.aeq
        self._beq = problem.beq
        self._m_nonlinear_ub = problem.m_nonlinear_ub
        self._m_nonlinear_eq = problem.m_nonlinear_eq
        self._fun = self._cub = self._ceq = None
        self._grad = self._hess = self._jcub = self._jceq = self._hcub = self._hceq = None
        self._reference = problem.reference
        self._reference_fallback_reason = getattr(problem, '_reference_fallback_reason', None)

    def _observed(self, channel, x):
        value = getattr(self._problem, channel)(x)
        # A copy: the value features change the vectors that they receive in place.
        self._read.setdefault(channel, (np.array(x), np.array(value) if channel != 'fun' else value))
        return value

    def _referenced(self, channel, x):
        point, value = self._read.get(channel, (None, None))
        return value if point is not None and np.array_equal(point, x) else getattr(self._problem, channel)(x)

    def end_query(self):
        """Forget the values read: the next query evaluates the functions again."""
        self._read.clear()

    def observed_fun(self, x):
        return self._observed('fun', x)

    def observed_cub(self, x):
        return self._observed('cub', x)

    def observed_ceq(self, x):
        return self._observed('ceq', x)

    def reference_fun(self, x):
        return self._referenced('fun', x)

    def reference_cub(self, x):
        return self._referenced('cub', x)

    def reference_ceq(self, x):
        return self._referenced('ceq', x)

    def reference_violation_structural(self, x):
        return _structural_violation(self, x)

    def reference_violation_nonlinear(self, x):
        return _nonlinear_violation(self._problem.cub, self._problem.ceq, self.m_nonlinear_ub, self.m_nonlinear_eq, x)


class NoisyView(ProblemView):
    """Additive/relative/mixed noise on the observed values; reference inherited."""

    def observed_fun(self, x):
        f = self._predecessor.observed_fun(x)
        index = self._context.next_index('fun')
        noise = self._runtime._compute_noise(x, self._context.seed_for('fun'), index, f)
        return self._runtime._apply_noise(f, noise)

    def _observed_vector(self, channel, values, x):
        index = self._context.next_index(channel)
        if values.size == 0:
            return values
        noise = self._runtime._compute_noise(x, self._context.seed_for(channel), index, values, values.size)
        return self._runtime._apply_noise(values, noise)

    def observed_cub(self, x):
        return self._observed_vector('cub', self._predecessor.observed_cub(x), x)

    def observed_ceq(self, x):
        return self._observed_vector('ceq', self._predecessor.observed_ceq(x), x)


class TruncatedView(ProblemView):
    """Rounding of the observed values to significant digits; reference inherited."""

    def observed_fun(self, x):
        f = self._predecessor.observed_fun(x)
        index = self._context.next_index('fun')
        return self._runtime._truncate_scalar(f, x, self._context.seed_for('fun'), index)

    def _observed_vector(self, channel, values, x):
        index = self._context.next_index(channel)
        if values.size == 0:
            return values
        return self._runtime._truncate_vector(np.array(values, dtype=float), x, self._context.seed_for(channel), index)

    def observed_cub(self, x):
        return self._observed_vector('cub', self._predecessor.observed_cub(x), x)

    def observed_ceq(self, x):
        return self._observed_vector('ceq', self._predecessor.observed_ceq(x), x)


class RandomNanView(ProblemView):
    """Observed values replaced by NaN at the configured rate; reference inherited."""

    def observed_fun(self, x):
        f = self._predecessor.observed_fun(x)
        index = self._context.next_index('fun')
        return self._runtime._random_nan_scalar(f, x, self._context.seed_for('fun'), index)

    def _observed_vector(self, channel, values, x):
        index = self._context.next_index(channel)
        if values.size == 0:
            return values
        return self._runtime._random_nan_vector(np.array(values, dtype=float), x, self._context.seed_for(channel), index)

    def observed_cub(self, x):
        return self._observed_vector('cub', self._predecessor.observed_cub(x), x)

    def observed_ceq(self, x):
        return self._observed_vector('ceq', self._predecessor.observed_ceq(x), x)


class NonquantifiableView(ProblemView):
    """Observed nonlinear constraints reduced to violated/satisfied flags; reference inherited."""

    def observed_cub(self, x):
        values = self._predecessor.observed_cub(x)
        self._context.next_index('cub')
        if values.size == 0:
            return values
        return self._runtime._nonquantifiable_cub(np.array(values, dtype=float))

    def observed_ceq(self, x):
        values = self._predecessor.observed_ceq(x)
        self._context.next_index('ceq')
        if values.size == 0:
            return values
        return self._runtime._nonquantifiable_ceq(np.array(values, dtype=float))


class PerturbedX0View(ProblemView):
    """A perturbed initial point; objective, constraints and reference are inherited."""

    def __init__(self, predecessor, stage, context, runtime):
        super().__init__(predecessor, stage, context, runtime)
        self._x0 = self._runtime.modifier_x0(context.seed_for('construction'), predecessor)


class AffineView(ProblemView):
    """
    A change of variables ``x_predecessor = A @ x + b`` (``permuted`` and
    ``linearly_transformed``).

    Both channels are evaluated at the mapped point, and the structure is
    transported with the feature's own modifiers: the initial point is pulled
    back through the inverse and verified to be mapped back to the original
    one (solved from ``A`` otherwise), finite bounds become linear constraints unless
    ``A`` is exactly diagonal and ``diag(inv)`` its reciprocal to roundoff (one
    decision, read by the bounds and by the linear constraints alike, so that
    a bound is never dropped), and linear constraints are composed with ``A``.
    The stage runtime produces the transformation once and every modifier
    reads that one, so that a ``mod_affine`` with a state cannot give the
    structure two maps and the evaluations a third.
    The observed structure is the transported one, which is what a solver
    is handed; the reference violation is measured by the predecessor at the
    mapped point, so scoring stays in the predecessor's coordinates.
    """

    def __init__(self, predecessor, stage, context, runtime):
        super().__init__(predecessor, stage, context, runtime)
        feature, seed = self._runtime, context.seed_for('construction')
        self._A, self._b, self._inv = feature.modifier_affine(seed, predecessor)
        self._x0 = feature.modifier_x0(seed, predecessor)
        self._xl, self._xu = feature.modifier_bounds(seed, predecessor)
        self._aub, self._bub = feature.modifier_linear_ub(seed, predecessor)
        self._aeq, self._beq = feature.modifier_linear_eq(seed, predecessor)

    def _map(self, x):
        return self._A @ x + self._b

    def observed_fun(self, x):
        return self._predecessor.observed_fun(self._map(x))

    def observed_cub(self, x):
        return self._predecessor.observed_cub(self._map(x))

    def observed_ceq(self, x):
        return self._predecessor.observed_ceq(self._map(x))

    def reference_fun(self, x):
        return self._predecessor.reference_fun(self._map(x))

    def reference_cub(self, x):
        return self._predecessor.reference_cub(self._map(x))

    def reference_ceq(self, x):
        return self._predecessor.reference_ceq(self._map(x))

    def reference_violation_structural(self, x):
        return self._predecessor.reference_violation_structural(self._map(x))

    def reference_violation_nonlinear(self, x):
        return self._predecessor.reference_violation_nonlinear(self._map(x))


class QuantizedView(ProblemView):
    """
    Evaluation on a mesh: every observed query is served by the predecessor
    at the snapped point, once per channel. With ``ground_truth=False`` the
    inherited reference is unchanged; with ``ground_truth=True`` the
    reference objective and nonlinear constraints are also read at the
    snapped point. Bound and linear violations are always measured at the
    unsnapped point, and the solver's coordinates are never snapped.
    """

    def __init__(self, predecessor, stage, context, runtime):
        super().__init__(predecessor, stage, context, runtime)
        self._ground_truth = bool(self._runtime.options[FeatureOption.GROUND_TRUTH])

    def _snap(self, x):
        return self._runtime._quantize_point(x)

    def _reference_point(self, x):
        return self._snap(x) if self._ground_truth else x

    def observed_fun(self, x):
        return self._predecessor.observed_fun(self._snap(x))

    def observed_cub(self, x):
        return self._predecessor.observed_cub(self._snap(x))

    def observed_ceq(self, x):
        return self._predecessor.observed_ceq(self._snap(x))

    def reference_fun(self, x):
        return self._predecessor.reference_fun(self._reference_point(x))

    def reference_cub(self, x):
        return self._predecessor.reference_cub(self._reference_point(x))

    def reference_ceq(self, x):
        return self._predecessor.reference_ceq(self._reference_point(x))

    def reference_violation_nonlinear(self, x):
        return self._predecessor.reference_violation_nonlinear(self._reference_point(x))


class UnrelaxableView(ProblemView):
    """
    The objective becomes infinite where the immediate predecessor's observed
    constraints of an enabled category are violated. Categories refer to the
    predecessor's own representation: after a rotation, former bounds are
    linear constraints. Violations containing NaN compare as not violated,
    exactly as in the single-feature implementation. Constraint samples drawn
    by the gate are genuine observed queries of the predecessor; they never
    touch the recorder's constraint budget or histories.
    """

    def observed_fun(self, x):
        f = self._predecessor.observed_fun(x)
        options = self._runtime.options
        cv_bounds, cv_linear = self._predecessor.observed_violation_structural(x)
        if options[FeatureOption.UNRELAXABLE_BOUNDS] and cv_bounds > 0.0:
            return np.inf
        elif options[FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS] and cv_linear > 0.0:
            return np.inf
        elif options[FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS] \
                and self._predecessor.observed_violation_nonlinear(x) > 0.0:
            return np.inf
        return f


def _stage_label(stage):
    return f"stage {stage.position + 1} '{stage.name}' (occurrence {stage.occurrence + 1})"


def _custom_scalar(value, stage, key):
    """
    ``Problem.fun`` scalar policy for a custom objective output: a real
    scalar or a one-element real array converts to ``float``; anything else,
    including complex values, is logged and recorded as NaN.
    """
    try:
        if isinstance(value, np.ndarray):
            if value.size != 1:
                raise TypeError(f'an array of shape {value.shape} is not a scalar')
            value = value.reshape(-1)[0]
        if isinstance(value, (str, bytes)) or np.iscomplexobj(value):
            raise TypeError(f'{type(value).__name__} is not a real scalar')
        return float(value)
    except Exception as exc:
        get_logger(__name__).warning(
            f'The callback `{key}` of {_stage_label(stage)} returned a value that is not a real scalar '
            f'({shorten_log_message(exc)}); the observed objective value is recorded as NaN.')
        return np.nan


def _has_complex(array):
    """Whether an array holds complex values, including numpy complex scalars inside an object array."""
    if np.iscomplexobj(array):
        return True
    if array.dtype == object:
        return any(np.iscomplexobj(item) for item in array.ravel())
    return False


def _custom_vector(value, size, stage, key, what='an array'):
    """A custom callback output as a fresh real one-dimensional float array of the required size."""
    prefix = f'The callback `{key}` of {_stage_label(stage)} returned'
    requirement = f'a real one-dimensional array of size {size} is required'
    try:
        array = np.empty(0) if value is None else np.asarray(value)
    except Exception as exc:
        raise ValueError(f'{prefix} {what} that is not array-like; {requirement}.') from exc
    if _has_complex(array):
        raise ValueError(f'{prefix} complex values; {requirement}.')
    try:
        array = np.array(array, dtype=float)
    except (TypeError, ValueError, OverflowError) as exc:  # OverflowError: an integer beyond the range of a float
        raise ValueError(f'{prefix} values that cannot be converted to real numbers; {requirement}.') from exc
    array = np.atleast_1d(np.squeeze(array))
    if array.ndim != 1:
        raise ValueError(f'{prefix} {what} of shape {tuple(np.shape(value))}; {requirement}.')
    if array.size != size:
        raise ValueError(f'{prefix} {what} of size {array.size}; {requirement}.')
    return array


def _custom_matrix(value, shape, stage, key, what='a matrix'):
    """A custom callback output as a fresh real two-dimensional float array of the required shape."""
    prefix = f'The callback `{key}` of {_stage_label(stage)} returned'
    requirement = f'a real matrix of shape {shape} is required'
    try:
        array = np.asarray(value)
    except Exception as exc:
        raise ValueError(f'{prefix} {what} that is not array-like; {requirement}.') from exc
    if _has_complex(array):
        raise ValueError(f'{prefix} complex values; {requirement}.')
    try:
        array = np.atleast_2d(np.array(array, dtype=float))
    except (TypeError, ValueError, OverflowError) as exc:  # OverflowError: an integer beyond the range of a float
        raise ValueError(f'{prefix} values that cannot be converted to real numbers; {requirement}.') from exc
    if array.shape != tuple(shape):
        raise ValueError(f'{prefix} {what} of shape {array.shape}; {requirement}.')
    return array


def _checked_output(name, value, stage, key):
    """Refuse a callback's static constraint data whose values have no meaning as constraints."""
    _check_constraint_values(name, value, f'The `{name}` returned by the callback `{key}` of {_stage_label(stage)}')


def _normalized_custom_feature(feature, predecessor, stage):
    """
    A copy of a custom child feature whose user callbacks are wrapped so that
    every output crosses the composition boundary as validated numeric data.
    The legacy modifiers then run unchanged on this copy; the original child
    feature (and its provenance) is untouched. The wrappers are small
    picklable callables, so a composed problem with top-level callbacks can
    still be pickled.
    """
    n = predecessor.n
    options = dict(feature._options)
    wrappers = {
        FeatureOption.MOD_FUN: lambda user: _ScalarCallback(user, stage),
        FeatureOption.MOD_CUB: lambda user: _VectorCallback(user, predecessor.m_nonlinear_ub, stage, 'mod_cub'),
        FeatureOption.MOD_CEQ: lambda user: _VectorCallback(user, predecessor.m_nonlinear_eq, stage, 'mod_ceq'),
        FeatureOption.MOD_X0: lambda user: _InitialPointCallback(user, n, stage),
        FeatureOption.MOD_BOUNDS: lambda user: _BoundsCallback(user, n, stage),
        FeatureOption.MOD_LINEAR_UB: lambda user: _LinearCallback(user, n, stage, 'mod_linear_ub'),
        FeatureOption.MOD_LINEAR_EQ: lambda user: _LinearCallback(user, n, stage, 'mod_linear_eq'),
        FeatureOption.MOD_AFFINE: lambda user: _AffineCallback(user, n, stage),
    }
    for key, wrap in wrappers.items():
        if key in options:
            options[key.value] = wrap(options[key])
    normalized = copy.copy(feature)
    normalized._options = options
    return normalized


def _pair(result, stage, key):
    """Fixed-arity unpacking of a callback result, exactly as the legacy modifiers unpack it."""
    try:
        first, second = result
    except (TypeError, ValueError) as exc:
        raise ValueError(f'The callback `{key}` of {_stage_label(stage)} must return a pair of arrays.') from exc
    return first, second


def _triple(result, stage, key, what):
    try:
        first, second, third = result
    except (TypeError, ValueError) as exc:
        raise ValueError(f'The callback `{key}` of {_stage_label(stage)} must return {what}.') from exc
    return first, second, third


class _ScalarCallback:
    """``mod_fun`` wrapper applying the scalar policy."""

    def __init__(self, user, stage):
        self.user, self.stage = user, stage

    def __call__(self, x, rng, problem):
        return _custom_scalar(self.user(x, rng, problem), self.stage, 'mod_fun')


class _VectorCallback:
    """``mod_cub``/``mod_ceq`` wrapper requiring the predecessor's channel size."""

    def __init__(self, user, size, stage, key):
        self.user, self.size, self.stage, self.key = user, size, stage, key

    def __call__(self, x, rng, problem):
        return _custom_vector(self.user(x, rng, problem), self.size, self.stage, self.key)


class _InitialPointCallback:

    def __init__(self, user, n, stage):
        self.user, self.n, self.stage = user, n, stage

    def __call__(self, rng, problem):
        return _custom_vector(self.user(rng, problem), self.n, self.stage, 'mod_x0', 'an initial point')


class _BoundsCallback:

    def __init__(self, user, n, stage):
        self.user, self.n, self.stage = user, n, stage

    def __call__(self, rng, problem):
        xl, xu = _pair(self.user(rng, problem), self.stage, 'mod_bounds')
        xl = _custom_vector(xl, self.n, self.stage, 'mod_bounds', 'lower bounds')
        xu = _custom_vector(xu, self.n, self.stage, 'mod_bounds', 'upper bounds')
        _checked_output('xl', xl, self.stage, 'mod_bounds')
        _checked_output('xu', xu, self.stage, 'mod_bounds')
        return xl, xu


class _LinearCallback:
    """``mod_linear_ub``/``mod_linear_eq`` wrapper: a real (m, n) matrix and a size-m right-hand side."""

    def __init__(self, user, n, stage, key):
        self.user, self.n, self.stage, self.key = user, n, stage, key

    def __call__(self, rng, problem):
        matrix, rhs = _pair(self.user(rng, problem), self.stage, self.key)
        prefix = f'The callback `{self.key}` of {_stage_label(self.stage)} returned'
        # Shape probe only: no conversion here, so a complex matrix reaches the
        # validated helper intact and is rejected there instead of being cast.
        try:
            probe = np.asarray(matrix)
        except (TypeError, ValueError) as exc:
            raise ValueError(f'{prefix} a coefficient matrix that is not array-like; '
                             f'a real matrix with {self.n} columns is required.') from exc
        rows = 0 if probe.size == 0 else np.atleast_2d(probe).shape[0]
        if rows == 0:
            matrix = np.empty((0, self.n))
        else:
            matrix = _custom_matrix(matrix, (rows, self.n), self.stage, self.key, 'a coefficient matrix')
        rhs = _custom_vector(rhs, rows, self.stage, self.key, 'a right-hand side')
        names = ('aub', 'bub') if self.key == 'mod_linear_ub' else ('aeq', 'beq')
        _checked_output(names[0], matrix, self.stage, self.key)
        _checked_output(names[1], rhs, self.stage, self.key)
        return matrix, rhs


class _AffineCallback:

    def __init__(self, user, n, stage):
        self.user, self.n, self.stage = user, n, stage

    def __call__(self, rng, problem):
        result = _triple(self.user(rng, problem), self.stage, 'mod_affine', 'a matrix, a vector and an inverse matrix')
        return (_custom_matrix(result[0], (self.n, self.n), self.stage, 'mod_affine'),
                _custom_vector(result[1], self.n, self.stage, 'mod_affine', 'a translation vector'),
                _custom_matrix(result[2], (self.n, self.n), self.stage, 'mod_affine', 'an inverse matrix'))


class CustomView(AffineView):
    """
    User-supplied modifiers at any position of a composition. The callbacks
    receive the immediate predecessor view as their ``problem`` argument, so
    ``problem.fun(x)`` is a genuine observed query of that predecessor: a
    predecessor with per-query randomness (such as ``noisy`` or
    ``random_nan``) draws a fresh sample for each probe, whereas randomness
    fixed when the problem is built (``perturbed_x0``, ``permuted``,
    ``linearly_transformed``) is the same on every probe. As in the
    single-feature implementation, the objective and constraint callbacks
    only change observations, ``mod_affine`` transports both channels, and
    the stream handed to a value callback depends on the value read first.

    Callback outputs are the only untrusted values entering a composition,
    so they are normalized here, once: the objective follows the
    ``Problem.fun`` scalar policy (NaN with a logged warning when the output
    is not a real scalar), nonlinear constraint outputs must be real
    one-dimensional arrays of the predecessor's channel size, and
    construction outputs must have the shapes the problem structure requires
    and, for bounds and linear constraints, the values ``Problem`` accepts.
    Violations raise ``ValueError`` naming the stage, occurrence and callback.
    """

    def __init__(self, predecessor, stage, context, runtime):
        super().__init__(predecessor, stage, context, _normalized_custom_feature(runtime, predecessor, stage))

    def observed_fun(self, x):
        xm = self._map(x)
        f = self._predecessor.observed_fun(xm)
        index = self._context.next_index('fun')
        options = self._runtime.options
        if FeatureOption.MOD_FUN in options:
            rng_custom = Feature.get_default_rng(self._context.seed_for('fun'), f, *xm, index)
            return options[FeatureOption.MOD_FUN](xm, rng_custom, self._predecessor)
        return f

    def _observed_vector(self, channel, key, x):
        xm = self._map(x)
        values = getattr(self._predecessor, f'observed_{channel}')(xm)
        index = self._context.next_index(channel)
        options = self._runtime.options
        if values.size == 0 or key not in options:
            return values
        rng_custom = Feature.get_default_rng(self._context.seed_for(channel), *values, *xm, index)
        return options[key](xm, rng_custom, self._predecessor)

    def observed_cub(self, x):
        return self._observed_vector('cub', FeatureOption.MOD_CUB, x)

    def observed_ceq(self, x):
        return self._observed_vector('ceq', FeatureOption.MOD_CEQ, x)


_VIEW_CLASSES = {
    'perturbed_x0': PerturbedX0View,
    'noisy': NoisyView,
    'truncated': TruncatedView,
    'permuted': AffineView,
    'linearly_transformed': AffineView,
    'random_nan': RandomNanView,
    'unrelaxable_constraints': UnrelaxableView,
    'nonquantifiable_constraints': NonquantifiableView,
    'quantized': QuantizedView,
    'custom': CustomView,
}


def build_view(predecessor, stage, context, runtime):
    """Create the view of ``stage`` over ``predecessor`` with a fresh stage ``runtime``."""
    try:
        view_class = _VIEW_CLASSES[stage.name]
    except KeyError:
        raise NotImplementedError(f"Stage '{stage.name}' is not yet supported in a composition.") from None
    return view_class(predecessor, stage, context, runtime)


class ComposedFeaturedProblem(FeaturedProblem):
    """
    The single recorder around the final view of a composition.

    Created by ``FeaturedProblem(problem, feature, max_eval, seed)`` when the
    feature has at least two effective stages. Budget, histories, cached last
    values and termination follow the single-feature wrapper exactly; the
    observed value comes from the final view's observed channel and the
    recorded history from its reference channel. No original callback is
    stored on the recorder, so nothing can bypass an earlier stage.
    """

    def __init__(self, problem, feature, max_eval, seed=None):
        # The legacy wrapper constructor is deliberately not called.
        self._problem = problem
        _check_problem_constraints(problem)
        self._runtime = feature
        self._max_eval = _validate_max_eval(max_eval)
        self._seed = _validate_seed(seed)
        self._real_n_eval_fun = 0
        self._real_n_eval_cub = 0
        self._real_n_eval_ceq = 0
        initialize_recording_state(self)

        self.execution_strategy = STRATEGY_COMPOSED
        self._contexts = tuple(StageContext({channel: stage_seed(self._seed, stage, channel) for channel in CHANNEL_TAGS})
                               for stage in feature.stages)
        view = self._root = RootView(problem)
        views = []
        for stage, context in zip(feature.stages, self._contexts):
            view = build_view(view, stage, context, _StageRuntime(stage.name, stage.options))
            views.append(view)
        self._views = tuple(views)
        self._final = view

        # Structure of the final view, in solver coordinates.
        self._name = view._name
        self._x0 = view.x0
        self._xl = view.xl
        self._xu = view.xu
        self._aub = view.aub
        self._bub = view.bub
        self._aeq = view.aeq
        self._beq = view.beq
        self._m_nonlinear_ub = view.m_nonlinear_ub
        self._m_nonlinear_eq = view.m_nonlinear_eq
        self._fun = self._cub = self._ceq = None
        self._grad = self._hess = self._jcub = self._jceq = self._hcub = self._hceq = None
        # The reference fact that survived every stage, or None (unknown).
        self._reference = view.reference
        self._reference_fallback_reason = view._reference_fallback_reason

        self._fun_init, self._maxcv_init = self._evaluate_truth(self._x0)

    # Pickling: ``FeaturedProblem.__reduce__`` serves single-stage and composed
    # objects alike, in every protocol. A composition pickled before that
    # reducer existed holds constructor arguments for ``FeaturedProblem.__new__``
    # and its instance dictionary; it is still read, and nothing here is needed
    # for that (the arguments are in the pickle).

    @property
    def feature(self):
        """
        The feature applied to the optimization problem (the whole composition).

        Returns
        -------
        `optiprofiler.opclasses.Feature`
            The feature given at construction.
        """
        return self._runtime

    def _point(self, x, method):
        return _point_of(self, x, method)

    def _evaluate_truth(self, x):
        """Scoring reference at solver coordinates, without an observed query."""
        x = self._point(x, 'fun')
        return self._final.reference_fun(x), self._final.reference_maxcv(x)

    @recorded_query
    def fun(self, x):
        if not _begin_featured_query(self, 'fun'):
            return self._last_fun
        x = self._point(x, 'fun')
        self._root.end_query()
        f = self._final.observed_fun(x)
        self._last_fun = f
        f_true = self._final.reference_fun(x)
        self._root.end_query()
        record_fun_and_maxcv(self, f_true, self._final.reference_maxcv, x)
        return f

    @recorded_query
    def cub(self, x, record_hist=True):
        if not _begin_featured_query(self, 'cub'):
            return self._last_cub
        x = self._point(x, 'cub')
        self._root.end_query()
        c = self._final.observed_cub(x)
        self._last_cub = c
        if record_hist:
            self._cub_hist.append(self._final.reference_cub(x))
        self._root.end_query()
        return c

    @recorded_query
    def ceq(self, x, record_hist=True):
        if not _begin_featured_query(self, 'ceq'):
            return self._last_ceq
        x = self._point(x, 'ceq')
        self._root.end_query()
        c = self._final.observed_ceq(x)
        self._last_ceq = c
        if record_hist:
            self._ceq_hist.append(self._final.reference_ceq(x))
        self._root.end_query()
        return c

    def _maxcv(self, x):
        return self._final.reference_maxcv_detailed(self._point(x, '_maxcv'))

    def maxcv(self, x):
        return self._final.reference_maxcv(self._point(x, 'maxcv'))

    def _no_derivatives(self, x):
        raise NotImplementedError(_DERIVATIVE_MESSAGE)

    grad = hess = jcub = jceq = hcub = hceq = _no_derivatives
