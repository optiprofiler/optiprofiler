import numpy as np
from scipy.linalg import qr
import re
import sys
import warnings
from decimal import Context, Decimal, InvalidOperation, ROUND_HALF_UP
from numpy.linalg import lstsq
from scipy.optimize import Bounds, LinearConstraint, NonlinearConstraint, minimize
from scipy import __version__ as _SCIPY_VERSION

from .recording import QueryLock, recorded_query, refuse_unrecorded_evaluation
from .utils import FeatureName, FeatureOption, get_logger, shorten_log_message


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


def _snap_to_mesh(x, mesh_size):
    """The nearest point of the mesh of the quantized feature.

    A point half way between two mesh points goes to the one farther from zero,
    as MATLAB's round does. np.round would send it to the even multiple, and
    the same experiment then differed between the two languages.
    """
    scaled = x / mesh_size
    whole = np.trunc(scaled)
    with np.errstate(invalid='ignore'):
        # An infinite coordinate has no fractional part to compare.
        away = (np.abs(scaled - whole) >= 0.5) * np.sign(scaled)
    return mesh_size * (whole + away)


class Feature:
    r"""
    Mapping from an optimization problem to a new one with specified features.

    We are interested in testing solvers on problems with different features.
    For example, we may want to test the performance of solvers when the
    objective function is noisy. For this purpose, we define the ``Feature``
    class.

    Suppose we have an optimization problem

    .. math::

        \min \quad & \mathrm{fun}(x) \\
        \text{s.t.} \quad & x_l \le x \le x_u, \\
        & A_{\mathrm{ub}} x \le b_{\mathrm{ub}}, \\
        & A_{\mathrm{eq}} x = b_{\mathrm{eq}}, \\
        & c_{\mathrm{ub}}(x) \le 0, \\
        & c_{\mathrm{eq}}(x) = 0, \\
        & \text{with initial point } x_0.

    Then ``Feature`` maps the above problem to the following one:

    .. math::

        \min \quad & \mathrm{fun\_mod}(Ax + b) \\
        \text{s.t.} \quad & x_{l,\mathrm{mod}} \le Ax + b \le x_{u,\mathrm{mod}}, \\
        & A_{\mathrm{ub,mod}} (Ax + b) \le b_{\mathrm{ub,mod}}, \\
        & A_{\mathrm{eq,mod}} (Ax + b) = b_{\mathrm{eq,mod}}, \\
        & c_{\mathrm{ub,mod}}(Ax + b) \le 0, \\
        & c_{\mathrm{eq,mod}}(Ax + b) = 0, \\
        & \text{with initial guess } x_{0,\mathrm{mod}},

    where the modified quantities are determined by the chosen feature name
    and options.

    Parameters
    ----------
    name : str
        Name of the feature. Must be one of the following:

        1. ``'plain'`` : do nothing to the optimization problem.
        2. ``'perturbed_x0'`` : perturb the initial guess ``x0``.
        3. ``'noisy'`` : add noise to the objective function and nonlinear
           constraints.
        4. ``'truncated'`` : truncate values of the objective function and
           nonlinear constraints to a given number of significant digits.
        5. ``'permuted'`` : randomly permute the variables. The bounds and
           linear constraints are modified accordingly so that the new
           problem is mathematically equivalent to the original one.
        6. ``'linearly_transformed'`` : apply an invertible linear
           transformation ``D @ Q'`` (with ``D`` diagonal and ``Q``
           orthogonal) to the variables. Bounds and linear constraints are
           modified accordingly.
        7. ``'random_nan'`` : randomly replace values of the objective
           function and nonlinear constraints with ``NaN``.
        8. ``'unrelaxable_constraints'`` : set the objective function to
           ``Inf`` outside the feasible region.
        9. ``'nonquantifiable_constraints'`` : replace values of nonlinear
           constraints with either ``0`` (satisfied) or ``1`` (violated).
           Undefined values remain ``NaN``.
        10. ``'quantized'`` : quantize the objective function and nonlinear
            constraints.
        11. ``'custom'`` : user-defined feature.

    feature_options : dict
        Keyword arguments passed after ``name``. The available options depend on
        the chosen ``name``:

        - **n_runs** (*int*) -- Number of runs of the experiment under the
          given feature. Default is ``5`` for stochastic features and ``1``
          for deterministic features. Valid for all features.
        - **distribution** (*str or callable*) -- Distribution of
          perturbation (``'perturbed_x0'``) or noise (``'noisy'``). For
          ``'perturbed_x0'``, it should be ``'spherical'`` (default) or
          ``'gaussian'``. For ``'noisy'``, it should be ``'gaussian'``
          (default) or ``'uniform'``. It can also be a callable
          ``(rng, dimension) -> array``.
        - **perturbation_level** (*float*) -- Magnitude of the perturbation
          in ``'perturbed_x0'``. Default is ``1e-3``.
        - **noise_level** (*float*) -- Magnitude of the noise in
          ``'noisy'``. Default is ``1e-3``.
        - **noise_type** (*str*) -- Type of the noise in ``'noisy'``. Must
          be ``'absolute'``, ``'relative'``, or ``'mixed'`` (default).
        - **noise_mode** (*str*) -- Mode of the noise in ``'noisy'``. Must
          be ``'random'`` (default) or ``'deterministic'``.
        - **noise_map** (*str or callable*) -- Deterministic scalar noise
          map in ``'noisy'``. It should be ``'chebyshev'`` (default) or a
          callable ``x -> noise`` returning a real scalar. It is used only
          when ``noise_mode`` is ``'deterministic'``. The built-in
          ``'chebyshev'`` map follows the deterministic noise model in Moré
          and Wild, "Benchmarking derivative-free optimization algorithms"
          (2009).
        - **significant_digits** (*int*) -- Number of significant digits in
          ``'truncated'``. Default is ``6``.
        - **perturbed_trailing_digits** (*bool*) -- Whether to randomize
          the trailing digits in ``'truncated'``. Default is ``False``.
        - **rotated** (*bool*) -- Whether to use a random rotation matrix
          in ``'linearly_transformed'``. Default is ``True``.
        - **condition_factor** (*float*) -- Scaling factor of the condition
          number of the linear transformation in
          ``'linearly_transformed'``. The condition number will be
          ``2**sqrt(condition_factor * n / 2)`` for dimension ``n >= 2``. For
          ``n = 1`` it is ``1``, and the variable is multiplied by
          ``2**sqrt(condition_factor / 8)``. Default is ``0``.
        - **nan_rate** (*float*) -- Probability that an evaluation returns
          ``NaN`` in ``'random_nan'``. Default is ``0.05``.
        - **unrelaxable_bounds** (*bool*) -- Whether bound constraints are
          unrelaxable in ``'unrelaxable_constraints'``. Default is ``True``.
        - **unrelaxable_linear_constraints** (*bool*) -- Whether linear
          constraints are unrelaxable. Default is ``False``.
        - **unrelaxable_nonlinear_constraints** (*bool*) -- Whether
          nonlinear constraints are unrelaxable. Default is ``False``.
        - **mesh_size** (*float*) -- Size of the mesh in ``'quantized'``.
          Default is ``1e-3``.
        - **mesh_type** (*str*) -- Type of the mesh in ``'quantized'``.
          Must be ``'absolute'`` (default) or ``'relative'``.
        - **ground_truth** (*bool*) -- Whether the featured problem is the
          ground truth in ``'quantized'``. Default is ``True``. If true,
          initialization, histories, and output evaluation use the quantized
          objective and nonlinear constraints; if false, they use the original
          problem. Bounds and linear constraints are not quantized. The
          solver's returned point is never rounded by this option.
        - **mod_x0** (*callable*) -- Modifier for the initial guess in
          ``'custom'``: ``(rng, problem) -> modified_x0``.
        - **mod_affine** (*callable*) -- Modifier for the affine
          transformation in ``'custom'``:
          ``(rng, problem) -> (A, b, inv)``.
        - **mod_bounds** (*callable*) -- Modifier for the bounds in
          ``'custom'``: ``(rng, problem) -> (xl, xu)``.
        - **mod_linear_ub** (*callable*) -- Modifier for the linear
          inequality constraints in ``'custom'``:
          ``(rng, problem) -> (aub, bub)``.
        - **mod_linear_eq** (*callable*) -- Modifier for the linear
          equality constraints in ``'custom'``:
          ``(rng, problem) -> (aeq, beq)``.
        - **mod_fun** (*callable*) -- Modifier for the objective function
          in ``'custom'``: ``(x, rng, problem) -> modified_fun``.
        - **mod_cub** (*callable*) -- Modifier for the nonlinear inequality
          constraints in ``'custom'``:
          ``(x, rng, problem) -> modified_cub``.
        - **mod_ceq** (*callable*) -- Modifier for the nonlinear equality
          constraints in ``'custom'``:
          ``(x, rng, problem) -> modified_ceq``.

    Attributes
    ----------
    name : str
        Name of the feature.
    options : dict
        Options of the feature.
    is_stochastic : bool
        Whether the feature is stochastic.

    Methods
    -------
    modifier_x0(seed, problem)
        Modify the initial guess.
    modifier_affine(seed, problem)
        Generate an invertible matrix ``A``, a vector ``b``, and the
        inverse of ``A`` for the affine transformation applied to the
        variables.
    modifier_bounds(seed, problem)
        Modify the lower and upper bounds.
    modifier_linear_ub(seed, problem)
        Modify the linear inequality constraints.
    modifier_linear_eq(seed, problem)
        Modify the linear equality constraints.
    modifier_fun(x, seed, problem, n_eval)
        Modify the objective function value.
    modifier_cub(x, seed, problem, n_eval_cub)
        Modify the values of the nonlinear inequality constraints.
    modifier_ceq(x, seed, problem, n_eval_ceq)
        Modify the values of the nonlinear equality constraints.

    Notes
    -----
    Different feature names accept different subsets of options. The valid
    options for each feature name are:

    1. ``'plain'`` : ``n_runs``.
    2. ``'perturbed_x0'`` : ``n_runs``, ``distribution``,
       ``perturbation_level``.
    3. ``'noisy'`` : ``n_runs``, ``distribution``, ``noise_level``,
       ``noise_type``, ``noise_mode``, ``noise_map``.
    4. ``'truncated'`` : ``n_runs``, ``significant_digits``,
       ``perturbed_trailing_digits``.
    5. ``'permuted'`` : ``n_runs``.
    6. ``'linearly_transformed'`` : ``n_runs``, ``rotated``,
       ``condition_factor``.
    7. ``'random_nan'`` : ``n_runs``, ``nan_rate``.
    8. ``'unrelaxable_constraints'`` : ``n_runs``,
       ``unrelaxable_bounds``, ``unrelaxable_linear_constraints``,
       ``unrelaxable_nonlinear_constraints``.
    9. ``'nonquantifiable_constraints'`` : ``n_runs``.
    10. ``'quantized'`` : ``n_runs``, ``mesh_size``, ``mesh_type``,
        ``ground_truth``.
    11. ``'custom'`` : ``n_runs``, ``mod_x0``, ``mod_affine``,
        ``mod_bounds``, ``mod_linear_ub``, ``mod_linear_eq``,
        ``mod_fun``, ``mod_cub``, ``mod_ceq``.

    See Also
    --------
    Problem : Optimization problem.
    FeaturedProblem : Problem equipped with a specific feature.
    benchmark : Main benchmarking function.

    Examples
    --------
    Create a plain feature (no modification to problems):

    .. code-block:: python

        from optiprofiler import Feature

        feature = Feature('plain')
        print(feature.name)           # 'plain'
        print(feature.is_stochastic)  # False

    Create a noisy feature with custom noise level:

    .. code-block:: python

        feature = Feature('noisy', noise_level=1e-2, noise_type='relative')
        print(feature.is_stochastic)  # True
        print(feature.options)
    """

    def __init__(self, name, **feature_options):
        """
        Initialize a feature.

        Parameters
        ----------
        name : str
            Name of the feature.

        Other Parameters
        ----------------
        distribution : callable, optional
            Distribution used by the 'noisy' and 'randomize_x0' feature.
        modifier : callable, optional
            Custom modifier used by the 'custom' feature.
        n_runs : int, optional
            Number of runs for all features.
        rate_nan : int or float, optional
            Rate of NaNs used by the 'tough' feature.
        significant_digits : int, optional
            Number of significant digits used by the 'truncated' feature.
        noise_type : str, optional
            Type of the noise used by the 'noisy' feature.
        noise_mode : str, optional
            Mode of the noise used by the 'noisy' feature.
        noise_map : str or callable, optional
            Deterministic scalar map used by the 'noisy' feature.

        Raises
        ------
        TypeError
            If an argument received an invalid value.
        ValueError
            If the arguments are inconsistent.
        """
        # Preprocess the feature name.
        self._name = name
        if not isinstance(self._name, str):
            raise TypeError('The first input argument for `Feature` must be a string.')
        self._name = self._name.lower()
        if self._name not in FeatureName.__members__.values():
            raise ValueError(f'Unknown feature: {self._name}.')

        # Preprocess the feature options.
        self._options = {k.lower(): v for k, v in feature_options.items()}
        for key in self._options:
            # Check whether the option is known.
            if key not in FeatureOption.__members__.values():
                raise ValueError(f'Unknown option for feature: {key}.')

            # Check whether the options are valid for the feature.
            known_options = [FeatureOption.N_RUNS]
            if self._name == FeatureName.CUSTOM:
                known_options.extend([FeatureOption.MOD_X0, FeatureOption.MOD_BOUNDS, FeatureOption.MOD_LINEAR_UB, FeatureOption.MOD_LINEAR_EQ, FeatureOption.MOD_AFFINE, FeatureOption.MOD_FUN, FeatureOption.MOD_CUB, FeatureOption.MOD_CEQ])
            elif self._name == FeatureName.NOISY:
                known_options.extend([FeatureOption.DISTRIBUTION, FeatureOption.NOISE_LEVEL, FeatureOption.NOISE_TYPE, FeatureOption.NOISE_MODE, FeatureOption.NOISE_MAP])
            elif self._name == FeatureName.PERTURBED_X0:
                known_options.extend([FeatureOption.DISTRIBUTION, FeatureOption.PERTURBATION_LEVEL])
            elif self._name == FeatureName.RANDOM_NAN:
                known_options.extend([FeatureOption.NAN_RATE])
            elif self._name == FeatureName.TRUNCATED:
                known_options.extend([FeatureOption.PERTURBED_TRAILING_DIGITS, FeatureOption.SIGNIFICANT_DIGITS])
            elif self._name == FeatureName.UNRELAXABLE_CONSTRAINTS:
                known_options.extend([FeatureOption.UNRELAXABLE_BOUNDS, FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS, FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS])
            elif self._name == FeatureName.LINEARLY_TRANSFORMED:
                known_options.extend([FeatureOption.ROTATED, FeatureOption.CONDITION_FACTOR])
            elif self._name == FeatureName.QUANTIZED:
                known_options.extend([FeatureOption.MESH_SIZE, FeatureOption.MESH_TYPE, FeatureOption.GROUND_TRUTH])
            elif self._name not in [FeatureName.PERMUTED, FeatureName.NONQUANTIFIABLE_CONSTRAINTS, FeatureName.PLAIN]:
                raise NotImplementedError(f'Unknown feature: {self._name}.')
            if key not in known_options:
                raise ValueError(f"Option `{key}` is not valid for feature '{self._name}'.")

            # Check whether the options are valid.
            if key == FeatureOption.N_RUNS:
                if isinstance(self._options[key], (float, np.floating)) and float(self._options[key]).is_integer():
                    self._options[key] = int(self._options[key])
                if isinstance(self._options[key], np.integer):
                    self._options[key] = int(self._options[key])
                if not isinstance(self._options[key], int):
                    raise TypeError(f'Option `{key}` must be an integer.')
                if self._options[key] <= 0:
                    raise ValueError(f'Option `{key}` must be positive.')
            elif key == FeatureOption.DISTRIBUTION:
                if isinstance(self._options[key], str):
                    if self._name == FeatureName.NOISY and self._options[key] not in ['gaussian', 'uniform']:
                        raise ValueError(f'Option `{key}` for feature `{self._name}` must be either "gaussian" or "uniform" when specified as a string.')
                    elif self._name == FeatureName.PERTURBED_X0 and self._options[key] not in ['gaussian', 'spherical']:
                        raise ValueError(f'Option `{key}` for feature `{self._name}` must be either "gaussian" or "spherical" when specified as a string.')
                elif not callable(self._options[key]):
                    raise TypeError(f'Option `{key}` must be a string or it must be callable.')
            elif key == FeatureOption.NAN_RATE:
                if not isinstance(self._options[key], (int, float)):
                    raise TypeError(f'Option `{key}` must be a number.')
                if not (0.0 <= self._options[key] <= 1.0):
                    raise ValueError(f'Option `{key}` must be between 0 and 1.')
            elif key == FeatureOption.SIGNIFICANT_DIGITS:
                if isinstance(self._options[key], (float, np.floating)) and float(self._options[key]).is_integer():
                    self._options[key] = int(self._options[key])
                if isinstance(self._options[key], np.integer):
                    self._options[key] = int(self._options[key])
                if not isinstance(self._options[key], int):
                    raise TypeError(f'Option `{key}` must be an integer.')
                if self._options[key] <= 0:
                    raise ValueError(f'Option `{key}` must be positive.')
            elif key in [FeatureOption.NOISE_LEVEL, FeatureOption.CONDITION_FACTOR]:
                if not isinstance(self._options[key], (int, float)):
                    raise TypeError(f'Option `{key}` must be a number.')
                if self._options[key] < 0.0:
                    raise ValueError(f'Option `{key}` must be nonnegative.')
            elif key == FeatureOption.NOISE_TYPE:
                if not isinstance(self._options[key], str):
                    raise TypeError(f'Option {key} must be a string.')
                if self._options[key].lower() not in ['absolute', 'relative', 'mixed']:
                    raise ValueError(f"Option `{key}` must be one of 'absolute', 'relative', or 'mixed'.")
                self._options[key] = self._options[key].lower()
            elif key == FeatureOption.NOISE_MODE:
                if not isinstance(self._options[key], str):
                    raise TypeError(f'Option {key} must be a string.')
                if self._options[key].lower() not in ['random', 'deterministic']:
                    raise ValueError(f"Option `{key}` must be either 'random' or 'deterministic'.")
                self._options[key] = self._options[key].lower()
            elif key == FeatureOption.NOISE_MAP:
                if isinstance(self._options[key], str):
                    if self._options[key].lower() != 'chebyshev':
                        raise ValueError(f'Option `{key}` must be "chebyshev" when specified as a string.')
                    self._options[key] = self._options[key].lower()
                elif not callable(self._options[key]):
                    raise TypeError(f'Option `{key}` must be a string or it must be callable.')
            elif key in [FeatureOption.PERTURBED_TRAILING_DIGITS, FeatureOption.ROTATED, FeatureOption.UNRELAXABLE_BOUNDS, FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS, FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS, FeatureOption.GROUND_TRUTH]:
                if not isinstance(self._options[key], bool):
                    raise TypeError(f'Option `{key}` must be a boolean.')
            elif key == FeatureOption.MESH_SIZE:
                if not isinstance(self._options[key], (int, float)):
                    raise TypeError(f'Option `{key}` must be a number.')
                if self._options[key] <= 0.0:
                    raise ValueError(f'Option `{key}` must be positive.')
            elif key == FeatureOption.MESH_TYPE:
                if not isinstance(self._options[key], str):
                    raise TypeError(f'Option `{key}` must be a string.')
                if self._options[key].lower() not in ['absolute', 'relative']:
                    raise ValueError(f"Option `{key}` must be 'absolute' or 'relative'.")
            elif key in [FeatureOption.MOD_X0, FeatureOption.MOD_BOUNDS, FeatureOption.MOD_LINEAR_UB, FeatureOption.MOD_LINEAR_EQ, FeatureOption.MOD_AFFINE, FeatureOption.MOD_FUN, FeatureOption.MOD_CUB, FeatureOption.MOD_CEQ]:
                if not callable(self._options[key]):
                    raise TypeError(f'Option `{key}` must be callable.')

        # Set default options for the unspecified options.
        self._set_default_options()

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
        """
        Whether the feature is stochastic.

        Returns
        -------
        bool
            Whether the feature is stochastic.
        """
        if self._name == FeatureName.NOISY:
            return self._options[FeatureOption.NOISE_MODE] == 'random'
        elif self._name in [FeatureName.PERTURBED_X0, FeatureName.PERMUTED, FeatureName.RANDOM_NAN, FeatureName.CUSTOM]:
            return True
        elif self._name == FeatureName.TRUNCATED:
            return self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            return self._options[FeatureOption.ROTATED]
        else:
            return False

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
                return self._options[FeatureOption.MOD_X0](rng_custom, problem)
            # If the user does not specify a custom modifier for the initial point but specifies
            # a custom affine transformation, we need to apply the inverse of the affine
            # transformation to the initial point.
            if FeatureOption.MOD_AFFINE in self._options:
                _, b, inv = self.modifier_affine(seed, problem)
                return inv @ (problem.x0 - b)
            else:
                return problem.x0
        elif self._name == FeatureName.PERTURBED_X0:
            # Use max(1, norm(x0)) to avoid no perturbation when x0 is zero.
            rng_perturbed_x0 = self.get_default_rng(seed)
            perturbation_level = self._options[FeatureOption.PERTURBATION_LEVEL] * max(1, np.linalg.norm(problem.x0))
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
            _, __, inv = self.modifier_affine(seed, problem)
            return inv @ problem.x0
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
            Matrix A, vector b, and inverse of the matrix A.
        """

        # Default values
        A = np.eye(problem.n)
        b = np.zeros(problem.n)
        inv = np.eye(problem.n)

        if self._name == FeatureName.CUSTOM:
            if FeatureOption.MOD_AFFINE in self._options:
                rng_custom = self.get_default_rng(seed)
                A, b, inv = self._options[FeatureOption.MOD_AFFINE](rng_custom, problem)
            # Check whether A * inv is an identity matrix.
            if np.linalg.norm(A @ inv - np.eye(problem.n)) > 1e-8 * problem.n:
                raise ValueError('The multiplication of the affine transformation matrix and its inverse is not an identity matrix.')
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
            A = np.diag(2**power) @ q.T
            inv = q @ np.diag(2**(-power))
        return A, b, inv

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
                return self._options[FeatureOption.MOD_BOUNDS](rng_custom, problem)
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.xl, problem.xu
            # If the user does not specify a custom modifier for the bounds but specifies a
            # custom affine transformation, we need to specially handle the bounds.
            _, b, inv = self.modifier_affine(seed, problem)
            if np.count_nonzero(inv - np.diag(np.diagonal(inv))) != 0:  # Check if inv is a diagonal matrix.
                return np.full(problem.n, -np.inf), np.full(problem.n, np.inf)
            # If the inverse of the affine transformation is diagonal, we can apply it to get
            # the modified bounds.
            xl_tmp = np.diag(inv) * (problem.xl - b)
            xu_tmp = np.diag(inv) * (problem.xu - b)
            return np.minimum(xl_tmp, xu_tmp), np.maximum(xl_tmp, xu_tmp)
        elif self._name == FeatureName.PERMUTED:
            # Note that we need to apply the reverse permutation to the bounds so that the new
            # problem is mathematically equivalent to the original one.
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.xl[reverse_permutation], problem.xu[reverse_permutation]
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Apply the inverse of the affine transformation to the bounds.
            _, __, inv = self.modifier_affine(seed, problem)
            if np.count_nonzero(inv - np.diag(np.diagonal(inv))) != 0:  # Check if inv is a diagonal matrix.
                return np.full(problem.n, -np.inf), np.full(problem.n, np.inf)
            xl_tmp = np.diag(inv) * (problem.xl - np.zeros(problem.n))
            xu_tmp = np.diag(inv) * (problem.xu - np.zeros(problem.n))
            return np.minimum(xl_tmp, xu_tmp), np.maximum(xl_tmp, xu_tmp)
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
                rng_custom = self.get_default_rng(seed)
                return self._options[FeatureOption.MOD_LINEAR_UB](rng_custom, problem)
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.aub, problem.bub
            # If the user does not specify a custom modifier for the linear inequality
            # constraints but specifies a custom affine transformation, we need to specially
            # handle the linear inequality constraints.
            A, b = self.modifier_affine(seed, problem)[:2]
            if np.count_nonzero(A - np.diag(np.diagonal(A))) == 0:
                return problem.aub @ A, problem.bub - problem.aub @ b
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
            if problem.aub.size == 0:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :]]), \
                       np.concatenate([problem.xu[idx_ub] - b[idx_ub], -(problem.xl[idx_lb] - b[idx_lb])])
            else:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :], problem.aub @ A]), \
                       np.concatenate([problem.xu[idx_ub] - b[idx_ub], -(problem.xl[idx_lb] - b[idx_lb]), problem.bub - problem.aub @ b])
        elif self._name == FeatureName.PERMUTED:
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.aub[:, reverse_permutation], problem.bub
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Similar to the case in the custom feature where a custom affine transformation
            # is specified.
            A = self.modifier_affine(seed, problem)[0]
            if np.count_nonzero(A - np.diag(np.diagonal(A))) == 0:
                return problem.aub @ A, problem.bub
            idx_lb = ~np.isinf(problem.xl)
            idx_ub = ~np.isinf(problem.xu)
            idx_eq = np.where(problem.xl == problem.xu)[0]
            idx_lb[idx_eq] = False
            idx_ub[idx_eq] = False
            if problem.aub.size == 0:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :]]), \
                       np.concatenate([problem.xu[idx_ub], -problem.xl[idx_lb]])
            else:
                return np.vstack([A[idx_ub, :], -A[idx_lb, :], problem.aub @ A]), \
                       np.concatenate([problem.xu[idx_ub], -problem.xl[idx_lb], problem.bub])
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
                rng_custom = self.get_default_rng(seed)
                return self._options[FeatureOption.MOD_LINEAR_EQ](rng_custom, problem)
            if FeatureOption.MOD_AFFINE not in self._options:
                return problem.aeq, problem.beq
            # If the user does not specify a custom modifier for the linear equality
            # constraints but specifies a custom affine transformation, we need to specially
            # handle the linear equality constraints.
            A, b = self.modifier_affine(seed, problem)[:2]
            if np.count_nonzero(A - np.diag(np.diagonal(A))) == 0:
                return problem.aeq @ A, problem.beq - problem.aeq @ b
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
            if problem.aeq.size == 0:
                return A[idx_eq, :], problem.xu[idx_eq] - b[idx_eq]
            else:
                return np.vstack([A[idx_eq, :], problem.aeq @ A]), \
                       np.concatenate([problem.xu[idx_eq] - b[idx_eq], problem.beq - problem.aeq @ b])
        elif self._name == FeatureName.PERMUTED:
            rng_permuted = self.get_default_rng(seed)
            permutation = rng_permuted.permutation(problem.n)
            reverse_permutation = np.argsort(permutation)
            return problem.aeq[:, reverse_permutation], problem.beq
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            # Similar to the case in the custom feature where a custom affine transformation
            # is specified.
            A = self.modifier_affine(seed, problem)[0]
            if np.count_nonzero(A - np.diag(np.diagonal(A))) == 0:
                return problem.aeq @ A, problem.beq
            idx_eq = np.where(problem.xl == problem.xu)[0]
            if problem.aeq.size == 0:
                return A[idx_eq, :], problem.xu[idx_eq]
            else:
                return np.vstack([A[idx_eq, :], problem.aeq @ A]), \
                       np.concatenate([problem.xu[idx_eq], problem.beq])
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

        return self._observe_fun(x, seed, problem, n_eval)[0]

    # The three methods below return what a solver observes and, beside it, the value of the problem at
    # `x` from which the observation was made: this is the value that the histories record, so it is
    # not computed a second time. It is None if the problem was not evaluated at `x` (the
    # feature 'quantized' evaluates it at another point).
    def _observe_fun(self, x, seed, problem, n_eval):
        if self._name == FeatureName.QUANTIZED:
            mesh_size = self._options[FeatureOption.MESH_SIZE]
            if self._options[FeatureOption.MESH_TYPE] == 'relative':
                mesh_size *= np.maximum(1, np.abs(x))
            x = _snap_to_mesh(x, mesh_size)
            return problem.fun(x), None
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
            rng_random_nan = self.get_default_rng(seed, f, *x, n_eval)
            if rng_random_nan.random() < self._options[FeatureOption.NAN_RATE]:
                return np.nan, base
            else:
                return f, base
        elif self._name == FeatureName.TRUNCATED:
            if np.isnan(f) or np.isinf(f):
                # If f is NaN or Inf, we do not need to truncate it.
                # Note that if f is NaN or Inf, digits will be set to NaN or Inf respectively, which will lead
                # to an error when calling 'round(f, digits)'.
                return f, base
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
            return f, base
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

        return self._observe_cub(x, seed, problem, n_eval_cub)[0]

    def _observe_cub(self, x, seed, problem, n_eval_cub):
        if self._name == FeatureName.QUANTIZED:
            mesh_size = self._options[FeatureOption.MESH_SIZE]
            if self._options[FeatureOption.MESH_TYPE] == 'relative':
                mesh_size *= np.maximum(1, np.abs(x))
            x = _snap_to_mesh(x, mesh_size)
            return problem.cub(x), None
        cub = problem.cub(x)
        # The features below change their values in place.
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
            rng_random_nan = self.get_default_rng(seed, *cub, *x, n_eval_cub)
            cub[rng_random_nan.random(cub.size) < self._options[FeatureOption.NAN_RATE]] = np.nan
            return cub, base
        elif self._name == FeatureName.TRUNCATED:
            # Similar to the case in the modifier_fun method.
            rng_truncated = self.get_default_rng(seed, *cub, *x, n_eval_cub)
            digits = np.zeros(cub.size, dtype=int)
            finite = np.isfinite(cub)
            nonzero = finite & (cub != 0.0)
            digits[cub == 0.0] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - 1
            # Do not cast NaN/Inf exponents to integers or perturb them.
            digits[nonzero] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - np.floor(np.log10(np.abs(cub[nonzero]))).astype(int) - 1
            for i in range(cub.size):
                if not np.isnan(cub[i]) and not np.isinf(cub[i]):
                    cub[i] = _round_truncated(cub[i], digits[i])
            if self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
                positive = finite & (cub >= 0.0)
                negative = finite & (cub < 0.0)
                cub[positive] += rng_truncated.uniform(0.0, 10.0 ** (-digits[positive]))
                cub[negative] -= rng_truncated.uniform(0.0, 10.0 ** (-digits[negative]))
            return cub, base
        elif self._name == FeatureName.NONQUANTIFIABLE_CONSTRAINTS:
            # Set the elements whose value are less than or equal to 0 to 0.
            cub[cub <= 0.0] = 0.0
            # Set the rest to 1.
            cub[cub > 0.0] = 1.0
            return cub, base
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

        return self._observe_ceq(x, seed, problem, n_eval_ceq)[0]

    def _observe_ceq(self, x, seed, problem, n_eval_ceq):
        if self._name == FeatureName.QUANTIZED:
            mesh_size = self._options[FeatureOption.MESH_SIZE]
            if self._options[FeatureOption.MESH_TYPE] == 'relative':
                mesh_size *= np.maximum(1, np.abs(x))
            x = _snap_to_mesh(x, mesh_size)
            return problem.ceq(x), None
        ceq = problem.ceq(x)
        # The features below change their values in place.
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
            rng_random_nan = self.get_default_rng(seed, *ceq, *x, n_eval_ceq)
            ceq[rng_random_nan.random(ceq.size) < self._options[FeatureOption.NAN_RATE]] = np.nan
            return ceq, base
        elif self._name == FeatureName.TRUNCATED:
            # Similar to the case in the modifier_fun method.
            rng_truncated = self.get_default_rng(seed, *ceq, *x, n_eval_ceq)
            digits = np.zeros(ceq.size, dtype=int)
            finite = np.isfinite(ceq)
            nonzero = finite & (ceq != 0.0)
            digits[ceq == 0.0] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - 1
            digits[nonzero] = self._options[FeatureOption.SIGNIFICANT_DIGITS] - np.floor(np.log10(np.abs(ceq[nonzero]))).astype(int) - 1
            for i in range(ceq.size):
                if not np.isnan(ceq[i]) and not np.isinf(ceq[i]):
                    ceq[i] = _round_truncated(ceq[i], digits[i])
            if self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
                positive = finite & (ceq >= 0.0)
                negative = finite & (ceq < 0.0)
                ceq[positive] += rng_truncated.uniform(0.0, 10.0 ** (-digits[positive]))
                ceq[negative] -= rng_truncated.uniform(0.0, 10.0 ** (-digits[negative]))
            return ceq, base
        elif self._name == FeatureName.NONQUANTIFIABLE_CONSTRAINTS:
            # Set the elements whose absolute value are less than or equal to 10^(-6) to 0.
            ceq[np.abs(ceq) <= 1e-6] = 0.0
            # Set the rest to 1.
            ceq[np.abs(ceq) > 1e-6] = 1.0
            return ceq, base
        else:
            return ceq, base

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

    def _set_default_options(self):
        """
        Set default options.

        Notes
        -----
        The default distribution are defined as static methods of the class and
        not using lambda functions because the latter are not picklable.
        """

        if self._name in [FeatureName.PLAIN, FeatureName.CUSTOM, FeatureName.NONQUANTIFIABLE_CONSTRAINTS]:
            self._options.setdefault(FeatureOption.N_RUNS.value, 1)
        elif self._name == FeatureName.NOISY:
            self._options.setdefault(FeatureOption.NOISE_MODE.value, 'random')
            self._options.setdefault(FeatureOption.DISTRIBUTION.value, 'gaussian')
            self._options.setdefault(FeatureOption.NOISE_MAP.value, 'chebyshev')
            if FeatureOption.N_RUNS.value not in self._options:
                self._options[FeatureOption.N_RUNS.value] = 1 if self._options[FeatureOption.NOISE_MODE] == 'deterministic' else 5
            self._options.setdefault(FeatureOption.NOISE_LEVEL.value, 1e-3)
            self._options.setdefault(FeatureOption.NOISE_TYPE.value, 'mixed')
        elif self._name == FeatureName.PERMUTED:
            self._options.setdefault(FeatureOption.N_RUNS.value, 5)
        elif self._name == FeatureName.LINEARLY_TRANSFORMED:
            self._options.setdefault(FeatureOption.ROTATED.value, True)
            self._options.setdefault(FeatureOption.CONDITION_FACTOR.value, 0)
            self._options.setdefault(FeatureOption.N_RUNS.value, 5)
        elif self._name == FeatureName.PERTURBED_X0:
            self._options.setdefault(FeatureOption.DISTRIBUTION.value, 'spherical')
            self._options.setdefault(FeatureOption.PERTURBATION_LEVEL.value, 1e-3)
            self._options.setdefault(FeatureOption.N_RUNS.value, 5)
        elif self._name == FeatureName.RANDOM_NAN:
            self._options.setdefault(FeatureOption.N_RUNS.value, 5)
            self._options.setdefault(FeatureOption.NAN_RATE.value, 0.05)
        elif self._name == FeatureName.TRUNCATED:
            self._options.setdefault(FeatureOption.PERTURBED_TRAILING_DIGITS.value, False)
            if self._options[FeatureOption.PERTURBED_TRAILING_DIGITS]:
                self._options.setdefault(FeatureOption.N_RUNS.value, 5)
            else:
                self._options.setdefault(FeatureOption.N_RUNS.value, 1)
            self._options.setdefault(FeatureOption.SIGNIFICANT_DIGITS.value, 6)
        elif self._name == FeatureName.UNRELAXABLE_CONSTRAINTS:
            self._options.setdefault(FeatureOption.N_RUNS.value, 1)
            self._options.setdefault(FeatureOption.UNRELAXABLE_BOUNDS.value, True)
            self._options.setdefault(FeatureOption.UNRELAXABLE_LINEAR_CONSTRAINTS.value, False)
            self._options.setdefault(FeatureOption.UNRELAXABLE_NONLINEAR_CONSTRAINTS.value, False)
        elif self._name == FeatureName.QUANTIZED:
            self._options.setdefault(FeatureOption.N_RUNS.value, 1)
            self._options.setdefault(FeatureOption.MESH_SIZE.value, 1e-3)
            self._options.setdefault(FeatureOption.MESH_TYPE.value, 'absolute')
            self._options.setdefault(FeatureOption.GROUND_TRUTH.value, True)
        else:
            raise NotImplementedError(f'Unknown feature: {self._name}.')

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
            if isinstance(seed, (float, np.floating)) and float(seed).is_integer():
                seed = int(seed)
            if isinstance(seed, np.integer):
                seed = int(seed)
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
        for each component.
    xu : array_like, shape (n,), optional
        Upper bounds on the variables ``x <= xu``. Default is ``numpy.inf``
        for each component.
    aub : array_like, shape (m_linear_ub, n), optional
        Coefficient matrix of the linear inequality constraints
        ``aub @ x <= bub``. Default is an empty matrix.
    bub : array_like, shape (m_linear_ub,), optional
        Right-hand side of the linear inequality constraints
        ``aub @ x <= bub``. Default is an empty vector.
    aeq : array_like, shape (m_linear_eq, n), optional
        Coefficient matrix of the linear equality constraints
        ``aeq @ x == beq``. Default is an empty matrix.
    beq : array_like, shape (m_linear_eq,), optional
        Right-hand side of the linear equality constraints
        ``aeq @ x == beq``. Default is an empty vector.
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
    aub : numpy.ndarray, shape (m_linear_ub, n)
        Coefficient matrix of the linear inequality constraints.
    bub : numpy.ndarray, shape (m_linear_ub,)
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
        Number of linear inequality constraints.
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

    def __init__(self, fun, x0, name=None, xl=None, xu=None, aub=None, bub=None, aeq=None, beq=None, cub=None, ceq=None, grad=None, hess=None, jcub=None, jceq=None, hcub=None, hceq=None):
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
        aub : array_like, shape (m_linear_ub, n), optional
            Coefficient matrix of the linear constraints ``aub @ x <= bub``.
        bub : array_like, shape (m_linear_ub,), optional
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

        Raises
        ------
        TypeError
            If an argument received an invalid value.
        ValueError
            If the arguments are inconsistent.
        """

        # Preprocess the objective function.
        self._fun = fun
        if not callable(self._fun):
            raise TypeError('The argument `fun` for problem must be callable.')

        # Preprocess the initial guess.
        self._x0 = _process_1d_array(x0, 'The argument `x0` for problem must be a one-dimensional array.')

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
        if self.aub.shape != (self.m_linear_ub, self.n):
            raise ValueError(f'The argument `aub` for problem must have shape {(self.m_linear_ub, self.n)}.')
        if self.aeq.shape != (self.m_linear_eq, self.n):
            raise ValueError(f'The argument `aeq` for problem must have shape {(self.m_linear_eq, self.n)}.')
        if self.bub.size != self.m_linear_ub:
            raise ValueError(f'The argument `bub` for problem must have size {self.m_linear_ub}.')
        if self.beq.size != self.m_linear_eq:
            raise ValueError(f'The argument `beq` for problem must have size {self.m_linear_eq}.')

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
        `numpy.ndarray`, shape (m_linear_ub, n)
            Coefficient matrix of the linear inequality constraints.
        """
        return np.copy(self._aub) if self._aub is not None else np.empty((0, self.n))

    @property
    def bub(self):
        """
        Right-hand side of the linear constraints ``aub @ x <= bub``.

        Returns
        -------
        `numpy.ndarray`, shape (m_linear_ub,)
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


def _restore_marked_problem(cls, home):
    """What another process gets of the problem of a run: nothing but the mark, by which it refuses to evaluate."""
    instance = object.__new__(cls)
    instance._home = home
    return instance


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
       is ``A.T @ H(x) @ A``. Every other feature leaves them as they are.
       They are never derivatives of the observed values: noise,
       truncation, NaN, a mesh or a custom ``mod_fun``, ``mod_cub`` or
       ``mod_ceq`` do not enter them. They cost no evaluation and record no
       history, and a derivative the problem does not provide stays absent
       (empty). ``benchmark`` passes no derivative to a solver.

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
        # Preprocess the feature.
        self._feature = feature
        if not isinstance(self._feature, Feature):
            raise TypeError('The argument `feature` for featured problem must be an instance of the class Feature.')

        # Preprocess the maximum number of function evaluations.
        self._max_eval = max_eval
        if isinstance(self._max_eval, (float, np.floating)) and float(self._max_eval).is_integer():
            self._max_eval = int(self._max_eval)
        if isinstance(self._max_eval, np.integer):
            self._max_eval = int(self._max_eval)
        if not isinstance(self._max_eval, int):
            raise TypeError('The argument `max_eval` for featured problem must be an integer.')
        if self._max_eval < 1:
            raise ValueError('The argument `max_eval` for featured problem must be positive.')

        # Preprocess the seed.
        self._seed = seed
        if self._seed is not None:
            if isinstance(self._seed, (float, np.floating)) and float(self._seed).is_integer():
                self._seed = int(self._seed)
            if isinstance(self._seed, np.integer):
                self._seed = int(self._seed)
            if not isinstance(self._seed, int):
                raise TypeError('The argument seed must be an integer.')
            if self._seed < 0:
                raise ValueError('The argument seed must be nonnegative.')
            
        # Record the real evaluation numbers.
        self._real_n_eval_fun = 0
        self._real_n_eval_cub = 0
        self._real_n_eval_ceq = 0
        # Whether an evaluation was refused at two times the maximum number of evaluations.
        self._evaluation_limit_reached = False

        # Modify the problem according to the feature.
        self._x0 = self._feature.modifier_x0(self._seed, self._problem)
        self._xl, self._xu = self._feature.modifier_bounds(self._seed, self._problem)
        self._aub, self._bub = self._feature.modifier_linear_ub(self._seed, self._problem)
        self._aeq, self._beq = self._feature.modifier_linear_eq(self._seed, self._problem)

        # The mark by which `benchmark` lets the functions answer its solver only (see `recorded_run`).
        self._home = None
        self._query_lock = QueryLock()

        # Store the histories of the objective function values, nonlinear
        # constraints, and maximum constraint violations.
        self._fun_hist = []
        self._cub_hist = []
        self._ceq_hist = []
        self._maxcv_hist = []
        self._last_fun = np.nan
        self._last_cub = np.nan
        self._last_ceq = np.nan

        self._fun_init, self._maxcv_init = self._evaluate_truth(self._x0)

    def _evaluate_truth(self, x):
        """Evaluate scoring truth at solver coordinates, without recording an oracle call."""
        A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]
        # True means the quantized problem itself is the ground truth. False
        # (and all other features) keeps base truth. Never snap the returned
        # solver point or call self.fun here: bookkeeping must not consume its
        # budget, append a synthetic history entry, or update last-value caches.
        if self._feature.name == 'quantized' and self._feature.options[FeatureOption.GROUND_TRUTH]:
            f = self._feature.modifier_fun(A @ x + b, self._seed, self._problem, self.n_eval_fun)
            cv = self.maxcv(x)
        else:
            f = self._problem.fun(A @ x + b)
            cv = self._problem.maxcv(A @ x + b)
        return f, cv


    def __reduce_ex__(self, protocol):
        if self.__dict__.get('_home') is not None:
            # A solver sends its functions to another process, or copies them. The copy has to refuse
            # every evaluation (see `recorded_run`), so it gets the mark only. The functions of the
            # problem would be useless there, and most of them cannot be pickled.
            return _restore_marked_problem, (type(self), self._home)
        return super().__reduce_ex__(protocol)

    def __new__(cls, problem, feature, max_eval, seed=None):
        # Preprocess the problem.
        if not isinstance(problem, Problem):
            raise TypeError('The argument `problem` for featured problem must be an instance of the class Problem.')

        # Create a new instance of the class `FeaturedProblem` by copying the
        # attributes of the problem passed to the __init__ method.
        instance = super().__new__(cls)
        for k, v in problem.__dict__.items():
            instance.__dict__[k] = v
        return instance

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

    def _refuse_evaluation(self, channel, message):
        """Stop a solver that still evaluates at two times the maximum number of evaluations."""
        # `benchmark` reports a run that ends this way apart from the failures of a solver.
        self._evaluation_limit_reached = True
        # Python takes a StopIteration raised inside `map` for the end of the points: a solver that
        # evaluates `list(map(fun, points))` gets a shorter list, goes on, and would never stop.
        refused = self.__dict__.setdefault('_refused_channels', [])
        if channel in refused:
            raise RuntimeError(message)
        refused.append(channel)
        raise StopIteration(message)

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
        if self._real_n_eval_fun >= 2 * self._max_eval:
            self._refuse_evaluation('fun', f'The number of the objective function evaluations has reached {2 * self._max_eval} (two times the maximum function evaluations).')
        self._real_n_eval_fun += 1

        if self.n_eval_fun >= self._max_eval:
            # If the maximum number of evaluations has been reached, return
            # the last evaluated objective function value.
            return self._last_fun

        # Generate the affine transformation.
        A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified the objective function value according to the feature and return the
        # modified value.
        f, f_true = self._feature._observe_fun(A @ x + b, self._seed, self._problem, self.n_eval_fun)
        self._last_fun = f

        # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
        # truth is f. Otherwise it is the value of the original objective function, which the
        # feature has computed already unless it evaluated the function at another point.
        if self._feature.name == 'quantized' and self._feature.options[FeatureOption.GROUND_TRUTH]:
            f_true = f
        elif f_true is None:
            f_true = super().fun(A @ x + b)

        # We should not store the modified value because the performance of an optimization solver
        # should be measured using the original objective function.
        try:
            maxcv = self.maxcv(x)
        except Exception:
            maxcv = np.nan
        # An evaluation that has outlasted the run by more than the end of the run waits is not recorded.
        refuse_unrecorded_evaluation(self)
        self._fun_hist.append(f_true)
        self._maxcv_hist.append(maxcv)

        return f

    @recorded_query
    def cub(self, x, record_hist=True):
        """
        Evaluate the nonlinear constraints ``cub(x) <= 0``.

        Parameters
        ----------
        x : array_like, shape (n,)
            Point at which to evaluate the nonlinear inequality constraints.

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
        if self._real_n_eval_cub >= 2 * self._max_eval:
            self._refuse_evaluation('cub', f'The number of the nonlinear inequality constraint evaluations has reached {2 * self._max_eval} (two times the maximum function evaluations).')
        self._real_n_eval_cub += 1

        if self.n_eval_cub >= self._max_eval:
            # If the maximum number of evaluations has been reached, return
            # the last evaluated nonlinear inequality constraints.
            return self._last_cub

        # Generate the affine transformation.
        A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified nonlinear inequality constraints and store the results.
        c, c_true = self._feature._observe_cub(A @ x + b, self._seed, self._problem, len(self._cub_hist))
        self._last_cub = c

        # Record the history of the nonlinear inequality constraints only when `record_hist` is true.
        if record_hist:
            # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
            # truth is c. Otherwise it is the value of the original constraints, as for the objective.
            if self._feature.name == 'quantized' and self._feature.options[FeatureOption.GROUND_TRUTH]:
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
        if self._real_n_eval_ceq >= 2 * self._max_eval:
            self._refuse_evaluation('ceq', f'The number of the nonlinear equality constraint evaluations has reached {2 * self._max_eval} (two times the maximum function evaluations).')
        self._real_n_eval_ceq += 1

        if self.n_eval_ceq >= self._max_eval:
            # If the maximum number of evaluations has been reached, return
            # the last evaluated nonlinear equality constraints.
            return self._last_ceq

        # Generate the affine transformation.
        A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]

        # Evaluate the modified nonlinear equality constraints and store the results.
        c, c_true = self._feature._observe_ceq(A @ x + b, self._seed, self._problem, len(self._ceq_hist))
        self._last_ceq = c

        # Record the history of the nonlinear equality constraints only when `record_hist` is true.
        if record_hist:
            # If the feature is 'quantized' and the option ``ground_truth'' is set to true, the
            # truth is c. Otherwise it is the value of the original constraints, as for the objective.
            if self._feature.name == 'quantized' and self._feature.options[FeatureOption.GROUND_TRUTH]:
                c_true = c
            elif c_true is None:
                c_true = super().ceq(A @ x + b)
            self._ceq_hist.append(c_true)

        return c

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

        # If the Feature is ``quantized'' and the option ``ground_truth'' is set to true, we should
        # use the modified constraint violation.
        if self._feature.name == 'quantized' and self._feature.options[FeatureOption.GROUND_TRUTH]:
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
                cub = self._feature.modifier_cub(x, self._seed, self._problem, self.n_eval_cub)
                cv_nonlinear = np.max(cub, initial=0.0)
            else:
                cv_nonlinear = 0.0
            if self.m_nonlinear_eq > 0:
                ceq = self._feature.modifier_ceq(x, self._seed, self._problem, self.n_eval_ceq)
                cv_nonlinear = np.max(np.abs(ceq), initial=cv_nonlinear)
            cv = np.max([cv_bounds, cv_linear, cv_nonlinear])
            return cv
        else:
            # Generate the affine transformation.
            A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]
            return self._problem.maxcv(A @ x + b)
        
    # The derivatives of the original problem with respect to the variables the solver works
    # in. A feature that changes the variables by x = A @ y + b (see the notes of the class)
    # needs the chain rule; the inherited methods evaluated the callbacks of the original
    # problem at the point of the solver, which is not a derivative of `fun`, `cub` or `ceq`.

    def _changes_variables(self):
        return self._feature.name in (FeatureName.PERMUTED, FeatureName.LINEARLY_TRANSFORMED) or (
            self._feature.name == FeatureName.CUSTOM and FeatureOption.MOD_AFFINE in self._feature.options)

    def _original_point(self, x, method):
        x = _process_1d_array(x, f'The argument `x` for method `{method}` in problem must be a one-dimensional array.')
        if x.size != self.n:
            raise ValueError(f'The argument `x` for method `{method}` in problem must have size {self.n}.')
        A, b = self._feature.modifier_affine(self._seed, self._problem)[:2]
        return A, A @ x + b

    def grad(self, x):
        if not self._changes_variables():
            return super().grad(x)
        A, point = self._original_point(x, 'grad')
        g = self._problem.grad(point)
        return A.T @ g if g.size else g

    def hess(self, x):
        if not self._changes_variables():
            return super().hess(x)
        A, point = self._original_point(x, 'hess')
        h = self._problem.hess(point)
        return A.T @ h @ A if h.size else h

    def jcub(self, x):
        if not self._changes_variables():
            return super().jcub(x)
        A, point = self._original_point(x, 'jcub')
        j = self._problem.jcub(point)
        return j @ A if j.size else j

    def jceq(self, x):
        if not self._changes_variables():
            return super().jceq(x)
        A, point = self._original_point(x, 'jceq')
        j = self._problem.jceq(point)
        return j @ A if j.size else j

    def hcub(self, x):
        if not self._changes_variables():
            return super().hcub(x)
        A, point = self._original_point(x, 'hcub')
        return [A.T @ h @ A if h.size else h for h in self._problem.hcub(point)]

    def hceq(self, x):
        if not self._changes_variables():
            return super().hceq(x)
        A, point = self._original_point(x, 'hceq')
        return [A.T @ h @ A if h.size else h for h in self._problem.hceq(point)]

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
    x = np.atleast_2d(x).astype(float)
    if x.ndim != 2:
        raise ValueError(message)
    return x
