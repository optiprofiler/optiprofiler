function [solver_scores, profile_scores, curves] = benchmark(varargin)
%BENCHMARK creates multiple profiles for benchmarking optimization solvers on a
%   set of problems with different features.
%
%   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Signatures:
%
%   SOLVER_SCORES = BENCHMARK(SOLVERS) creates performance profiles, data
%   profiles, and log-ratio profiles for the given SOLVERS on the default
%   unconstrained problem set, returning SOLVER_SCORES based on the profiles.
%   SOLVERS is a cell array of at least two function handles. We require
%   SOLVERS to accept specified inputs and return specified outputs. Details
%   can be found in the following 'Cautions' part.
%
%   SOLVER_SCORES = BENCHMARK(SOLVERS, OPTIONS) creates profiles for the given
%   SOLVERS with options specified in the struct OPTIONS. See 'Options' part
%   for more details.
%
%   SOLVER_SCORES = BENCHMARK(OPTIONS) creates profiles with options specified
%   in the struct OPTIONS. Note that the struct OPTIONS should at least contain
%   the option `load` with the value 'latest' or a time stamp of an experiment
%   in the format of 'yyyyMMdd_HHmmss', optionally followed by a collision
%   suffix such as '_001'. In this case, we will load the data
%   from the specified experiment and draw the profiles.
%
%   [SOLVER_SCORES, PROFILE_SCORES] = BENCHMARK(...) returns a 4D tensor
%   PROFILE_SCORES containing scores for all profiles. See `score_fun` in
%   'Options' part for more details.
%
%   [SOLVER_SCORES, PROFILE_SCORES, CURVES] = BENCHMARK(...) returns a cell
%   array CURVES containing the curves of all the profiles. A profile at a
%   tolerance no solver meets keeps empty cells in place of its curves.
%
%   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Cautions:
%
%   1. Each solver in SOLVERS should accept corresponding signature(s)
%      depending on the test suite you choose:
%
%       - for an unconstrained problem::
%
%           x = solver(fun, x0),
%
%         where `fun` is a function handle of the objective function accepting
%         a column vector and returning a real number, and `x0` is the initial
%         guess which is a column vector;
%       - for a bound-constrained problem::
%
%           x = solver(fun, x0, xl, xu),
%
%         where `xl` and `xu` are the lower and upper bounds of the variables
%         which are column vectors (they can contain Inf or -Inf);
%       - for a linearly constrained problem::
%
%           x = solver(fun, x0, xl, xu, aub, bub, aeq, beq);
%
%         where `aub` and `aeq` are the matrices of the linear inequality and
%         equality constraints, and `bub` and `beq` are the vectors of the
%         linear inequality and equality constraints;
%       - for a nonlinearly constrained problem::
%
%           x = solver(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq),
%
%         where `cub` and `ceq` are the functions of the nonlinear inequality
%         and equality constraints accepting a column vector and returning a
%         column vector.
%
%   2. The log-ratio profiles are available only when there are exactly two 
%      solvers. For more information of performance and data profiles, see
%      [1]_, [2]_, [5]_. For that of log-ratio profiles, see [4]_, [6]_.
%
%   3. A solver must call `fun`, `cub` and `ceq` in the process in which it was
%      called, because every call is recorded. A call from a worker of a
%      parallel pool (`parfor`, `parfeval`, or an option such as `UseParallel`)
%      is refused, and the run counts as failed. Use the option `n_jobs` to use
%      several processors.
%
%   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Options:
%
%   Options should be specified in a struct. The following are the available
%   fields of the struct:
%
%       1. Options for experiments, profiles, and plots:
%
%       - n_runs: a positive integer giving the retained run-axis width for
%         the primary experiment. It belongs to benchmark, not Feature or an
%         individual stage. Explicit []/NaN/Inf/zero are invalid. If omitted,
%         any randomized solver selects 5; otherwise the maximum literal
%         feature hint is used (identity 1). Perturbed_x0, permuted,
%         linearly_transformed (including rotated=false), random_nan and
%         stochastic noisy/truncated have hint 5; the other cases, including
%         custom, have hint 1. A deterministic solver on a deterministic
%         feature runs once and its results are copied to the retained slots.
%         The optional run_plain reference always has one run per solver.
%
%       - bar_colors: two different colors for the bars of two solvers in the
%         log-ratio profiles. It can be a cell array of short names of colors
%         ('r', 'g', 'b', 'c', 'm', 'y', 'k') or a 2-by-3 matrix with each row
%         being a RGB triplet. Default is set to the first two colors in the
%         `line_colors` option. The bars cycle through the given colors, so
%         with a single color both solvers' bars use it.
%       - benchmark_id: the identifier of the test. It is used to create the
%         specific directory to store the results. Default is 'out' if the
%         option `load` is not provided, otherwise default is '.'.
%       - draw_hist_plots: whether or how to draw the history plots of all the
%         problems. It can be either 'none', 'sequential', or 'parallel'. If it
%         is 'none', we will not draw the history plots. If it is 'parallel',
%         we will draw the history plots at the same time as the solvers are
%         solving the problems. If it is 'sequential', we will draw the history
%         plots after all the problems are solved. For each problem, the
%         original combined history plot is saved as `PROBLEM.pdf`; raw-only
%         and cumulative-minimum-only plots are saved under the `raw` and
%         `cummin` subfolders. Default is 'parallel' (as in Python). A load
%         solves nothing and draws the history plots after loading
%         ('sequential' unless 'none' is given); with `score_only` no history
%         plot is drawn.
%       - errorbar_type: the type of the uncertainty interval that can be
%         either 'minmax' or 'meanstd'. When `n_runs` is greater than 1, we run
%         several times of the experiments and get average curves and
%         uncertainty intervals. Default is 'minmax', meaning that the band
%         goes from the pointwise minimum to the pointwise maximum of the
%         curves of the runs; 'meanstd' gives the mean plus or minus one
%         standard deviation (clipped to [0, 1] for the profiles).
%       - feature_stamp: the stamp of the feature with the given options. It is
%         used to create the specific directory to store the results. Default
%         is generated from the feature and its options, for example
%         'noisy_0.001_mixed_gaussian' for the default 'noisy' feature.
%       - hist_aggregation: the aggregation method we use to reduce the number
%         of points in the history plots. It can be 'min', 'mean', or 'max'.
%         Default is 'min'.
%       - line_colors: the colors of the lines in the plots. It can be a cell
%         array of short names of colors ('r', 'g', 'b', 'c', 'm', 'y', 'k') or
%         a matrix with each row being a RGB triplet. Default line colors are
%         those of the palette named "gem" (see MATLAB documentation for
%         'colororder'). Note that if the number of solvers is greater than the
%         number of colors, we will cycle through the colors.
%       - line_styles: the styles of the lines in the plots. It can be a cell
%         array of chars that are the combinations of line styles ('-', '-.',
%         '--', ':') and markers ('o', '+', '*', '.', 'x', 's', 'd', '^', 'v',
%         '>', '<', 'p', 'h'). Default line style order is {'-', '-.', '--',
%         ':'}. Note that if the number of solvers is greater than the number
%         of line styles, we will cycle through the styles.
%       - line_widths: the widths of the lines in the plots. It should be a
%         positive scalar or a vector. Default is 1.5. Note that if the number
%         of solvers is greater than the number of line widths, we will cycle
%         through the widths.
%       - load: loading the stored data from a completed experiment and draw
%         profiles. It can be either 'latest' or a time stamp of an experiment
%         in the format of 'yyyyMMdd_HHmmss', optionally followed by a
%         collision suffix such as '_001'. No default. The experiment is
%         searched for in the current working directory joined with
%         benchmark_id (up to five levels of subdirectories), not in savepath.
%         The summary title, the README and the log name the feature of the
%         loaded experiment, unless feature_name gives another name; a warning
%         is issued when that name differs from the saved feature.
%       - max_eval_factor: the factor multiplied to each problem's dimension to
%         get the maximum number of evaluations for each problem. Default is
%         500. Only the evaluations within this budget are recorded and used
%         by the profiles. Reaching the budget does not stop a solver: a
%         further evaluation returns the last value obtained within the
%         budget. A solver that still evaluates after two times the budget is
%         stopped by an error raised from the objective or constraint
%         function. Unless the solver handles that error and returns a point,
%         the run then has no output: its history stands, the initial point is
%         recorded in place of the output, and the run never passes the
%         output-based test. test_log/report.txt lists the runs stopped in
%         this way apart from the runs in which the solver failed by itself.
%       - max_tol_order: the maximum order of the tolerance. In any profile
%         (performance profiles, data profiles, and log-ratio profiles), we
%         need to set a group of 'tolerances' to define the convergence test of
%         the solvers. (Details can be found in the references.) We will set
%         the tolerances as `10^(-1:-1:-max_tol_order)`. Default is 10.
%       - merit_fun: the merit function to measure the quality of a point using
%         the objective function value and the maximum constraint violation.
%         It should be a function handle as follows:
%         ``(fun_value, maxcv_value, maxcv_init) -> merit_value``,
%         where `fun_value` is the objective function value, `maxcv_value` is
%         the maximum constraint violation, and `maxcv_init` is the maximum
%         constraint violation at the initial guess. The default merit function
%         varphi(x) is defined by the objective function f(x) and the maximum
%         constraint violation v(x) as::
%
%           varphi(x) = f(x)                        if v(x) <= v1
%           varphi(x) = f(x) + 1e5 * (v(x) - v1)    if v1 < v(x) <= v2
%           varphi(x) = Inf                         if v(x) > v2
%
%         where v1 = min(0.01, 1e-10 * max(1, v0)), v2 = max(0.1, 2 * v0),
%         and v0 is the maximum constraint violation at the initial guess.
%         NaN objective or constraint values are invalid evaluations, even
%         if a custom merit returns a finite value. Runs with undefined initial
%         values, including a merit value of NaN at the initial guess, are not
%         declared passing. Otherwise, if varphi(x_0) is +Inf,
%         the existing degenerate-test convention accepts valid evaluations;
%         if it is -Inf, only a merit value of -Inf passes. Both cases are
%         listed in test_log/report.txt. In output-based profiles, an output
%         obtained without any evaluation counts as one evaluation. A run whose
%         solver raised an error or returned nothing has no output: the initial
%         point is recorded in its place, the run is listed in
%         test_log/report.txt and it never passes the output-based test,
%         whatever the target, while its history-based results stand. A solver
%         that returns the initial point itself is not such a run. With
%         problem, the score of a run whose initial merit is not finite is
%         NaN (the relative decrease is undefined), whereas the profiles
%         apply the +Inf convention.
%       - n_jobs: the number of parallel jobs to run the test. Default is a
%         conservative number of workers, chosen as about half of the
%         available workers (at least 2 when more than one worker is
%         available). If no parallel pool is open, it is at most one for each
%         2 GB of available memory where the system tells it (on Linux and
%         Windows), because a worker takes almost as much. With `n_jobs`
%         equal to 1 the problems are solved sequentially and the Parallel
%         Computing Toolbox is not used. When the toolbox is not installed, or
%         cannot be used (for example because no licence can be checked out),
%         the problems are solved sequentially as well, with a warning.
%       - normalized_scores: whether to normalize the scores of the solvers by
%         the maximum score of the solvers. Default is true.
%       - project_x0: whether to project the initial point to the feasible set.
%         Default is false. The projection is exact for bound constraints.
%         Otherwise it is computed numerically (here by lsqr, lsqlin or
%         fmincon, in the Python version by SciPy), to the accuracy of the
%         routine used: for linear constraints the projected points of the
%         two versions agree to about 1e-13, for nonlinear constraints only to
%         about 1e-9 to 1e-8, and the runs that start from them can differ
%         between the two versions accordingly. lsqlin and fmincon belong to
%         the Optimization Toolbox: where they cannot be used (the toolbox is
%         missing or its licence unavailable), the solvers start from the
%         initial points of the problems, and a warning names the problems.
%       - run_plain: whether to run an extra experiment with the 'plain'
%         feature. Default is false.
%       - savepath: the path to store the results. Default is 'pwd', the
%         current working directory. It does not affect where load searches.
%         Saving without the Java Virtual Machine (JVM) is supported on
%         macOS/Linux. If native figures are unavailable, SVG charts and an
%         HTML summary replace PDF/FIG output. Windows saving requires the JVM.
%       - report_path: optional char/string path for the machine-readable
%         evaluation report (schema identifier optiprofiler.eval_report/2, with
%         its plot_data companion beside it).
%         Also writes <report-stem>.plot_data.json next to the main report.
%         Empty means no report. Neither target is ever overwritten by a new
%         invocation. Reporting in score_only prepares numeric plot data but
%         does not enable figures or raw-data saving. The main report hashes
%         its companion; without JVM, SHA256 uses sha256sum or shasum. If no
%         hash tool is available, the pair is marked partial (unverified).
%       - plot_options: scalar struct of native MATLAB graphics property
%         structs, grouped by figure, axes, xaxis, yaxis, xlabel, ylabel,
%         title, text, line, and legend. For example:
%         struct('xlabel',struct('FontSize',18),'legend',struct('FontSize',14)).
%         Properties override drawing defaults at export for profiles,
%         summaries, and histories, including on load. Scores and source data
%         are unchanged. Property names, the values of the non-figure groups
%         and the figure Position, OuterPosition, InnerPosition,
%         PaperPosition, PaperSize, Color and Name are checked before solvers
%         execute; other figure values use the installed MATLAB graphics
%         API's validation at render time, and an error there closes the
%         figures of the call. Portable SVG/HTML fallback keeps its own style
%         and does not apply native graphics properties. Default is an empty
%         struct.
%       - score_fun: the scoring function to calculate the scores of the
%         solvers. It should be a function handle as follows:
%         ``profile_scores -> solver_scores``,
%         where `profile_scores` is a 4D tensor containing scores for all
%         profiles. The first dimension of `profile_scores` corresponds to the
%         index of the solver, the second corresponds to the index of tolerance
%         starting from 1, the third represents history-based or output-based
%         profiles, and the fourth represents performance profiles, data
%         profiles, or log-ratio profiles. A history-based or output-based
%         profile at a tolerance no solver meets has no curve and scores 0 for
%         every solver. It must return one real score per
%         solver: a row or column vector of length n_solvers (an array whose
%         n_solvers values lie along one dimension becomes a column). Any
%         other size, or a non-numeric, logical or complex result, raises an
%         error before any score is reported; the saved experiment remains
%         loadable. The default scoring function takes the average of the
%         history-based performance profiles under all the tolerances.
%       - score_only: whether to only calculate the scores of the solvers
%         without drawing the profiles and saving the data. Default is false.
%       - score_weight_fun: the weight function to calculate the scores of the
%         solvers in the performance and data profiles. It should be a function
%         handle representing a nonnegative function in R^+. The score of a
%         profile is the integral of the profile times this function over the
%         plotted range of the x-axis, in the plotted coordinate (the
%         logarithmic one with `semilogx`). The function is evaluated at many
%         points at once and must accept an array; a negative value is an
%         error. A constant weight is integrated exactly. Any other weight is
%         integrated on each interval where the profile is constant by a
%         composite Simpson rule, refined until its estimated relative error
%         is below 1e-10, with at most 4096 panels per interval (a jump of the
%         weight inside an interval then leaves an error of at most the jump
%         times the length of a panel). Default is 1.
%       - seed: the seed of the random number generator. Default is 0.
%       - semilogx: whether to use the semilogx scale during plotting profiles
%         (performance profiles and data profiles). For data profiles, the
%         plotted coordinate is `log2(1 + n_eval / (n + 1))` but tick labels
%         are displayed in the original `n_eval / (n + 1)` units, typically
%         `0, 1, 2, 4, ...`. Default is true.
%       - silent: whether to suppress the information about the progress.
%         With true, no progress information is printed, also when loading
%         saved results, and `solver_verbose` is 0; test_log/log.txt, which
%         records what is printed, receives none either. Default is false.
%       - solver_isrand: whether each solver is randomized. Default is false
%         for every solver. If one of them is true and `n_runs` is not given,
%         5 runs are used.
%       - solver_names: the names of the solvers, all different. Default is the
%         names of the function handles in `solvers`. With `load`, the names of
%         the loaded experiment are the default, and other names given here
%         rename the solvers in the whole new experiment (folder name, figures,
%         report.txt and the saved data, so that a later load of the new
%         experiment shows them too); the names under which the solvers were
%         run are then listed in report.txt as source solver names and kept in
%         the saved data as `source_solver_names`.
%       - solver_verbose: the level of the verbosity of the solvers. `0` means
%         no verbosity, `1` means some verbosity, and `2` means full verbosity.
%         With `silent` true the level is 0, so nothing of a solver is printed,
%         and a level of 1 or 2 is replaced with a warning; a failing solver is
%         still recorded in report.txt and the machine-readable report.
%         Default is 1.
%       - solvers_to_load: the indices of the solvers to load when the `load`
%         option is provided. It can be a vector of different integers selected
%         from 1 to the total number of solvers of the loading experiment. At
%         least two indices should be provided. The solvers are loaded in the
%         order given. Default is all the solvers.
%       - summarize_data_profiles: whether to add all the data profiles to the
%         summary PDF. Default is true.
%       - summarize_log_ratio_profiles: whether to add all the log-ratio
%         profiles to the summary PDF. Default is false.
%       - summarize_output_based_profiles: whether to add all the output-based
%         profiles of the selected profiles to the summary PDF. Default is
%         true.
%       - summarize_performance_profiles: whether to add all the performance
%         profiles to the summary PDF. Default is true.
%       - xlabel_data_profile: the label of the x-axis of the data profiles.
%         Default is 'Number of simplex gradients'.
%         Note: the 'Interpreter' property is set to 'latex', so LaTeX
%         formatting is supported. The same applies to the options
%         `xlabel_log_ratio_profile`, `xlabel_performance_profile`,
%         `ylabel_data_profile`, `ylabel_log_ratio_profile`, and
%         `ylabel_performance_profile`. The text of the x-axis labels is passed
%         to the LaTeX interpreter verbatim, so write `\%` for a percent sign:
%         a bare `%` is invalid syntax, and the figure shows the raw text
%         without a warning.
%       - xlabel_log_ratio_profile: the label of the x-axis of the log-ratio
%         profiles. Default is 'Problem'.
%       - xlabel_performance_profile: the label of the x-axis of the
%         performance profiles. Default is 'Performance ratio'.
%       - ylabel_data_profile: the label of the y-axis of the data profiles.
%         Default is 'Data profiles ($\\mathrm{tol} = %s$)', where `%s` will be
%         replaced by the current tolerance in LaTeX format. You can also use
%         `%s` in your custom label, and it will be replaced accordingly. Keep
%         `%s` inside `$...$`, as the defaults do, because the tolerance is
%         LaTeX math: outside math mode the figure shows the raw text without
%         a warning. The same applies to the options
%         `ylabel_log_ratio_profile` and `ylabel_performance_profile`. Only
%         `%s` is a placeholder: `%%` and any other `%` give a literal percent
%         sign, escaped automatically for the LaTeX interpreter, and `\%` is
%         kept as written. As in earlier versions, `\\` gives `\`. Every other
%         character is kept as written, for example `\alpha`.
%       - ylabel_log_ratio_profile: the label of the y-axis of the log-ratio
%         profiles. Default is 'Log-ratio profiles ($\\mathrm{tol} = %s$)',
%         where `%s` will be replaced by the current tolerance in LaTeX format.
%       - ylabel_performance_profile: the label of the y-axis of the
%         performance profiles. Default is
%         'Performance profiles ($\\mathrm{tol} = %s$)', where `%s` will be
%         replaced by the current tolerance in LaTeX format.
%
%       2. Options for features:
%
%       - feature_name: shorthand for one or more features, for example
%         'noisy+perturbed_x0'. Stages apply left to right and may repeat;
%         plain entries are validated before being removed. The atomic names are
%         'plain', 'perturbed_x0', 'noisy', 'truncated', 'permuted',
%         'linearly_transformed', 'random_nan', 'unrelaxable_constraints',
%         'nonquantifiable_constraints', 'quantized', and 'custom'. Default is
%         'plain'. Flat local options below broadcast to matching stages.
%       - feature: a reusable Feature, a scalar stage struct with fields name
%         and options, or a nonempty cell of atomic names/stage structs. This
%         route supports independent options for each occurrence. It cannot
%         be combined with feature_name, flat local options, or load. A bare
%         shorthand string belongs in feature_name, not feature. Example::
%
%           opts.feature = {struct('name','noisy','options',struct('noise_level',0.01)), ...
%                           struct('name','noisy','options',struct('noise_level',0.1))};
%           opts.n_runs = 3;
%
%       - distribution: the distribution of perturbation in 'perturbed_x0'
%         feature or random noise in 'noisy' feature. It should be either a
%         string (or char), or a function handle
%         ``(random_stream, dimension) -> random vector``,
%         accepting a random_stream and the dimension of a problem and
%         returning a random vector with the given dimension. In 'perturbed_x0'
%         case, the char should be either 'spherical' or 'gaussian' (default is
%         'spherical'). In 'noisy' case, the char should be either 'gaussian'
%         or 'uniform' (default is 'gaussian'), and the function handle should
%         accept a random stream and output size.
%       - perturbation_level: the magnitude of the perturbation to the initial
%         guess in the 'perturbed_x0' feature. Default is 1e-3.
%       - noise_level: the magnitude of the noise in the 'noisy' feature.
%         Default is 1e-3.
%       - noise_type: the type of the noise in the 'noisy' features. It should
%         be either 'absolute', 'relative', or 'mixed'. Default is 'mixed'.
%       - noise_mode: the mode of the noise in the 'noisy' feature. It should
%         be either 'random' or 'deterministic'. Default is 'random'. When it
%         is 'deterministic', its run-count hint is 1; the experiment-level
%         n_runs precedence still applies to all stages and solvers.
%       - noise_map: the deterministic scalar noise map in the 'noisy' feature.
%         It should be either 'chebyshev' or a function handle
%         ``x -> noise``,
%         accepting the evaluation point and returning a real scalar. It is
%         used only when noise_mode is 'deterministic'. Default is 'chebyshev'.
%         The built-in 'chebyshev' map follows the deterministic noise model
%         in Moré and Wild [5].
%       - significant_digits: the number of significant digits in the
%         'truncated' feature. Default is 6.
%       - perturbed_trailing_digits: whether we will randomize the trailing
%         digits of the objective function value in the 'truncated' feature.
%         Default is false.
%       - rotated: whether to use a random or given rotation matrix to rotate
%         the coordinates of a problem in the 'linearly_transformed' feature.
%         Default is true.
%       - condition_factor: the scaling factor of the condition number of the
%         linear transformation in the 'linearly_transformed' feature. More
%         specifically, the condition number of the linear transformation will
%         be 2 ^ sqrt(condition_factor * n / 2) for dimension n >= 2.
%         In dimension 1 it is 1, and the variable is multiplied by
%         2 ^ sqrt(condition_factor / 8). Default is 0.
%       - nan_rate: the probability that the evaluation of the objective
%         function will return NaN in the 'random_nan' feature. Default is
%         0.05.
%       - unrelaxable_bounds: whether the bound constraints are unrelaxable or
%         not in the 'unrelaxable_constraints' feature. Default is true.
%       - unrelaxable_linear_constraints: whether the linear constraints are
%         unrelaxable or not in the 'unrelaxable_constraints' feature. Default
%         is false.
%       - unrelaxable_nonlinear_constraints: whether the nonlinear constraints
%         are unrelaxable or not in the 'unrelaxable_constraints' feature.
%         Default is false.
%       - mesh_size: the size of the mesh in the 'quantized' feature. Each
%         coordinate of a point is moved to the nearest multiple of the mesh
%         size; a coordinate half way between two of them goes to the one
%         farther from zero, as in Python. Default is 1e-3.
%       - mesh_type: the type of the mesh in the 'quantized' feature. It should
%         be either 'absolute' or 'relative'. Default is 'absolute'.
%       - ground_truth: whether the featured problem is the ground truth or not
%         in the 'quantized' feature. Default is true.
%       - mod_x0: the modifier function to modify the initial guess in the 
%         'custom' feature. It should be a function handle as follows:
%         ``(random_stream, problem) -> modified_x0``,
%         where `problem` is an instance of the class Problem, and
%         `modified_x0` is the modified initial guess. No default.
%       - mod_affine: the modifier function to generate the affine
%         transformation applied to the variables in the 'custom' feature. It
%         should be a function handle as follows:
%         ``(random_stream, problem) -> (A, b, inv)``,
%         where `problem` is an instance of the class Problem, `A` is the
%         matrix of the affine transformation, `b` is the vector of the affine
%         transformation, and `inv` is a candidate inverse of `A`. No default.
%         The function is asked once per problem and seed, and the initial
%         point, the bounds, the linear constraints and every evaluation use
%         that one answer. The triple is validated when the problem is built,
%         and an error is raised unless the arrays are real, finite and of
%         matching sizes, ``norm(abs(inv) * abs(A), inf) < 1 / eps``, and both
%         inverse residuals pass the finite-precision check
%         ``norm(max(abs(A * inv - eye(n)) - 64 * n * eps * abs(A) * abs(inv), 0), 'fro') <= 1e-8 * n``
%         and the same for ``inv * A``. Here `eps` is double-precision machine
%         epsilon; these matrix-test quantities must be finite. Independently,
%         rows then columns of `A` are scaled by powers of two to form `E` without losing
%         entries, and ``rcond(E) > eps`` is required. These numerical checks
%         are not a proof that `inv` is an exact inverse. Inputs are converted
%         to double precision before validation and use. If `A` is exactly
%         diagonal and ``diag(inv)`` is its reciprocal to roundoff, the bounds
%         stay bounds; otherwise every finite bound is posed as a linear
%         constraint, so an off-diagonal entry of `A` is never ignored, however
%         small. Transport
%         rejects finite bounds, coefficients or right-hand sides becoming
%         non-finite, nonzero scaled bounds below `realmin`, and row or
%         right-hand-side entries whose sum of absolute nonzero product terms
%         lies below it. A strict original bound interval must not collapse
%         after translation or diagonal scaling.
%         These are stage-local safeguards, not an exact transport certificate.
%         Unless `mod_x0` is supplied, a finite original `x0` uses
%         ``y = inv * (x0 - b)`` unchanged only if `y`, its mapped point and
%         the rounding allowance are finite, and ``abs(A * y + b - x0)`` is
%         at most both ``64 * n * eps * (abs(A) * abs(y) + abs(b) + abs(x0))``
%         and ``sqrt(eps) * min(abs(x0), abs(x0 - b))``, componentwise.
%         There is no absolute floor: an error at a zero coordinate of either
%         `x0` or ``x0 - b`` triggers a solve. Both scales are checked so a
%         large coordinate origin cannot hide error in a small centered value.
%         If either check fails,
%         ``A * y = x0 - b`` is solved independently and the solved point is
%         checked for finiteness and the rounding allowance only; failure
%         raises an initial-point error. The extra local threshold triggers a
%         solve instead of trusting the inverse candidate; it is not a bound
%         on the final forward error. Even an honestly computed inverse may
%         trigger a solve, for example when a custom rotation mixes small and large
%         coordinates.
%         Intrinsic conditioning or mixed coordinate scales can cause forward
%         drift even after solving. Initial truth evaluation uses the posed
%         start; the existing single-stage fallback retries the original
%         initial point when an evaluation returns an empty result. Thus
%         `fun_init` and `maxcv_init` do not certify recovery of an originally
%         feasible point.
%         Since `mod_linear_ub` and
%         `mod_linear_eq` replace linear constraints, they are refused if
%         they would remove generated bound rows, unless `mod_bounds` also
%         takes ownership of the bounds. Derivatives follow the same map by
%         the chain rule (see FeaturedProblem). Construction checks do not
%         recompute initial points or histories in previously saved experiments
%         or built objects; loading is not a migration of old results.
%       - mod_bounds: the modifier function to modify the bound constraints in
%         the 'custom' feature. It should be a function handle as follows:
%         ``(random_stream, problem) -> (modified_xl, modified_xu)``,
%         where `problem` is an instance of the class Problem, `modified_xl` is
%         the modified lower bound, and `modified_xu` is the modified upper
%         bound. No default. A supplied modifier replaces its own component
%         verbatim, and `mod_bounds` replaces the bounds. Together with a
%         `mod_affine` under which the bounds stay bounds, the bounds of the
%         problem are therefore replaced; under any other `mod_affine` they
%         are not re-added as generated rows. Explicit linear constraints are
%         still transported. The
%         truth always scores the bounds of the problem, and the reference of
%         the problem is unknown after any `mod_bounds`.
%       - mod_linear_ub: the modifier function to modify the linear inequality
%         constraints in the 'custom' feature. It should be a function handle
%         as follows:
%         ``(random_stream, problem) -> (modified_aub, modified_bub)``,
%         where `problem` is an instance of the class Problem, `modified_aub`
%         is the modified matrix of the linear inequality constraints, and
%         `modified_bub` is the modified vector of the linear inequality
%         constraints. No default.
%       - mod_linear_eq: the modifier function to modify the linear equality
%         constraints in the 'custom' feature. It should be a function handle
%         as follows:
%         ``(random_stream, problem) -> (modified_aeq, modified_beq)``,
%         where `problem` is an instance of the class Problem, `modified_aeq`
%         is the modified matrix of the linear equality constraints, and
%         `modified_beq` is the modified vector of the linear equality
%         constraints. No default.
%       - mod_fun: the modifier function to modify the objective function in
%         the 'custom' feature. It should be a function handle as follows:
%         ``(x, random_stream, problem) -> modified_fun``,
%         where `x` is the evaluation point, `problem` is an instance of the
%         class Problem, and `modified_fun` is the modified objective function
%         value. No default.
%       - mod_cub: the modifier function to modify the nonlinear inequality
%         constraints in the 'custom' feature. It should be a function handle
%         as follows:
%         ``(x, random_stream, problem) -> modified_cub``,
%         where x is the evaluation point, `problem` is an instance of the
%         class Problem, and `modified_cub` is the modified vector of the
%         nonlinear inequality constraints. No default.
%       - mod_ceq: the modifier function to modify the nonlinear equality
%         constraints in the 'custom' feature. It should be a function handle
%         as follows:
%         ``(x, random_stream, problem) -> modified_ceq``,
%         where x is the evaluation point, `problem` is an instance of the
%         class Problem, and `modified_ceq` is the modified vector of the
%         nonlinear equality constraints. No default.
%
%       3. Options for problems:
%
%       Options in this part are used to select problems for benchmarking.
%       First select which problem libraries to use based on the `plibs`
%       option. Then select problems from these libraries according to the
%       given options (`problem_names`, `ptype`, `mindim`, `maxdim`, `minb`,
%       `maxb`, `minlcon`, `maxlcon`, `minnlcon`, `maxnlcon`, `mincon`,
%       `maxcon`, and `excludelist`).
%
%       Following is the list of available options:
%
%       - plibs: the problem libraries to be used. It should be a cell array of
%         strings or chars, or a string array, naming registered libraries.
%         The bundled choices
%         are 's2mpj' and 'custom'; setup can register the optional
%         'matcutest' and 'solar' adapters. Default setting is 's2mpj'.
%       - ptype: the type of the problems to be selected. It should be a string
%         or char consisting of any combination of 'u' (unconstrained), 'b'
%         (bound constrained), 'l' (linearly constrained), and 'n' (nonlinearly
%         constrained), such as 'b', 'ul', 'ubn'. Default is 'u'.
%       - mindim: the minimum dimension of the problems to be selected. It must
%         be a finite integer greater than or equal to 1. Default is 1.
%       - maxdim: the maximum dimension of the problems to be selected. It must
%         be an integer greater than or equal to 1, or Inf. Inf means no upper
%         dimension limit. Default is mindim + 1.
%       - minb: the minimum number of bound constraints of the problems to be
%         selected. It must be a finite integer greater than or equal to 0.
%         Default is 0.
%       - maxb: the maximum number of bound constraints of the problems to be
%         selected. It must be an integer greater than or equal to 0, or Inf.
%         Inf means no upper bound-constraint limit. Default is minb + 10.
%       - minlcon: the minimum number of linear constraints of the problems to
%         be selected. It must be a finite integer greater than or equal to 0.
%         Default is 0.
%       - maxlcon: the maximum number of linear constraints of the problems to
%         be selected. It must be an integer greater than or equal to 0, or Inf.
%         Inf means no upper linear-constraint limit. Default is minlcon + 10.
%       - minnlcon: the minimum number of nonlinear constraints of the problems
%         to be selected. It must be a finite integer greater than or equal to
%         0. Default is 0.
%       - maxnlcon: the maximum number of nonlinear constraints of the problems
%         to be selected. It must be an integer greater than or equal to 0, or
%         Inf. Inf means no upper nonlinear-constraint limit. Default is
%         minnlcon + 10.
%       - mincon: the minimum number of linear and nonlinear constraints of the
%         problems to be selected. It must be a finite integer greater than or
%         equal to 0. Default is min(minlcon, minnlcon).
%       - maxcon: the maximum number of linear and nonlinear constraints of the
%         problems to be selected. It must be an integer greater than or equal
%         to 0, or Inf. Inf means no upper constraint limit. Default is
%         max(maxlcon, maxnlcon).
%       - excludelist: the list of problems to be excluded. It should be a
%         cell array of strings or chars, or a string array. Default is not
%         to exclude any problem.
%       - problem_names: the names of the problems to be selected. It should
%         be a cell array of strings or chars, or a string array, whose
%         elements are the names. The options above apply to these problems as
%         well (with the default `ptype` and `maxdim`, for example, only
%         unconstrained problems of dimension 1 and 2 are kept); a warning
%         lists the names that select no problem. Default is not to select any
%         problem by name but by the options above.
%
%       You may also pass an instance of the class Problem by the option
%
%       - problem: a problem to be benchmarked. It should be an instance of the
%         class Problem. If it is provided, we will only run the test on this
%         problem with the given feature and draw the history plots. It cannot
%         be combined with `load`. Default is not to set any problem.
%
%   Several points to note:
%
%   1. Information about built-in problem libraries is available in the
%      following links:
%
%       - S2MPJ (see [3]_) <https://github.com/GrattonToint/S2MPJ>
%       - MatCUTEst <https://github.com/matcutest>
%       - SOLAR (see [7]_) <https://github.com/bbopt/solar>
%
%      The SOLAR MATLAB adapter vendors a slim SOLAR runtime; see the
%      adapter's README, notices and runtime manifest for license and
%      provenance details.
%
%   2. If you want to use your own problem library, implement its select and
%      load functions and call registerProblemLibrary with their root and
%      canonical names. See 'optiprofiler/problem_libs/README.txt'.
%
%   3. Each library in matlab_problem_libraries.lock declares the platforms it
%      supports (MatCUTEst currently declares Linux only); libraries added
%      with registerProblemLibrary default to all platforms.
%
%   4. If the `load` option is provided, we will use the provided options to
%      select data from the specified experiment for plotting the profiles.
%      Available options are:
%
%      - Options for profiles and plots: `n_jobs`, `benchmark_id`,
%        `solver_names`, `feature_stamp`, `errorbar_type`,
%        `hist_aggregation`, `savepath`, `max_tol_order`, `merit_fun`,
%        `run_plain`, `score_only`, `draw_hist_plots`,
%        `summarize_performance_profiles`, `summarize_data_profiles`,
%        `summarize_log_ratio_profiles`, `summarize_output_based_profiles`,
%        `silent`, `semilogx`, `normalized_scores`, `score_weight_fun`,
%        `score_fun`, `solvers_to_load`, `line_colors`, `line_styles`,
%        `line_widths`, `bar_colors`, `plot_options` and the six options for
%        the axis labels.
%      - Options for features: none (`feature_name` only names the feature).
%      - Options for problems: `plibs`, `ptype`, `mindim`, `maxdim`, `minb`,
%        `maxb`, `minlcon`, `maxlcon`, `minnlcon`, `maxnlcon`, `mincon`,
%        `maxcon`, `problem_names`, `excludelist`. They select among the
%        saved problems.
%
%      A load runs no solver. Solvers given together with `load`, the options
%      of a feature, `n_runs`, `seed`, `solver_isrand`, `project_x0`,
%      `max_eval_factor` and `solver_verbose` cannot be applied: a warning
%      names those that are given, and the results are those of the loaded
%      experiment.
%
%   5. More information about OptiProfiler can be found on our website:
%
%                           https://www.optprof.com
%
%   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   References:
%
%   .. [1] E. D. Dolan and J. J. Moré. Benchmarking optimization software with
%          performance profiles. *Math. Program.*, 91(2):201–213, 2002.
%          doi:10.1007/s101070100263
%          <https://doi.org/10.1007/s101070100263>.
%   .. [2] N. Gould and J. Scott. A note on performance profiles for
%          benchmarking software. *ACM Trans. Math. Software*, 43(2):15:1–5,
%          2016. doi:10.1145/2950048 <https://doi.org/10.1145/2950048>.
%   .. [3] S. Gratton and Ph. L. Toint. S2MPJ and CUTEst optimization problems
%          for Matlab, Python and Julia. arXiv:2407.07812, 2024.
%   .. [4] J. L. Morales. A numerical study of limited memory BFGS methods.
%          *Appl. Math. Lett.*, 15(4):481–487, 2002.
%          doi:10.1016/S0893-9659(01)00162-8
%          <https://doi.org/10.1016/S0893-9659(01)00162-8>.
%   .. [5] J. J. Moré and S. M. Wild. Benchmarking derivative-free optimization
%          algorithms. *SIAM J. Optim.*, 20(1):172–191, 2009.
%          doi:10.1137/080724083 <https://doi.org/10.1137/080724083>.
%   .. [6] H.-J. M. Shi, M. Q. Xuan, F. Oztoprak, and J. Nocedal. On the
%          numerical performance of finite-difference-based methods for
%          derivative-free optimization. *Optim. Methods Softw.*,
%          38(2):289–311, 2023. doi:10.1080/10556788.2022.2121832
%          <https://doi.org/10.1080/10556788.2022.2121832>.
%   .. [7] N. Andrés-Thió, C. Audet, M. Diago, A. E. Gheribi,
%          S. Le Digabel, X. Lebeuf, M. Lemyre-Garneau, and C. Tribes.
%          ``solar``: A solar thermal power plant simulator for blackbox
%          optimization benchmarking. *Optimization and Engineering*, 2025.
%          doi:10.1007/s11081-024-09952-x
%          <https://doi.org/10.1007/s11081-024-09952-x>.
%
%   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   Authors:
%               Cunxin HUANG (cun-xin.huang@connect.polyu.hk)
%               Tom M. RAGONNEAU (t.ragonneau@gmail.com)
%               Zaikun ZHANG (zhangzaikun@mail.sysu.edu.cn)
%               Department of Mathematics,
%               Sun Yat-sen University
%

    % The collector is controller-private: no report path reaches a solver or
    % parallel worker, and the established three outputs remain unchanged.
    eval_report = [];
    option_index = 0;
    if nargin == 1 && isstruct(varargin{1}), option_index = 1; end
    if nargin == 2 && isstruct(varargin{2}), option_index = 2; end
    if option_index > 0 && isfield(varargin{option_index}, 'report_path')
        report_path = varargin{option_index}.report_path;
        varargin{option_index} = rmfield(varargin{option_index}, 'report_path');
        if ~isempty(report_path) && ~(isstring(report_path) && isscalar(report_path) && strlength(report_path) == 0)
            eval_report = optiprofiler_internal.EvalReport(report_path, varargin{option_index}, @atomicReplaceFile);
        end
    end
    try
        [solver_scores, profile_scores, curves] = benchmarkImpl(eval_report, varargin{:});
    catch cause
        try
            if ~isempty(eval_report), eval_report.finish(cause); end
        catch
            % Even warning-as-error settings cannot mask the original cause.
        end
        rethrow(cause);
    end
    if ~isempty(eval_report), eval_report.finish(); end
end

function [solver_scores, profile_scores, curves] = benchmarkImpl(eval_report, varargin)
    n_inputs = numel(varargin);
    % Apply self-restoring workarounds for known MATLAB bugs (no-op on
    % unaffected environments). The guard MUST be a local variable so
    % that its onCleanup destructor fires when this function returns.
    patchesGuard = applyMatlabPatches();  %#ok<NASGU>
    % Restore the caller's diary, the root defaults set below and the path
    % entries of the problem libraries resolved here, on return and on error.
    [sessionGuard, early_log] = sessionStateGuard();  %#ok<ASGLU>

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Process the input arguments. %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if n_inputs == 0
        error("MATLAB:benchmark:solverMustBeProvided", "At least a cell of function handles (callable solvers) or a struct of options must be provided to `benchmark`.");
    elseif n_inputs == 1
        if isstruct(varargin{1})
            % When input contains one argument and the first argument is a struct, we assume the
            % user chooses benchmark(options).
            options = varargin{1};
            options_user = options;
            solvers = {};
            if isfield(options, 'feature_name')
                feature_name = options.feature_name;
                options = rmfield(options, 'feature_name');
            else
                feature_name = 'plain';
            end
            if ~isfield(options, ProfileOptionKey.LOAD.value) || isempty(options.(ProfileOptionKey.LOAD.value))
                error("MATLAB:benchmark:LoadFieldNotProvided", "The option `load` must be provided when the first argument for `benchmark` is a struct.");
            end
            rejectProblemWithLoad(options);
        else
            solvers = varargin{1};
            feature_name = 'plain';
            options = struct();
        end
    elseif n_inputs == 2
        if isstruct(varargin{2})
            % When input contains two arguments and the second argument is a struct, we assume the
            % user chooses benchmark(solvers, options).
            solvers = varargin{1};
            options = varargin{2};
            options_user = options;
            if isfield(options, 'feature_name')
                feature_name = options.feature_name;
                options = rmfield(options, 'feature_name');
            else
                feature_name = 'plain';
            end
            if isfield(options, ProfileOptionKey.LOAD.value) && ~isempty(options.(ProfileOptionKey.LOAD.value))
                rejectProblemWithLoad(options);
            end
            if isfield(options, 'problem')
                problem = options.problem;
                options = rmfield(options, 'problem');
                if ~(isa(problem, 'Problem') && isscalar(problem))
                    error("MATLAB:benchmark:problemNotProblem", "The option `problem` must be a Problem object, not a value of class %s and size %s.", class(problem), mat2str(size(problem)));
                end
            end
            % If the `load` field is provided, we will not use `solvers`.
            if isfield(options, ProfileOptionKey.LOAD.value) && ~isempty(options.(ProfileOptionKey.LOAD.value))
                warning("MATLAB:benchmark:LoadFieldProvided", "The option `load` is provided, so the first argument for `benchmark` (the cell of function handles) will be ignored.");
                solvers = {};
            end
        else
            error("MATLAB:benchmark:SecondArgumentWrongType", "The second argument for `benchmark` must be a structure.");
        end
    else
        error("MATLAB:benchmark:TooMuchInput", "Invalid number of arguments. The function `benchmark` at most takes two arguments.");
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% Process `solvers` and `feature_name` %%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Process the solvers.
    if ~isfield(options, ProfileOptionKey.LOAD.value) || isempty(options.(ProfileOptionKey.LOAD.value))
        if ~iscell(solvers) || ~all(cellfun(@(s) isa(s, 'function_handle'), solvers))
            error("MATLAB:benchmark:solversWrongType", "The first argument for `benchmark` must be a cell array of function handles.");
        end
        if numel(solvers) < 2
            error("MATLAB:benchmark:solversAtLeastTwo", "The first argument for `benchmark` must be a cell array of at least two function handles since we need to compare at least two solvers.");
        end
    end

    % A canonical Feature is reusable configuration, never experiment state.
    % Presence matters: an explicitly empty/invalid entry is not an omission.
    structured_feature = isfield(options, 'feature');
    if structured_feature
        if exist('options_user', 'var') && isfield(options_user, 'feature_name')
            error('MATLAB:benchmark:ConflictingFeatureInputs', 'Provide either `feature` or `feature_name`, not both.');
        end
        feature_input = options.feature;
        options = rmfield(options, 'feature');
        if ~((isa(feature_input, 'Feature') && isscalar(feature_input)) || isstruct(feature_input) || iscell(feature_input))
            error('MATLAB:benchmark:InvalidFeatureInput', 'The option `feature` must be a Feature, a scalar stage struct, or a nonempty cell of stages. Use `feature_name` for shorthand strings.');
        end
        if isfield(options, ProfileOptionKey.LOAD.value) && ~isempty(options.(ProfileOptionKey.LOAD.value))
            error('MATLAB:benchmark:FeatureWithLoad', 'Do not provide a new `feature` when loading saved results.');
        end
    elseif ~ischarstr(feature_name)
        error('MATLAB:benchmark:feature_nameNotcharstr', '`feature_name` provided for `benchmark` must be a char or string.');
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%% Parse options for feature, problem, and profile %%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    feature_options = struct();
    problem_options = struct();
    profile_options = struct();

    % Active local keys come from the same definitions as Feature. In
    % particular the legacy N_RUNS enum remains importable, but is not a local
    % feature option and cannot steal the top-level experiment request.
    validFeatureOptionKeys = {};
    valid_feature_names = cellfun(@(x) x.value, num2cell(enumeration('FeatureName')), 'UniformOutput', false);
    for i_name = 1:numel(valid_feature_names)
        definition = optiprofiler_internal.featureDefinitions(valid_feature_names{i_name});
        validFeatureOptionKeys = union(validFeatureOptionKeys, definition.local_keys);
    end
    validProblemOptionKeys = cellfun(@(x) x.value, num2cell(enumeration('ProblemOptionKey')), 'UniformOutput', false);
    validProfileOptionKeys = cellfun(@(x) x.value, num2cell(enumeration('ProfileOptionKey')), 'UniformOutput', false);

    fieldNames = fieldnames(options);
    for i_field = 1:numel(fieldNames)
        key = fieldNames{i_field};
        value = options.(key);

        if ismember(key, validProfileOptionKeys)
            profile_options.(key) = value;
        elseif ismember(key, validFeatureOptionKeys)
            if structured_feature
                error('MATLAB:benchmark:FeatureLocalOverride', 'Put `%s` inside its stage in `feature`; flat local overrides cannot be combined with `feature`.', key);
            end
            feature_options.(key) = value;
        elseif ismember(key, validProblemOptionKeys)
            problem_options.(key) = value;
        else
            error("MATLAB:benchmark:UnknownOptions", "Unknown option for `benchmark`: %s", key);
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Check validity of options %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Normalize exactly once, before profile validation can create savepath.
    % The constructor owns shorthand broadcasting and per-stage validation.
    if structured_feature
        if isa(feature_input, 'Feature')
            feature = feature_input;
        else
            feature = Feature(feature_input);
        end
    else
        try
            feature = Feature(feature_name, feature_options);
        catch cause
            % Keep the established benchmark identifier for an unknown or
            % malformed shorthand name. Option errors keep their own Feature
            % identifiers, and the Feature error is retained as the cause.
            if ismember(cause.identifier, {'MATLAB:Feature:UnknownFeature', 'MATLAB:Feature:InvalidStage'})
                valid_feature_names = cellfun(@(x) x.value, num2cell(enumeration('FeatureName')), 'UniformOutput', false);
                failure = MException('MATLAB:benchmark:feature_nameNotValid', ...
                    '`feature_name` provided for `benchmark` must be one of the valid feature names, or several joined with ''+'': %s.', ...
                    strjoin(valid_feature_names, ', '));
                throw(addCause(failure, cause));
            end
            rethrow(cause);
        end
    end
    feature_name = feature.name;
    problem_options = checkValidityProblemOptions(problem_options, profile_options);
    profile_options = checkValidityProfileOptions(solvers, profile_options);
    if exist('problem', 'var') && ~isempty(fieldnames(problem_options)) ...
            && ~(isfield(profile_options, ProfileOptionKey.SILENT.value) && profile_options.(ProfileOptionKey.SILENT.value))
        % The options that select problems from libraries have nothing to select from: say so
        % instead of accepting them silently.
        warning("MATLAB:benchmark:OptionsNotAppliedWithProblem", "The solvers are run on the problem given by the option `problem` only, so the following options, which select problems from libraries, are not applied: %s.", strjoin(reshape(fieldnames(problem_options), 1, []), ', '));
    end

    % Whether to load the existing results.
    is_load = isfield(profile_options, ProfileOptionKey.LOAD.value) && ~isempty(profile_options.(ProfileOptionKey.LOAD.value));
    % A user merit that fails after solving is raised only after the raw
    % results are saved (see the solving loop below).
    merit_failure = [];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%% Process the 'load' option if it is provided. %%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    [results_plibs, profile_options, problem_options] = loadResults(problem_options, profile_options, eval_report);
    if is_load
        for i_plib = 1:numel(results_plibs)
            results_plibs{i_plib} = maskInvalidMerits(results_plibs{i_plib});
        end
    end
    if is_load && isempty(results_plibs)
        % If we cannot load any valid results, we stop the execution.
        if ~isempty(eval_report)
            eval_report.addResults({});
            eval_report.setStage('numerical', 'not_applicable', 'no_retained_problems');
            eval_report.setStage('scoring', 'not_applicable', 'no_retained_problems');
        end
        solver_scores = [];
        profile_scores = [];
        curves = [];
        return;
    end
    if is_load
        % The solver-count-dependent checks could not run before loading (`solvers` is
        % empty then). Redo them here with the final effective solver count, i.e., after
        % the 'solvers_to_load' selection has been applied by `loadResults`.
        n_solvers_loaded_eff = size(results_plibs{1}.fun_histories, 2);
        if isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value) ...
                && numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) ~= n_solvers_loaded_eff
            error("MATLAB:benchmark:solver_namesAndLoadedSolversLengthNotSame", "The option `solver_names` must have the same length as the number of loaded solvers (%d).", n_solvers_loaded_eff);
        end
        if isfield(profile_options, ProfileOptionKey.SOLVER_ISRAND.value) ...
                && numel(profile_options.(ProfileOptionKey.SOLVER_ISRAND.value)) ~= n_solvers_loaded_eff
            error("MATLAB:benchmark:solver_israndAndLoadedSolversLengthNotSame", "The option `solver_isrand` must have the same length as the number of loaded solvers (%d).", n_solvers_loaded_eff);
        end
        if isfield(profile_options, ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) ...
                && profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) && n_solvers_loaded_eff ~= 2
            warning("MATLAB:benchmark:summarize_log_ratio_profilesOnlyWhenTwoSolvers", "The log-ratio profiles are available only when there are exactly two solvers. We will not generate the log-ratio profiles.");
            profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) = false;
        end
        % `feature_name` is what the summary title, the README and the log name. A load
        % without `feature_name` names the archived feature, not the default of this call.
        [archived_name, archived_names] = archivedFeatureName(results_plibs{1});
        if ~(exist('options_user', 'var') && isfield(options_user, 'feature_name'))
            if ~isempty(archived_name)
                feature_name = archived_name;
            end
        elseif ~isempty(archived_names) && ~any(ismember({char(feature.name), char(feature.declared_name)}, archived_names))
            warning("MATLAB:benchmark:feature_nameDiffersFromLoaded", 'The feature_name "%s" given to load differs from the feature of the loaded experiment, "%s". The summary title, the README and the log name "%s"; the results are those of the loaded experiment.', feature_name, archived_name, feature_name);
        end
        % A load runs no solver. The options that only steer the runs (the options of the feature,
        % the budget, the seed, ...) cannot be applied: say so instead of accepting them silently.
        % (Solvers given together with `load` have their own warning above.)
        if exist('options_user', 'var')
            run_only = [cellfun(@(x) x.value, num2cell(enumeration('FeatureOptionKey')), 'UniformOutput', false); ...
                {ProfileOptionKey.N_RUNS.value; ProfileOptionKey.SEED.value; ProfileOptionKey.SOLVER_ISRAND.value; ...
                ProfileOptionKey.PROJECT_X0.value; ProfileOptionKey.MAX_EVAL_FACTOR.value; ProfileOptionKey.SOLVER_VERBOSE.value}];
            given = fieldnames(options_user);
            unused = given(ismember(lower(given), run_only));
            if ~isempty(unused)
                warning("MATLAB:benchmark:OptionsNotAppliedByLoad", "A load runs no solver, so the following options are not applied: %s. The results are those of the loaded experiment.", strjoin(unused, ', '));
            end
        end
        if isfield(profile_options, ProfileOptionKey.RUN_PLAIN.value) && profile_options.(ProfileOptionKey.RUN_PLAIN.value) ...
                && ~any(cellfun(@(x) isfield(x, 'results_plib_plain') && ~isempty(x.results_plib_plain), results_plibs))
            warning("MATLAB:benchmark:NoPlainRunInLoadedExperiment", "The option `run_plain` is true, but the loaded experiment has no run with the ""plain"" feature; the profiles use the loaded histories only.");
        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Get default options %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % The selection options of this call itself: a library that is not bundled is told when a
    % problem that it selected does not satisfy them (the defaults are not held against it).
    explicit_selection = struct();
    selection_keys = {ProblemOptionKey.PTYPE.value, ProblemOptionKey.MINDIM.value, ProblemOptionKey.MAXDIM.value, ...
        ProblemOptionKey.MINB.value, ProblemOptionKey.MAXB.value, ProblemOptionKey.MINLCON.value, ProblemOptionKey.MAXLCON.value, ...
        ProblemOptionKey.MINNLCON.value, ProblemOptionKey.MAXNLCON.value, ProblemOptionKey.MINCON.value, ProblemOptionKey.MAXCON.value};
    for i_key = 1:numel(selection_keys)
        if isfield(problem_options, selection_keys{i_key})
            explicit_selection.(selection_keys{i_key}) = problem_options.(selection_keys{i_key});
        end
    end
    % Set default values for the unspecified options.
    problem_options = getDefaultProblemOptions(problem_options);
    [profile_options, full_feature_stamp, n_jobs_reason] = getDefaultProfileOptions(solvers, feature, profile_options);
    if ~isempty(n_jobs_reason) && ~is_load && ~exist('problem', 'var') && ~profile_options.(ProfileOptionKey.SILENT.value)
        printOptiProfilerMessage('INFO', sprintf('We set `n_jobs` to %d, because %s.', profile_options.(ProfileOptionKey.N_JOBS.value), n_jobs_reason));
    end
    primary_plan = [];
    reference_plan = [];
    if ~is_load
        primary_plan = optiprofiler_internal.resolveFeatureExperiment(feature, profile_options, 'primary');
        profile_options.(ProfileOptionKey.N_RUNS.value) = primary_plan.n_runs;
        if strcmp(primary_plan.origin, 'randomized_solvers') && ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', 'We set `n_runs` to 5 since it is not specified and at least one solver is randomized.');
        end
        if profile_options.(ProfileOptionKey.RUN_PLAIN.value)
            feature_plain = Feature(FeatureName.PLAIN.value);
            reference_plan = optiprofiler_internal.resolveFeatureExperiment(feature_plain, profile_options, 'plain_reference');
        end
    end
    feature_context = struct();
    reference_context = struct();
    if ~is_load
        stamp_origin = 'generated';
        if exist('options_user', 'var') && isfield(options_user, 'feature_stamp'), stamp_origin = 'explicit'; end
        feature_context = struct('feature_stamp', profile_options.feature_stamp, ...
            'full_feature_stamp', full_feature_stamp, 'feature_stamp_origin', stamp_origin);
        % Invocation provenance records supplied keywords, not a default that
        % happens to normalize through the same Feature constructor.
        if structured_feature
            feature_context.route = 'feature';
        elseif exist('options_user', 'var') && isfield(options_user, 'feature_name')
            feature_context.route = 'feature_name';
        end
        % A reference is generated by run_plain, never another user declaration
        % or the primary's explicitly overridden stamp.
        reference_context = struct('feature_stamp', 'plain', ...
            'full_feature_stamp', 'plain', 'feature_stamp_origin', 'generated');
    end
    if ~isempty(eval_report)
        eval_report.configure(problem_options, profile_options, feature, @prepareEvalReportHistory, ...
            primary_plan, reference_plan, feature_context);
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% Initialize output variables. %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if exist('results_plibs', 'var') && ~isempty(results_plibs)
        n_solvers = size(results_plibs{1}.fun_histories, 2);
    elseif isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value)
        n_solvers = numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value));
    else
        n_solvers = numel(solvers);
    end
    solver_scores = zeros(n_solvers, 1);
    profile_scores = [];
    curves = [];
    solver_names = profile_options.(ProfileOptionKey.SOLVER_NAMES.value);
    native_graphics = false;
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        native_graphics = hasNativeGraphics();
        if ~native_graphics
            printOptiProfilerMessage('WARNING', 'Native MATLAB graphics are unavailable. Saving portable SVG charts and an HTML summary instead of PDF/FIG; numeric results and scores are unchanged.');
            if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'profiles'), 'native_graphics_unavailable'); end
        end
    end
    drawing_options = profile_options;
    if ~native_graphics
        % This private copy suppresses figure allocation, not numerical curves
        % or saving. The user's score_only option retains its original meaning.
        drawing_options.(ProfileOptionKey.SCORE_ONLY.value) = true;
    end
    % Remove backslash from the solver names.
    solver_names = cellfun(@(s) strrep(s, '\_', '_'), solver_names, 'UniformOutput', false);
    if n_solvers > 10 && ~profile_options.(ProfileOptionKey.SILENT.value)
        printOptiProfilerMessage('WARNING', sprintf('Comparing %d solvers at once can make profiles hard to interpret; pairwise comparisons are recommended.', n_solvers));
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% Set the default options for plotting. %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    set(groot, 'DefaultAxesFontSize', 12);
    set(groot, 'DefaultAxesFontName', 'Arial');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% Define the directory to store results. %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Define the directory to store or load the results.
    path_out = fullfile(profile_options.(ProfileOptionKey.SAVEPATH.value), profile_options.(ProfileOptionKey.BENCHMARK_ID.value));

    % Record the time stamp of the current experiment.
    time = datetime('now', 'Format', 'yyyyMMdd_HHmmss');
    time_stamp = char(time);

    % Set the feature stamp.
    feature_stamp = profile_options.(ProfileOptionKey.FEATURE_STAMP.value);

    % Reserve output exclusively, including when replotting a saved experiment.
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        path_out_existed = isfolder(path_out);
        [stamp, time_stamp] = reserveExperimentDirectory(path_out, solver_names, problem_options, feature_stamp, time_stamp);
    else
        stamp = createStamp(solver_names, problem_options, feature_stamp, time_stamp, path_out);
    end

    path_stamp = fullfile(path_out, stamp);
    if ~isempty(eval_report) && ~profile_options.score_only, eval_report.setOutputDirectory(path_stamp); end
    path_log = fullfile(path_stamp, 'test_log');
    path_report = fullfile(path_log, 'report.txt');

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% Create the directory to store the results. %%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if profile_options.(ProfileOptionKey.SCORE_ONLY.value) || ...
            strcmpi(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'none')
        path_hist_plots = '';
    else
        path_hist_plots = fullfile(path_stamp, 'history_plots');
        if ~exist(path_hist_plots, 'dir')
            mkdir(path_hist_plots);
        end
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        % Create the directory to store options and log files.
        mkdir(path_log);
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        path_readme_log = fullfile(path_log, 'README.txt');
        initReadme(path_readme_log);
    else
        path_readme_log = '';
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && ~exist('problem', 'var')
        path_figs = fullfile(path_log, 'profile_figs');
        if native_graphics
            % Without native graphics no FIG file can be written: the folder would stay empty.
            mkdir(path_figs);
            addToReadme(path_readme_log, 'profile_figs', 'Folder, containing all the FIG files of the profiles.');
        end
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        try
            if exist('options_user', 'var')
                save(fullfile(path_log, 'options_user.mat'), 'options_user');
                addToReadme(path_readme_log, 'options_user.mat', 'File, storing the options provided by the user for the current experiment.');
                if ~is_load
                    options_refined = optiprofiler_internal.refinedFeatureOptions( ...
                        feature, primary_plan, problem_options, profile_options, feature_context, exist('problem', 'var'));
                    save(fullfile(path_log, 'options_refined.mat'), 'options_refined');
                    addToReadme(path_readme_log, 'options_refined.mat', 'File, versioned native effective settings; use loadBenchmarkOptions for trusted fresh replay.');
                end
                % A replot cannot reconstruct unretained old feature/experiment
                % settings. options_user above records this load invocation;
                % do not publish a scratch plain configuration as fresh replay.
            end
        catch ME
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', 'Failed to save the options of the current experiment.');
                printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
            end
        end
        log_file = fullfile(path_log, 'log.txt');
        % The diary is process-global and holds log.txt open on Windows.
        % sessionGuard closes it on errors too, so completed archives can be
        % removed even when scoring, report writing, or figure export fails.
        % The log file starts with what was printed before it existed (see sessionStateGuard).
        startExperimentLog(log_file, early_log);
        addToReadme(path_readme_log, 'log.txt', 'File, the log file of the current experiment, recording printed information from MATLAB command window.');
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        % Create a README.txt file to explain the content of the folder `path_stamp`.
        path_readme_feature = fullfile(path_stamp, 'README.txt');
        try
            initReadme(path_readme_feature);
            if ~isempty(path_hist_plots) && ~exist('problem', 'var')
                % The summary PDFs are inside this folder, one per problem library; no file of that kind is written beside it.
                % (A run on one problem has no such folder: its history plots are moved beside this file and listed then.)
                if native_graphics
                    addToReadme(path_readme_feature, 'history_plots', 'Folder, containing combined history plots for each problem; raw-only and cumulative-minimum-only plots are stored in the raw and cummin subfolders of each problem-library folder. For each problem library, LIBRARY_history_plots_summary.pdf in this folder is the summary PDF of its combined history plots.');
                else
                    % The portable route writes one SVG chart for each plot and no summary PDF.
                    addToReadme(path_readme_feature, 'history_plots', 'Folder, containing combined history plots for each problem as SVG charts; raw-only and cumulative-minimum-only plots are stored in the raw and cummin subfolders of each problem-library folder.');
                end
            end
            addToReadme(path_readme_feature, 'test_log', 'Folder, containing log files and other useful experimental data.');
        catch ME
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', sprintf("Failed to create the README.txt file for folder '%s'.", pathForLog(path_stamp)));
                printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
            end
        end
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        % We try to copy the script or function that calls the benchmark function to the log directory.
        try
            % Skip benchmarkImpl and the public wrapper, retaining the same
            % immediate caller as before reporting was introduced.
            calling_script = dbstack(2, '-completenames');
            if ~isempty(calling_script)
                % Preserve the immediate caller, not every ancestor in the stack.
                calling_script = calling_script(1);
                copyfile(calling_script.file, path_log);
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    printOptiProfilerMessage('INFO', sprintf('The script or function that calls `benchmark` function is copied to: %s', pathForLog(path_log)));
                end
                [~, script_name, script_ext] = fileparts(calling_script.file);
                addToReadme(path_readme_log, [script_name, script_ext], 'File, the script or function that calls `benchmark` function.');
            end
        catch ME
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', 'Failed to copy the script or function that calls `benchmark` function to the log directory.');
                printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
            end
        end
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && ~exist('problem', 'var')
        % Create the directories for the performance profiles, data profiles, and log-ratio profiles.
        path_perf_hist = fullfile(path_stamp, 'detailed_profiles', 'perf_history-based');
        path_data_hist = fullfile(path_stamp, 'detailed_profiles', 'data_history-based');
        path_log_ratio_hist = fullfile(path_stamp, 'detailed_profiles', 'log-ratio_history-based');
        path_perf_out = fullfile(path_stamp, 'detailed_profiles', 'perf_output-based');
        path_data_out = fullfile(path_stamp, 'detailed_profiles', 'data_output-based');
        path_log_ratio_out = fullfile(path_stamp, 'detailed_profiles', 'log-ratio_output-based');
        
        if ~exist(path_perf_hist, 'dir')
            mkdir(path_perf_hist);
        end
        if ~exist(path_data_hist, 'dir')
            mkdir(path_data_hist);
        end
        if ~exist(path_perf_out, 'dir')
            mkdir(path_perf_out);
        end
        if ~exist(path_data_out, 'dir')
            mkdir(path_data_out);
        end
        if n_solvers == 2
            if ~exist(path_log_ratio_hist, 'dir')
                mkdir(path_log_ratio_hist);
            end
            if ~exist(path_log_ratio_out, 'dir')
                mkdir(path_log_ratio_out);
            end
        end

        try
            if native_graphics
                addToReadme(path_readme_feature, 'detailed_profiles', 'Folder, containing all the high-quality single profiles.');
            else
                addToReadme(path_readme_feature, 'detailed_profiles', 'Folder, containing all the single profiles as SVG charts.');
            end
        catch
        end

        pdf_perf_hist_summary = fullfile(path_stamp, 'perf_hist.pdf');
        pdf_perf_out_summary = fullfile(path_stamp, 'perf_out.pdf');
        pdf_data_hist_summary = fullfile(path_stamp, 'data_hist.pdf');
        pdf_data_out_summary = fullfile(path_stamp, 'data_out.pdf');
        pdf_log_ratio_hist_summary = fullfile(path_stamp, 'log-ratio_hist.pdf');
        pdf_log_ratio_out_summary = fullfile(path_stamp, 'log-ratio_out.pdf');
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%% Solve all the problems when 'load' option is not provided. %%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % If a specific problem is provided to `problem_options`, we only solve this problem and generate
    % the history plots for it.
    if exist('problem', 'var')
        if profile_options.(ProfileOptionKey.SCORE_ONLY.value)
            profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = 'None';
        elseif strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'sequential')
            profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = 'parallel';
        end
        profile_options_problem = profile_options;
        profile_options_problem.solver_log_names = getSolverLogNames(solver_names, length(problem.name));
        if ~profile_options.(ProfileOptionKey.SILENT.value)
            printSolverLogAliases(solver_names, profile_options_problem.solver_log_names);
        end
        if ~isempty(eval_report), eval_report.startNumerical(); end
        [result, projection_failure] = solveOneProblem(solvers, problem, feature, problem.name, length(problem.name), profile_options_problem, true, path_hist_plots, ~isempty(eval_report), primary_plan);
        if ~isempty(projection_failure)
            % Not suppressed by `silent`: the solvers did not start where the call asked them to start.
            printOptiProfilerMessage('WARNING', sprintf(['The initial point of the problem could not be projected onto the feasible region (option project_x0), ', ...
                'so the solvers started from the initial point of the problem: %s'], projection_failure));
        end
        if isstruct(result) && isfield(result, 'refused_evaluations')
            warnUnrecordedEvaluations(reshape(result.refused_evaluations, 1, numel(solvers), []), ...
                reshape(result.n_eval == 0 & ~result.solver_output_fallback, 1, numel(solvers), []), ...
                sprintf('the problem "%s"', problem.name), solver_names);
        end
        if profile_options.(ProfileOptionKey.SILENT.value) && ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
            appendReferenceHistoryDiagnostics(path_log, result, 'user', 'primary');
        end
        % Metadata cannot turn a failed empty result into numerical success.
        if isstruct(result) && isfield(result, 'fun_history')
            result.feature_pipeline = optiprofiler_internal.EvalReport.encodeMetadata( ...
                optiprofiler_internal.featureProvenance(feature, primary_plan, feature_context));
        end
        if ~isempty(eval_report)
            eval_report.addProblem(result, 'user', 'primary');
            eval_report.completeNumerical();
            eval_report.setStage('scoring', 'running');
            % A direct problem never produces a reloadable archive, whether or
            % not score_only was requested (same as Python).
            eval_report.setStage('persistence', 'not_applicable', 'single_problem_has_no_reload_archive');
        end
        % fullfile('', '*') would name the files of the current folder.
        if ~isempty(path_hist_plots)
            % We move the history plots to the feature directory.
            try
                moved = dir(path_hist_plots);
                moved = sort({moved(~ismember({moved.name}, {'.', '..'})).name});
                movefile(fullfile(path_hist_plots, '*'), path_stamp);
                rmdir(path_hist_plots, 's');
                for i_moved = 1:numel(moved)
                    switch moved{i_moved}
                        case 'raw'
                            moved_description = 'Folder, containing the history plot without the cumulative minimum.';
                        case 'cummin'
                            moved_description = 'Folder, containing the history plot of the cumulative minimum.';
                        otherwise
                            moved_description = sprintf('File, the history plot of the problem ''%s''.', problem.name);
                    end
                    addToReadme(path_readme_feature, moved{i_moved}, moved_description);
                end
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    printOptiProfilerMessage('INFO', sprintf('Detailed results stored in: %s', pathForLog(path_stamp)));
                end
            catch
            end
        end
        % Compute merit values and solver scores.
        merit_fun = profile_options.(ProfileOptionKey.MERIT_FUN.value);
        if ~isempty(result)
            try
                merit_history = meritFunCompute(merit_fun, result.fun_history, result.maxcv_history, result.maxcv_inits, 'single');
                merit_inits = meritFunCompute(merit_fun, result.fun_inits, result.maxcv_inits, result.maxcv_inits);
                [n_solvers, n_runs, ~] = size(merit_history);
            catch
                error("MATLAB:benchmark:merit_fun_error", "Error occurred while calculating the merit values. Please check the merit function.");
            end
            % Find the least merit value for each run.
            merit_mins = NaN(n_runs, 1);
            for i_run = 1:n_runs
                merit_mins(i_run) = min(merit_history(:, i_run, :), [], 'all', 'omitnan');
                merit_mins(i_run) = min(merit_mins(i_run), merit_inits(i_run));
            end
            reference_result = struct('reference_records', {result.reference_records(:)'}, ...
                'maxcv_inits', result.maxcv_inits(:)');
            merit_mins = applyReferenceTargets(reference_result, merit_mins(:)', merit_fun)';
            % Since we will not compute the profiles, we set `solver_scores` to be the relative decreases
            % in the objective function value.
            solver_merit_mins = squeeze(min(merit_history, [], 3, 'omitnan'));
            solver_scores_runs = zeros(n_solvers, n_runs);
            for i_run = 1:n_runs
                if ~isfinite(merit_inits(i_run))
                    % A relative decrease from an undefined or infinite initial
                    % merit is undefined; max() would turn its NaN into 0.
                    solver_scores_runs(:, i_run) = NaN;
                    continue;
                end
                solver_scores_runs(:, i_run) = (merit_inits(i_run) - solver_merit_mins(:, i_run)) ./ max(merit_inits(i_run) - merit_mins(i_run), eps);
                solver_scores_runs(:, i_run) = max(solver_scores_runs(:, i_run), 0);
                if ~isempty(result.reference_records{i_run})
                    % A selected target can be exceeded; keep relative scores
                    % bounded without altering the measured merit histories.
                    solver_scores_runs(:, i_run) = min(solver_scores_runs(:, i_run), 1);
                end
            end
            % We set the score of a solver to be the mean score over all runs.
            solver_scores = mean(solver_scores_runs, 2);
            if ~profile_options.(ProfileOptionKey.SILENT.value) && ~all(isfinite(merit_inits))
                printOptiProfilerMessage('WARNING', sprintf("Problem '%s': runs with an undefined or infinite initial merit cannot be scored; their single-problem scores are NaN.", problem.name));
            end
            if ~isempty(eval_report)
                result.merit_history = merit_history;
                result.merit_inits = merit_inits;
                eval_report.addProblem(result, 'user', 'primary');
                eval_report.setStage('numerical', 'completed');
                eval_report.setProfiles(curves, solver_scores, profile_scores, solver_names, true);
                % Same precedence as Python: score_only already explains a
                % not-requested rendering; only a plotting run with history
                % plots disabled needs the more specific reason.
                if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && ...
                        strcmpi(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'none')
                    eval_report.setStage('rendering', 'not_requested', 'single_problem_history_plots_disabled');
                end
            end
        else
            solver_scores = zeros(n_solvers, 1);
        end

        if ~profile_options.(ProfileOptionKey.SILENT.value)
            fprintf('\n');
            printOptiProfilerMessage('INFO', 'Scores of the solvers:');
            max_solver_name_length = max(cellfun(@length, solver_names));
            for i_solver = 1:n_solvers
                format_info_str = sprintf('%%-%ds:    %%.4f', max_solver_name_length);
                printOptiProfilerMessage('INFO', sprintf(format_info_str, solver_names{i_solver}, solver_scores(i_solver)));
            end
        end
        if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
            diary off;
        end
        return;
    end

    % If `load` is not specified, we solve all the problems.
    if ~is_load
        % Print the information about the experiment.
        if ~profile_options.(ProfileOptionKey.SILENT.value)
            fprintf('\n');
            printOptiProfilerMessage('INFO', 'Start testing with the following options:');
            printOptiProfilerMessage('INFO', sprintf('- Solvers: %s', strjoin(solver_names, ', ')));
            printOptiProfilerMessage('INFO', sprintf('- Problem libraries: %s', strjoin(problem_options.(ProblemOptionKey.PLIBS.value), ', ')));
            printOptiProfilerMessage('INFO', sprintf('- Problem types: %s', problem_options.(ProblemOptionKey.PTYPE.value)));
            printOptiProfilerMessage('INFO', sprintf('- Problem dimension range: [%d, %d]', problem_options.(ProblemOptionKey.MINDIM.value), problem_options.(ProblemOptionKey.MAXDIM.value)));
            if any(ismember(problem_options.(ProblemOptionKey.PTYPE.value), 'bln'))
                printOptiProfilerMessage('INFO', sprintf('- Problem mb range: [%d, %d]', problem_options.(ProblemOptionKey.MINB.value), problem_options.(ProblemOptionKey.MAXB.value)));
            end
            if any(ismember(problem_options.(ProblemOptionKey.PTYPE.value), 'ln'))
                printOptiProfilerMessage('INFO', sprintf('- Problem mlcon range: [%d, %d]', problem_options.(ProblemOptionKey.MINLCON.value), problem_options.(ProblemOptionKey.MAXLCON.value)));
            end
            if any(ismember(problem_options.(ProblemOptionKey.PTYPE.value), 'n'))
                printOptiProfilerMessage('INFO', sprintf('- Problem mnlcon range: [%d, %d]', problem_options.(ProblemOptionKey.MINNLCON.value), problem_options.(ProblemOptionKey.MAXNLCON.value)));
            end
            if any(ismember(problem_options.(ProblemOptionKey.PTYPE.value), 'ln'))
                printOptiProfilerMessage('INFO', sprintf('- Problem mcon range: [%d, %d]', problem_options.(ProblemOptionKey.MINCON.value), problem_options.(ProblemOptionKey.MAXCON.value)));
            end
            if ~isempty(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))
                printOptiProfilerMessage('INFO', sprintf('- Number of user-provided problem names: %d', numel(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))));
            end
            if ~isempty(problem_options.(ProblemOptionKey.EXCLUDELIST.value))
                printOptiProfilerMessage('INFO', sprintf('- Number of user-excluded problem names: %d', numel(problem_options.(ProblemOptionKey.EXCLUDELIST.value))));
            end
            printOptiProfilerMessage('INFO', sprintf('- Feature stamp: %s', feature_stamp));
        end
        % We will solve all the problems from all the problem libraries that user specified in the `problem_options`.
        plibs = problem_options.(ProblemOptionKey.PLIBS.value);
        results_plibs = cell(1, numel(plibs));
        % The number of problems that the libraries select; an experiment without any is not kept.
        total_selected = 0;
        % The names of the option `problem_names` that no library has offered so far.
        names_left = {};
        if isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value)
            names_left = unique(reshape(cellstr(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value)), 1, []), 'stable');
        end
        if ~isempty(eval_report), eval_report.startNumerical(); end
        for i_plib = 1:numel(plibs)
            plib = plibs{i_plib};
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                fprintf('\n');
                printOptiProfilerMessage('INFO', sprintf('Start testing problems from the problem library "%s" with the "%s" feature.', plib, feature.name));
                % The locked adapter repository documents its library,
                % upstream sources, licenses and runtime requirements.
                locked_entry = lockedProblemLibraryEntry(plib);
                if isstruct(locked_entry) && isfield(locked_entry, 'repository') && ~isempty(locked_entry.repository)
                    fprintf('\n');
                    printOptiProfilerMessage('INFO', sprintf('More information about the problem library "%s" can be found at: https://github.com/%s', ...
                        plib, char(locked_entry.repository)));
                end
            end

            % Create directory to store the history plots for each problem library.
            if isempty(path_hist_plots)
                path_hist_plots_plib = '';
            else
                path_hist_plots_plib = fullfile(path_hist_plots, plib);
                if ~exist(path_hist_plots_plib, 'dir')
                    mkdir(path_hist_plots_plib);
                end
            end

            % Resolve the library through the explicit MATLAB registry. The
            % returned handles have already been checked against its root.
            library = resolveProblemLibrary(plib);

            % Solve all the problems from the current problem library with the specified options and
            % get the computation results.
            [results_plib, n_selected, names_left] = solveAllProblems(solvers, library, feature, problem_options, profile_options, true, path_hist_plots_plib, eval_report, 'primary', primary_plan, feature_context, explicit_selection, names_left, i_plib == numel(plibs));
            total_selected = total_selected + n_selected;

            % If there are no problems selected or solved, skip the rest of the code, print a message,
            % and continue to the next library.
            if isempty(fieldnames(results_plib))
                results_plibs{i_plib} = {};
                continue;
            end

            % A solver that does not stop within the budget is ended at two times the budget. Say
            % once what that means, instead of a warning for each such run.
            if isfield(results_plib, 'solver_evaluation_limit_stops') && any(results_plib.solver_evaluation_limit_stops(:)) ...
                    && ~profile_options.(ProfileOptionKey.SILENT.value)
                if profile_options.(ProfileOptionKey.SCORE_ONLY.value)
                    where_listed = '.';
                else
                    where_listed = '; the runs are listed in report.txt.';
                end
                printOptiProfilerMessage('WARNING', sprintf(['%d of the %d solver runs on the problems of "%s" did not stop within the budget of ', ...
                    'max_eval_factor * n = %g * n evaluations and were ended by OptiProfiler at two times the budget. Their histories are kept; ', ...
                    'such a run has no output, so it never passes the output-based test. To avoid this, let the solvers use at most the budget%s'], ...
                    nnz(results_plib.solver_evaluation_limit_stops), numel(results_plib.solver_evaluation_limit_stops), plib, ...
                    profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value), where_listed));
            end

            % Compute merit values.
            if ~isempty(eval_report), eval_report.setStage('scoring', 'running'); end
            merit_fun = profile_options.(ProfileOptionKey.MERIT_FUN.value);
            % After a merit failure, the requested solves (the plain baseline
            % and the remaining libraries) still finish without merits, and the
            % complete raw archive below is saved before the error is raised:
            % a corrected merit_fun then scores the whole experiment on load.
            % loadResults computes the merits of an archive saved without them.
            if isempty(merit_failure)
                try
                    merit_histories = meritFunCompute(merit_fun, results_plib.fun_histories, results_plib.maxcv_histories, results_plib.maxcv_inits, 'multiple');
                    merit_outs = meritFunCompute(merit_fun, results_plib.fun_outs, results_plib.maxcv_outs, results_plib.maxcv_inits, 'multiple');
                    merit_inits = meritFunCompute(merit_fun, results_plib.fun_inits, results_plib.maxcv_inits, results_plib.maxcv_inits);
                    results_plib.merit_histories = merit_histories;
                    results_plib.merit_outs = merit_outs;
                    results_plib.merit_inits = merit_inits;
                catch merit_error
                    merit_failure = meritFailure(merit_error);
                end
            end

            % Run the 'plain' feature if run_plain is true.
            if profile_options.(ProfileOptionKey.RUN_PLAIN.value)
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    printOptiProfilerMessage('INFO', sprintf('Start testing problems from the problem library "%s" with "plain" feature.', plib));
                end
                results_plib_plain = solveAllProblems(solvers, library, feature_plain, problem_options, profile_options, false, {}, eval_report, 'plain_reference', reference_plan, reference_context);
                if isempty(results_plib_plain) || isempty(results_plib_plain.problem_names)
                    if ~profile_options.(ProfileOptionKey.SILENT.value)
                        printOptiProfilerMessage('WARNING', sprintf('No plain baseline was obtained from "%s"; keeping the featured results without a plain reference.', plib));
                    end
                else
                    if isempty(merit_failure)
                        try
                            plain_merit_histories = meritFunCompute(merit_fun, results_plib_plain.fun_histories, results_plib_plain.maxcv_histories, results_plib_plain.maxcv_inits, 'multiple');
                            plain_merit_outs = meritFunCompute(merit_fun, results_plib_plain.fun_outs, results_plib_plain.maxcv_outs, results_plib_plain.maxcv_inits, 'multiple');
                            plain_merit_inits = meritFunCompute(merit_fun, results_plib_plain.fun_inits, results_plib_plain.maxcv_inits, results_plib_plain.maxcv_inits);
                            results_plib_plain.merit_histories = plain_merit_histories;
                            results_plib_plain.merit_outs = plain_merit_outs;
                            results_plib_plain.merit_inits = plain_merit_inits;
                        catch merit_error
                            merit_failure = meritFailure(merit_error);
                        end
                    end
                    % Keep the optional baseline nested under its own library.
                    results_plib.results_plib_plain = results_plib_plain;
                end
            end
            
            results_plibs{i_plib} = results_plib;
            if profile_options.(ProfileOptionKey.SILENT.value) && ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
                appendReferenceHistoryDiagnostics(path_log, results_plib, plib, 'primary');
            end
            if ~isempty(eval_report), eval_report.addResults({results_plib}); end

            if strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'parallel')    
                % Merge the history plots for each problem library to a single pdf file.
                if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && any(results_plib.solvers_successes(:)) && ...
                        ~isempty(dir(fullfile(path_hist_plots_plib, '*.pdf')))
                    if ~profile_options.(ProfileOptionKey.SILENT.value)
                        printOptiProfilerMessage('INFO', sprintf('Merging all the history plots of problems from the "%s" library to a single PDF file.', plib));
                    end
                    try
                        mergePdfs(path_hist_plots_plib, [plib '_history_plots_summary.pdf'], path_hist_plots);
                    catch ME
                        % A requested per-library aggregate that could not be
                        % produced is reported (rendering partial, the code
                        % Python uses), not only printed when not silent.
                        if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'history_pdf_merge', 'library', plib), 'history_merge_failed'); end
                        if ~profile_options.(ProfileOptionKey.SILENT.value)
                            printOptiProfilerMessage('INFO', 'Failed to merge the history plots to a single PDF file.');
                            printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
                        end
                    end
                end
            end
        end
        % Remove the empty elements from the results_plibs cell array.
        results_plibs = results_plibs(~cellfun('isempty', results_plibs));
        % If results_plibs is empty, we will directly return.
        if isempty(results_plibs)
            % There is nothing to draw or to score, and the scores returned are zeros. Say so also
            % when `silent` is true: this is a warning, not progress information.
            if total_selected == 0
                warning("MATLAB:benchmark:NoProblemSelected", "No problem is selected from any problem library by the given options, so no solver is run, no profile is drawn and the scores returned are zeros. Please check the options that select problems.");
            else
                warning("MATLAB:benchmark:NoProblemSolved", "No problem from any problem library was solved successfully, so no profile is drawn and the scores returned are zeros.");
            end
            % Close the diary before returning.
            if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
                diary off;
                if total_selected == 0
                    % An experiment without problems has nothing to keep: do not leave its folder
                    % behind, nor the folder of the benchmark if this call created it.
                    if ~isempty(eval_report), eval_report.forgetOutputDirectory(); end
                    try
                        rmdir(path_stamp, 's');
                        if ~path_out_existed
                            % Without 's', a folder that is not empty stays.
                            [~, ~] = rmdir(path_out);
                        end
                    catch
                    end
                end
            end
            return;
        end
    end

    % Persist completed numerical data before final report serialization as
    % well as rendering. An optional JSON write/ownership failure must leave
    % the experiment recoverable through the public load entry point.
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        if ~isempty(eval_report), eval_report.setStage('persistence', 'running'); end
        saveResultsForLoading(results_plibs, path_log, time_stamp, path_readme_log);
        if ~isempty(eval_report), eval_report.setStage('persistence', 'completed'); end
    end
    % Every requested solve has finished, also after a merit failure: only
    % the scoring stage, still running, fails with it.
    if ~isempty(eval_report)
        if is_load, eval_report.addResults(results_plibs); end
        try
            eval_report.completeNumerical();
        catch report_error
            % The caller still records the merit failure raised below.
            if isempty(merit_failure), rethrow(report_error); end
        end
    end
    if ~isempty(merit_failure)
        % The raw archive (if requested) is saved; no profile or score is
        % produced from a failed merit. The caller records the error.
        if ~profile_options.(ProfileOptionKey.SILENT.value) && ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
            printOptiProfilerMessage('ERROR', sprintf('The solver results were saved in %s. Reload them with a corrected merit_fun.', pathForLog(path_log)));
        end
        throw(merit_failure);
    end
    writeReport(profile_options, results_plibs, path_report, path_readme_log);
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        appendRuntimeReportNotes(results_plibs, feature, is_load, path_report, path_readme_feature);
    end

    % Draw hist plots sequentially if profile_options.draw_hist_plots is set to 'sequential'.
    % On the load path this loop is the only drawing mechanism (parallel drawing
    % happens during solving, which is skipped when loading), so it also serves
    % an explicit 'parallel' request there.
    if strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'sequential') || ...
            (is_load && strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'parallel'))
        for i_plib = 1:numel(results_plibs)
            results_plib = results_plibs{i_plib};
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', sprintf("Sequentially drawing history plots for problems from the problem library '%s'.", results_plib.plib));
                printOptiProfilerMessage('INFO', 'This may take a while if there are many problems solved from this problem library.');
                printOptiProfilerMessage('INFO', sprintf('The history plots for each problem will be saved in: %s', pathForLog(fullfile(path_hist_plots, results_plib.plib))));
                fprintf('\n');
            end
            % Create directory to store the history plots for each problem library.
            if isempty(path_hist_plots)
                path_hist_plots_plib = '';
            else
                path_hist_plots_plib = fullfile(path_hist_plots, results_plib.plib);
                if ~exist(path_hist_plots_plib, 'dir')
                    mkdir(path_hist_plots_plib);
                end
            end
            n_problems_solved = size(results_plib.fun_histories, 1);
            plot_profile_options = profile_options;
            plot_profile_options.history_file_names = optiprofiler_internal.distinctHistoryFileNames(results_plib.problem_names);
            for i_problem = 1:n_problems_solved
                problem_name = results_plib.problem_names{i_problem};
                problem_type = results_plib.problem_types{i_problem};
                problem_dim = results_plib.problem_dims(i_problem);
                solvers_success = sliceDim(results_plib.solvers_successes, 1, i_problem);
                fun_history = sliceDim(results_plib.fun_histories, 1, i_problem);
                maxcv_history = sliceDim(results_plib.maxcv_histories, 1, i_problem);
                fun_inits = results_plib.fun_inits(i_problem, :);
                maxcv_inits = results_plib.maxcv_inits(i_problem, :);
                n_eval = sliceDim(results_plib.n_evals, 1, i_problem);
                % The histories of a library share one array, padded to the budget of its largest problem.
                % The display aggregation is keyed on the padded length of the problem itself, as when the
                % plot is drawn while the problem is solved: otherwise the same data gives a coarser figure
                % here and on load. The factor is that of the run that produced the histories (see loadResults).
                own_length = min(size(fun_history, 3), max([ceil(results_plib.max_eval_factor * problem_dim), max(n_eval(:)), 1]));
                fun_history = fun_history(:, :, 1:own_length);
                maxcv_history = maxcv_history(:, :, 1:own_length);
                if isempty(eval_report)
                    exportHist(problem_name, problem_type, problem_dim, solver_names, solvers_success, fun_history, maxcv_history, fun_inits, maxcv_inits, n_eval, plot_profile_options, path_hist_plots_plib);
                else
                    [render_status,presentation] = exportHist(problem_name, problem_type, problem_dim, solver_names, solvers_success, fun_history, maxcv_history, fun_inits, maxcv_inits, n_eval, plot_profile_options, path_hist_plots_plib);
                    eval_report.captureHistoryPresentation(presentation, results_plib.plib, problem_name, 'primary');
                    eval_report.recordRendering(render_status, struct('library', results_plib.plib, 'name', problem_name));
                end
            end

            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', sprintf("Finished drawing history plots for problems from the problem library '%s'.", results_plib.plib));
            end

            % Merge the history plots for each problem library to a single pdf file.
            if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && any(results_plib.solvers_successes(:)) && ...
                    ~isempty(dir(fullfile(path_hist_plots_plib, '*.pdf')))
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    printOptiProfilerMessage('INFO', sprintf('Merging all the history plots of problems from the "%s" library to a single PDF file.', results_plib.plib));
                end
                try
                    mergePdfs(path_hist_plots_plib, [results_plib.plib '_history_plots_summary.pdf'], path_hist_plots);
                catch ME
                    % Same report visibility as the fresh-run merge above.
                    if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'history_pdf_merge', 'library', results_plib.plib), 'history_merge_failed'); end
                    if ~profile_options.(ProfileOptionKey.SILENT.value)
                        printOptiProfilerMessage('INFO', 'Failed to merge the history plots to a single PDF file.');
                        printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
                    end
                end
            end

        end
    end

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%% Start the computation of all profiles. %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % Process the results from all the problem libraries.
    if ~isempty(eval_report), eval_report.setStage('scoring', 'running'); end
    if isempty(eval_report)
        [merit_histories_merged, merit_outs_merged, merit_inits_merged, merit_mins_merged, n_evals_merged, problem_names_merged, problem_dims_merged] = processResults(results_plibs, profile_options);
    else
        [merit_histories_merged, merit_outs_merged, merit_inits_merged, merit_mins_merged, n_evals_merged, problem_names_merged, problem_dims_merged, report_problem_ids] = processResults(results_plibs, profile_options);
    end

    [n_problems, n_solvers, n_runs, ~] = size(merit_histories_merged);

    if ~profile_options.(ProfileOptionKey.SILENT.value) 
        fprintf('\n');
        printOptiProfilerMessage('INFO', 'Start creating profiles.');
    end

    max_tol_order = profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value);
    tolerances = 10.^(-1:-1:-max_tol_order);

    warning_state = warning;
    warning_cleanup = onCleanup(@() warning(warning_state));
    warning('off');
    n_rows = 0;
    is_perf = native_graphics && profile_options.(ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value);
    is_data = native_graphics && profile_options.(ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value);
    is_log_ratio = native_graphics && profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) && (n_solvers == 2);
    is_output_based = profile_options.(ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value);
    if is_perf
        n_rows = n_rows + 1;
    end
    if is_data
        n_rows = n_rows + 1;
    end
    if is_log_ratio
        n_rows = n_rows + 1;
    end
    if is_output_based
        multiplier = 2;
    else
        multiplier = 1;
    end
    [~, default_width, default_height] = profileFigurePosition();
    summary_profile_width = default_width + summaryLegendExtraWidth(n_solvers, default_width, solver_names);

    fig_summary = [];
    if n_rows > 0
        try
            summary_width = profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) * summary_profile_width;
            summary_height = multiplier * n_rows * default_height;
            fig_summary = figure('Units', 'pixels', 'Position', profileFigurePosition(summary_width, summary_height), 'visible', 'off');
            T_summary = tiledlayout(fig_summary, multiplier, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
            T_feature = escapeLatexText(feature_name);
            T_title = ['Profiles with ', latexQuoteText(T_feature), ' feature'];
            summary_fontsize = min(summary_width / 75 * 2, summary_width / profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) * 3 / 75 * 2);
            title_obj = title(T_summary, T_title, 'Interpreter', 'latex', 'FontSize', summary_fontsize);
            set(title_obj, 'Interpreter', 'latex');
            % Use gobjects to create arrays of handles and axes.
            t_summary = gobjects(multiplier, 1);
            axs_summary = gobjects([multiplier, 1, n_rows, profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value)]);
            i_axs = 0;
            for i = 1:multiplier
                t_summary(i) = tiledlayout(T_summary, n_rows, profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value), 'Padding', 'compact', 'TileSpacing', 'compact');
                t_summary(i).Layout.Tile = i;
                for j = 1:n_rows * profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value)
                    i_axs = i_axs + 1;
                    axs_summary(i_axs) = nexttile(t_summary(i));
                end
            end
            ylabel(t_summary(1), "History-based profiles", 'Interpreter', 'latex', 'FontSize', min(summary_height / 60 * 2, summary_height / n_rows * 2 / 60 * 2));
            if is_output_based
                ylabel(t_summary(2), "Output-based profiles", 'Interpreter', 'latex', 'FontSize', min(summary_height / 60 * 2, summary_height / n_rows * 2 / 60 * 2));
            end
        catch cause
            if ~isempty(fig_summary) && isgraphics(fig_summary), close(fig_summary); end
            fig_summary = []; n_rows = 0;
            is_perf = false; is_data = false; is_log_ratio = false;
            native_graphics = false;
            drawing_options.(ProfileOptionKey.SCORE_ONLY.value) = true;
            printOptiProfilerMessage('WARNING', sprintf('Native summary layout failed; using SVG fallback: %s',cause.message));
            if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'summary_layout', 'cause', cause.identifier), 'native_summary_layout_failed'); end
        end
    end
    % An error below (a plot_options value refused at export, score_fun)
    % must not leave the figures of this call open.
    summary_guard = onCleanup(@() closeFigures({fig_summary})); %#ok<NASGU>
    % A value refused at export fails rendering, before any score exists.
    if ~isempty(eval_report) && ~profile_options.score_only
        eval_report.setStage('rendering', 'running', 'profile_export');
    end

    % Store the curves of the performance profiles, data profiles, and log-ratio profiles.
    curves = cell(1, profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value));

    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf('\n');
    end

    % Find the problems that all the solvers failed to meet the convergence test for every tolerance.
    solvers_all_diverge_hist = false(n_problems, n_runs, profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value));
    solvers_all_diverge_out = false(n_problems, n_runs, profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value));

    % Raw saved fields distinguish undefined evaluations from the existing
    % Inf-initial merit convention, identically for new and loaded runs.
    invalid_initial = false(n_problems, n_runs);
    valid_histories = false(size(merit_histories_merged));
    valid_outs = false(size(merit_outs_merged));
    row_offset = 0;
    for i_plib = 1:numel(results_plibs)
        result = results_plibs{i_plib};
        n_p = size(result.fun_histories, 1);
        rows = row_offset + (1:n_p);
        bad_init = isnan(result.fun_inits) | isnan(result.maxcv_inits);
        if size(bad_init, 2) == 1 && n_runs > 1
            bad_init = repmat(bad_init, 1, n_runs);
        end
        invalid_initial(rows, :) = bad_init;
        n_history = size(result.fun_histories, 4);
        valid_histories(rows, :, :, 1:n_history) = ...
            ~(isnan(result.fun_histories) | isnan(result.maxcv_histories));
        % Repeated tails and cross-library padding are not evaluations.
        valid_histories(rows, :, :, 1:n_history) = ...
            valid_histories(rows, :, :, 1:n_history) & ...
            (reshape(1:n_history, 1, 1, 1, []) <= n_evals_merged(rows, :, :));
        valid_outs(rows, :, :) = ~(isnan(result.fun_outs) | isnan(result.maxcv_outs));
        % A solver that raised or returned nothing has no output. The value
        % recorded for it is that of x0, which can meet a target and, with the
        % one unit of work of an output without evaluations, would then beat
        % every solver that evaluated. Old archives have no flags.
        if isfield(result, 'solver_output_fallbacks')
            valid_outs(rows, :, :) = valid_outs(rows, :, :) & ~result.solver_output_fallbacks;
        end
        row_offset = row_offset + n_p;
    end
    % A merit_fun that is NaN at x0 cannot establish a target either.
    invalid_initial = invalid_initial | isnan(merit_inits_merged);
    merit_init_inf_mask = merit_inits_merged == Inf & ~invalid_initial;
    if ~profile_options.(ProfileOptionKey.SILENT.value) && any(merit_init_inf_mask(:))
        for i_problem = 1:n_problems
            if any(merit_init_inf_mask(i_problem, :))
                printOptiProfilerMessage('WARNING', sprintf("Problem '%s' has merit_init = phi(x_0) = Inf at one or more runs. By convention, valid evaluations pass the convergence test for this problem at those runs.", problem_names_merged{i_problem}));
            end
        end
    end
    if ~profile_options.(ProfileOptionKey.SILENT.value) && any(invalid_initial(:))
        printOptiProfilerMessage('WARNING', 'Runs with an undefined initial objective, constraint or merit cannot be assessed by the convergence test and are not declared passing.');
    end

    for i_tol = 1:profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value)
        curves{i_tol} = struct();
        curves{i_tol}.hist = struct();
        curves{i_tol}.hist.perf = cell(n_solvers, n_runs + 1);
        curves{i_tol}.hist.data = cell(n_solvers, n_runs + 1);
        if n_solvers == 2
            curves{i_tol}.hist.log_ratio = cell(1, 2);
        end
        curves{i_tol}.out = curves{i_tol}.hist;

        tolerance = tolerances(i_tol);
        [tolerance_str, tolerance_latex] = formatFloatScientificLatex(tolerance, 1);

        if ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', sprintf('Creating profiles for tolerance %s.', tolerance_str));
        end

        [work_hist, work_out] = computeConvergenceWork( ...
            merit_histories_merged, merit_outs_merged, merit_inits_merged, ...
            merit_mins_merged, n_evals_merged, tolerance, ...
            invalid_initial, valid_histories, valid_outs);

        for i_problem = 1:n_problems
            for i_run = 1:n_runs
                solvers_all_diverge_hist(i_problem, i_run, i_tol) = all(isnan(work_hist(i_problem, :, i_run)));
                solvers_all_diverge_out(i_problem, i_run, i_tol) = all(isnan(work_out(i_problem, :, i_run)));
            end
        end

        % Check whether the profiles can be drawn for the current tolerance.
        is_hist_drawable = any(~isnan(work_hist), 'all');
        is_out_drawable = any(~isnan(work_out), 'all');
        if ~is_hist_drawable && ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', sprintf('All solvers failed to meet the convergence test for tolerance %s in history-based profiles.', tolerance_str));
        end
        if ~is_out_drawable && ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', sprintf('All solvers failed to meet the convergence test for tolerance %s in output-based profiles.', tolerance_str));
        end

        % Draw the profiles.
        if ~isempty(eval_report), eval_report.addConvergence(tolerance, work_hist, work_out, report_problem_ids); end
        cell_axs_summary_out = {};
        if is_perf && is_data && is_log_ratio
            cell_axs_summary_hist = {axs_summary(i_tol), axs_summary(i_tol + max_tol_order), ...
            axs_summary(i_tol + 2 * max_tol_order)};
            if is_output_based
                cell_axs_summary_out = {axs_summary(i_tol + 3 * max_tol_order), ...
                axs_summary(i_tol + 4 * max_tol_order), axs_summary(i_tol + 5 * max_tol_order)};
            end
        elseif (is_perf && is_data) || (is_perf && is_log_ratio) || (is_data && is_log_ratio)
            cell_axs_summary_hist = {axs_summary(i_tol), axs_summary(i_tol + max_tol_order)};
            if is_output_based
                cell_axs_summary_out = {axs_summary(i_tol + 2 * max_tol_order), ...
                axs_summary(i_tol + 3 * max_tol_order)};
            end
        elseif is_perf || is_data || is_log_ratio
            cell_axs_summary_hist = {axs_summary(i_tol)};
            if is_output_based
                cell_axs_summary_out = {axs_summary(i_tol + max_tol_order)};
            end
        else
            cell_axs_summary_hist = {};
            cell_axs_summary_out = {};
        end

        hist_graphics_ok = true; out_graphics_ok = true;
        hist_graphics_cause = ''; out_graphics_cause = '';
        fig_perf_hist = []; fig_data_hist = []; fig_log_ratio_hist = [];
        fig_perf_out = []; fig_data_out = []; fig_log_ratio_out = [];
        if is_hist_drawable
            if isempty(eval_report)
                [fig_perf_hist, fig_data_hist, fig_log_ratio_hist, curves{i_tol}.hist, hist_graphics_ok] = drawProfiles(work_hist, problem_dims_merged, solver_names, tolerance_latex, cell_axs_summary_hist, true, is_perf, is_data, is_log_ratio, drawing_options, curves{i_tol}.hist);
            else
                [fig_perf_hist, fig_data_hist, fig_log_ratio_hist, curves{i_tol}.hist, hist_graphics_ok, presentation, hist_graphics_cause] = drawProfiles(work_hist, problem_dims_merged, solver_names, tolerance_latex, cell_axs_summary_hist, true, is_perf, is_data, is_log_ratio, drawing_options, curves{i_tol}.hist);
                eval_report.addProfilePresentation(presentation, i_tol, 'history');
            end
        end
        % Replacing a guard closes the (already closed) figures of the
        % previous tolerance; an error closes those of this one.
        hist_guard = onCleanup(@() closeFigures({fig_perf_hist, fig_data_hist, fig_log_ratio_hist})); %#ok<NASGU>
        if is_out_drawable
            if isempty(eval_report)
                [fig_perf_out, fig_data_out, fig_log_ratio_out, curves{i_tol}.out, out_graphics_ok] = drawProfiles(work_out, problem_dims_merged, solver_names, tolerance_latex, cell_axs_summary_out, is_output_based, is_perf, is_data, is_log_ratio, drawing_options, curves{i_tol}.out);
            else
                [fig_perf_out, fig_data_out, fig_log_ratio_out, curves{i_tol}.out, out_graphics_ok, presentation, out_graphics_cause] = drawProfiles(work_out, problem_dims_merged, solver_names, tolerance_latex, cell_axs_summary_out, is_output_based, is_perf, is_data, is_log_ratio, drawing_options, curves{i_tol}.out);
                eval_report.addProfilePresentation(presentation, i_tol, 'output');
            end
        end
        out_guard = onCleanup(@() closeFigures({fig_perf_out, fig_data_out, fig_log_ratio_out})); %#ok<NASGU>

        if ~hist_graphics_ok || ~out_graphics_ok
            native_graphics = false;
            drawing_options.(ProfileOptionKey.SCORE_ONLY.value) = true;
            is_perf = false; is_data = false; is_log_ratio = false;
            if ~isempty(eval_report)
                if hist_graphics_ok, render_cause = out_graphics_cause; else, render_cause = hist_graphics_cause; end
                eval_report.recordRendering('failed', struct('scope', 'profiles', 'tolerance_index', i_tol, 'cause', render_cause), 'native_profile_render_failed');
            end
        end

        % Clear working memory.
        clear work_hist;
        clear work_out;

        if native_graphics
          for native_figure = {fig_perf_hist,fig_data_hist,fig_log_ratio_hist,fig_perf_out,fig_data_out,fig_log_ratio_out}
              if ~isempty(native_figure{1}) && isgraphics(native_figure{1})
                  try
                      applyPlotOptions(native_figure{1},profile_options);
                  catch cause
                      if ~isempty(eval_report), eval_report.recordExportFailure(cause); end
                      rethrow(cause);
                  end
              end
          end
          try
            % User callbacks may change TMPDIR after the initial capability
            % query. Re-check before native export so the existing catch can
            % use portable output instead of entering a known renderer hang.
            assert(hasNativeGraphics(), 'OptiProfiler:NativeGraphicsUnavailable', ...
                'Native export is not safe in the current graphics environment.');
            if is_hist_drawable
                pdf_perf_hist = fullfile(path_perf_hist, ['perf_hist_', int2str(i_tol), '.pdf']);
                figure_perf_hist = fullfile(path_figs, ['perf_hist_', int2str(i_tol), '.fig']);
                exportGraphicsBounded(fig_perf_hist, pdf_perf_hist, 'ContentType', 'vector');
                savefig(fig_perf_hist, figure_perf_hist);
                pdf_data_hist = fullfile(path_data_hist, ['data_hist_', int2str(i_tol), '.pdf']);
                figure_data_hist = fullfile(path_figs, ['data_hist_', int2str(i_tol), '.fig']);
                exportGraphicsBounded(fig_data_hist, pdf_data_hist, 'ContentType', 'vector');
                savefig(fig_data_hist, figure_data_hist);
            end
            if is_out_drawable
                pdf_perf_out = fullfile(path_perf_out, ['perf_out_', int2str(i_tol), '.pdf']);
                figure_perf_out = fullfile(path_figs, ['perf_out_', int2str(i_tol), '.fig']);
                exportGraphicsBounded(fig_perf_out, pdf_perf_out, 'ContentType', 'vector');
                savefig(fig_perf_out, figure_perf_out);
                pdf_data_out = fullfile(path_data_out, ['data_out_', int2str(i_tol), '.pdf']);
                figure_data_out = fullfile(path_figs, ['data_out_', int2str(i_tol), '.fig']);
                exportGraphicsBounded(fig_data_out, pdf_data_out, 'ContentType', 'vector');
                savefig(fig_data_out, figure_data_out);
            end
            if n_solvers == 2
                if is_hist_drawable && ~isempty(fig_log_ratio_hist)
                    pdf_log_ratio_hist = fullfile(path_log_ratio_hist, ['log-ratio_hist_', int2str(i_tol), '.pdf']);
                    figure_log_ratio_hist = fullfile(path_figs, ['log-ratio_hist_', int2str(i_tol), '.fig']);
                    exportGraphicsBounded(fig_log_ratio_hist, pdf_log_ratio_hist, 'ContentType', 'vector');
                    savefig(fig_log_ratio_hist, figure_log_ratio_hist);
                end
                if is_out_drawable && ~isempty(fig_log_ratio_out)
                    pdf_log_ratio_out = fullfile(path_log_ratio_out, ['log-ratio_out_', int2str(i_tol), '.pdf']);
                    figure_log_ratio_out = fullfile(path_figs, ['log-ratio_out_', int2str(i_tol), '.fig']);
                    exportGraphicsBounded(fig_log_ratio_out, pdf_log_ratio_out, 'ContentType', 'vector');
                    savefig(fig_log_ratio_out, figure_log_ratio_out);
                end
            end
            if i_tol == 1
                if is_hist_drawable
                    exportGraphicsBounded(fig_perf_hist, pdf_perf_hist_summary, 'ContentType', 'vector');
                    exportGraphicsBounded(fig_data_hist, pdf_data_hist_summary, 'ContentType', 'vector');
                    if n_solvers == 2 && ~isempty(fig_log_ratio_hist)
                        exportGraphicsBounded(fig_log_ratio_hist, pdf_log_ratio_hist_summary, 'ContentType', 'vector');
                    end
                end
                if is_out_drawable
                    exportGraphicsBounded(fig_perf_out, pdf_perf_out_summary, 'ContentType', 'vector');
                    exportGraphicsBounded(fig_data_out, pdf_data_out_summary, 'ContentType', 'vector');
                    if n_solvers == 2 && ~isempty(fig_log_ratio_out)
                        exportGraphicsBounded(fig_log_ratio_out, pdf_log_ratio_out_summary, 'ContentType', 'vector');
                    end
                end
            else
                if is_hist_drawable
                    exportGraphicsBounded(fig_perf_hist, pdf_perf_hist_summary, 'ContentType', 'vector', 'Append', true);
                    exportGraphicsBounded(fig_data_hist, pdf_data_hist_summary, 'ContentType', 'vector', 'Append', true);
                    if n_solvers == 2 && ~isempty(fig_log_ratio_hist)
                        exportGraphicsBounded(fig_log_ratio_hist, pdf_log_ratio_hist_summary, 'ContentType', 'vector', 'Append', true);
                    end
                end
                if is_out_drawable
                    exportGraphicsBounded(fig_perf_out, pdf_perf_out_summary, 'ContentType', 'vector', 'Append', true);
                    exportGraphicsBounded(fig_data_out, pdf_data_out_summary, 'ContentType', 'vector', 'Append', true);
                    if n_solvers == 2 && ~isempty(fig_log_ratio_out)
                        exportGraphicsBounded(fig_log_ratio_out, pdf_log_ratio_out_summary, 'ContentType', 'vector', 'Append', true);
                    end
                end
            end

            if i_tol == 1
                try
                    if is_hist_drawable
                        addToReadme(path_readme_feature, 'perf_hist.pdf', 'File, the summary PDF of history-based performance profiles for all tolerances.');
                        addToReadme(path_readme_feature, 'data_hist.pdf', 'File, the summary PDF of history-based data profiles for all tolerances.');
                        if n_solvers == 2 && ~isempty(fig_log_ratio_hist)
                            addToReadme(path_readme_feature, 'log-ratio_hist.pdf', 'File, the summary PDF of history-based log-ratio profiles for all tolerances.');
                        end
                    end
                    if is_out_drawable
                        addToReadme(path_readme_feature, 'perf_out.pdf', 'File, the summary PDF of output-based performance profiles for all tolerances.');
                        addToReadme(path_readme_feature, 'data_out.pdf', 'File, the summary PDF of output-based data profiles for all tolerances.');
                        if n_solvers == 2 && ~isempty(fig_log_ratio_out)
                            addToReadme(path_readme_feature, 'log-ratio_out.pdf', 'File, the summary PDF of output-based log-ratio profiles for all tolerances.');
                        end
                    end
                catch
                end
            end
          catch cause
            % An export backend can fail after figure creation succeeded.
            % Finish computing all curves, then publish portable SVGs below.
            native_graphics = false;
            drawing_options.(ProfileOptionKey.SCORE_ONLY.value) = true;
            printOptiProfilerMessage('WARNING', sprintf('Native profile export failed; using SVG fallback: %s', cause.message));
            if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'profiles', 'tolerance_index', i_tol, 'cause', cause.identifier), 'native_profile_export_failed'); end
          end
        end

        % Close the figures. A failed export may already have destroyed them
        % (for example, when the graphics process exits), and closing an
        % invalid figure would abort the SVG fallback below.
        for native_figure = {fig_perf_hist,fig_data_hist,fig_log_ratio_hist,fig_perf_out,fig_data_out,fig_log_ratio_out}
            if ~isempty(native_figure{1}) && isgraphics(native_figure{1})
                close(native_figure{1});
            end
        end
    end

    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf('\n');
        printOptiProfilerMessage('INFO', 'All single profiles are created.');
    end
    
    % Record the names of the problems all the solvers failed to meet the convergence test for every tolerance.
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        try
            max_name_length = max(cellfun(@length, problem_names_merged));
            fid = fopen(path_report, 'a');
            fprintf(fid, "\n");
            fprintf(fid, "## Problems among all the libraries that all the solvers failed to meet the convergence test for each tolerance and each run\n");
            if (any(solvers_all_diverge_hist(:)) || any(solvers_all_diverge_out(:)))
                for i_tol = 1:profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value)
                    tolerance = tolerances(i_tol);
                    tolerance_str = formatFloatScientificLatex(tolerance, 1);
                    for i_run = 1:n_runs
                        if any(solvers_all_diverge_hist(:, i_run, i_tol))
                            fprintf(fid, "\n");
                            fprintf(fid, "History-based  tol = %-8s run = %-3d:\t\t", tolerance_str, i_run);
                            for i_problem = 1:n_problems
                                if solvers_all_diverge_hist(i_problem, i_run, i_tol)
                                    fprintf(fid, "%-*s ", max_name_length, problem_names_merged{i_problem});
                                end
                            end
                        end
                        if any(solvers_all_diverge_out(:, i_run, i_tol))
                            fprintf(fid, "\n");
                            fprintf(fid, "Output-based   tol = %-8s run = %-3d:\t\t", tolerance_str, i_run);
                            for i_problem = 1:n_problems
                                if solvers_all_diverge_out(i_problem, i_run, i_tol)
                                    fprintf(fid, "%-*s ", max_name_length, problem_names_merged{i_problem});
                                end
                            end
                        end
                    end
                end
                fprintf(fid, "\n");
            else
                fprintf(fid, "\n");
                fprintf(fid, "This part is empty.\n");
            end

            % Report the Inf-initial convention separately from undefined
            % initial values, which cannot establish a convergence test.
            fprintf(fid, "\n");
            fprintf(fid, "## Problems with merit_init = phi(x_0) = Inf (valid evaluations accepted by the Inf-initial convention)\n");
            if any(merit_init_inf_mask(:))
                for i_run = 1:n_runs
                    if any(merit_init_inf_mask(:, i_run))
                        fprintf(fid, "\n");
                        fprintf(fid, "run = %-3d:\t\t", i_run);
                        for i_problem = 1:n_problems
                            if merit_init_inf_mask(i_problem, i_run)
                                fprintf(fid, "%-*s ", max_name_length, problem_names_merged{i_problem});
                            end
                        end
                    end
                end
                fprintf(fid, "\n");
            else
                fprintf(fid, "\n");
                fprintf(fid, "This part is empty.\n");
            end

            fprintf(fid, "\n## Problems with undefined initial objective, constraint or merit (not assessable; not declared passing)\n");
            if any(invalid_initial(:))
                for i_run = 1:n_runs
                    names = problem_names_merged(invalid_initial(:, i_run));
                    if ~isempty(names)
                        fprintf(fid, "\nrun = %-3d:\t\t%s\n", i_run, strjoin(names, ' '));
                    end
                end
            else
                fprintf(fid, "\nThis part is empty.\n");
            end

            % Merge the per-(problem, solver, run) diagnostic flags
            % across problem libraries so they share the same problem
            % index space as problem_names_merged. Default to all-false
            % arrays for older saved data that does not contain these
            % fields (kept for backward compatibility).
            solver_abnormal_terminations_merged = false(n_problems, n_solvers, n_runs);
            solver_output_fallbacks_merged = false(n_problems, n_solvers, n_runs);
            % Experiments saved before these runs were recorded apart list them with the failures.
            solver_evaluation_limit_stops_merged = false(n_problems, n_solvers, n_runs);
            limit_stops_recorded = true;
            row_offset = 0;
            for i_plib = 1:size(results_plibs, 2)
                results_plib = results_plibs{i_plib};
                if isempty(fieldnames(results_plib))
                    continue;
                end
                n_p = size(results_plib.fun_histories, 1);
                if isfield(results_plib, 'solver_abnormal_terminations')
                    solver_abnormal_terminations_merged(row_offset+1:row_offset+n_p, :, :) = results_plib.solver_abnormal_terminations;
                end
                if isfield(results_plib, 'solver_output_fallbacks')
                    solver_output_fallbacks_merged(row_offset+1:row_offset+n_p, :, :) = results_plib.solver_output_fallbacks;
                end
                if isfield(results_plib, 'solver_evaluation_limit_stops')
                    solver_evaluation_limit_stops_merged(row_offset+1:row_offset+n_p, :, :) = results_plib.solver_evaluation_limit_stops;
                else
                    limit_stops_recorded = false;
                end
                row_offset = row_offset + n_p;
            end

            max_solver_name_length = max(cellfun(@length, results_plibs{1}.solver_names));

            % Solver runs that terminated abnormally (the solver call
            % raised an exception). The evaluation history collected
            % BEFORE the crash is preserved and used for the
            % history-based profiles; only the output-based profile is
            % affected (the run never passes it -- see the next section).
            % The runs that the package stopped at two times the budget
            % are not failures of a solver and have their own section.
            section_titles = {'## Solver runs that terminated abnormally (history is preserved; the output never passes the output-based test)', ...
                '## Solver runs stopped by OptiProfiler at two times the maximum number of evaluations (history is preserved; the output never passes the output-based test)'};
            section_flags = {solver_abnormal_terminations_merged & ~solver_evaluation_limit_stops_merged, solver_evaluation_limit_stops_merged};
            for i_section = 1:2
                flags = section_flags{i_section};
                fprintf(fid, "\n");
                fprintf(fid, "%s\n", section_titles{i_section});
                if any(flags(:))
                    for i_solver = 1:n_solvers
                        for i_run = 1:n_runs
                            col = flags(:, i_solver, i_run);
                            if any(col)
                                fprintf(fid, "\n");
                                fprintf(fid, "solver = %-*s  run = %-3d:\t\t", max_solver_name_length, results_plibs{1}.solver_names{i_solver}, i_run);
                                for i_problem = 1:n_problems
                                    if col(i_problem)
                                        fprintf(fid, "%-*s ", max_name_length, problem_names_merged{i_problem});
                                    end
                                end
                            end
                        end
                    end
                    fprintf(fid, "\n");
                elseif i_section == 2 && ~limit_stops_recorded
                    fprintf(fid, "\n");
                    fprintf(fid, "The loaded experiment does not record these runs apart; they are among the runs of the previous section.\n");
                else
                    fprintf(fid, "\n");
                    fprintf(fid, "This part is empty.\n");
                end
            end

            % Solver runs whose output was REPLACED by the initial point
            % because the solver did not return a usable value (raised,
            % or returned an empty value). This is an OUTPUT-BASED
            % PENALTY, not a recovery of the best point from the
            % evaluation history: such a run never passes the output-based
            % test. See solveOneProblem.m for the design rationale.
            fprintf(fid, "\n");
            fprintf(fid, "## Solver runs using the initial point as output fallback (never passes the output-based test)\n");
            if any(solver_output_fallbacks_merged(:))
                for i_solver = 1:n_solvers
                    for i_run = 1:n_runs
                        col = solver_output_fallbacks_merged(:, i_solver, i_run);
                        if any(col)
                            fprintf(fid, "\n");
                            fprintf(fid, "solver = %-*s  run = %-3d:\t\t", max_solver_name_length, results_plibs{1}.solver_names{i_solver}, i_run);
                            for i_problem = 1:n_problems
                                if col(i_problem)
                                    fprintf(fid, "%-*s ", max_name_length, problem_names_merged{i_problem});
                                end
                            end
                        end
                    end
                end
                fprintf(fid, "\n");
            else
                fprintf(fid, "\n");
                fprintf(fid, "This part is empty.\n");
            end
            fclose(fid);
        catch ME
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('INFO', 'Failed to record the problems that all the solvers failed to meet the convergence test.');
                printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(ME.message)));
            end
        end
    end

    if n_rows > 0 && ispc && isgraphics(fig_summary)
        % Check the operating system. If it is Windows, we will adjust the position, papersize, paperposition
        % of the summary figure! (MATLAB in Windows will adjust the figure size automatically when it is too large.)
        fig_summary.Position = profileFigurePosition(summary_width, summary_height);
        fig_summary.Units = 'centimeters';
        fig_summary.PaperUnits = 'centimeters';
        fig_summary.PaperSize = fig_summary.Position(3:4);
        fig_summary.PaperPosition = [0, 0, fig_summary.Position(3:4)];
        fig_summary.Children.Title.FontSize = min(fig_summary.Position(3) / 75 * 10, fig_summary.Position(3) / profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) * 3 / 75 * 10);
        if profile_options.(ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value)
            fig_summary.Children.Children(1).YLabel.FontSize = min(fig_summary.Position(4) / 30 * 4.5, fig_summary.Position(4) / n_rows * 2 / 30 * 4.5);
            fig_summary.Children.Children(2).YLabel.FontSize = min(fig_summary.Position(4) / 30 * 4.5, fig_summary.Position(4) / n_rows * 2 / 30 * 4.5);
        else
            fig_summary.Children.Children(1).YLabel.FontSize = min(fig_summary.Position(4) / 30 * 4.5, fig_summary.Position(4) / n_rows * 2 / 30 * 4.5);
        end
    end

    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        % Save `curves` to path_log.
        save(fullfile(path_log, 'curves.mat'), 'curves');
        try
            addToReadme(path_readme_log, 'curves.mat', 'File, storing the curves of the profiles.');
        catch
        end
    end

    % Per-profile rendering already happened. A later scoring callback failure
    % must not relabel those completed exports as a graphics failure.
    if ~isempty(eval_report) && ~profile_options.score_only
        eval_report.recordRendering('completed', struct('scope', 'individual_profiles'));
    end
    % Compute the `solver_scores`.
    profile_scores = computeScores(curves, profile_options);
    score_fun = profile_options.(ProfileOptionKey.SCORE_FUN.value);
    solver_scores = solverScoreVector(score_fun(profile_scores), n_solvers);
    if ~isempty(eval_report), eval_report.setProfiles(curves, solver_scores, profile_scores, solver_names, false); end
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        save(fullfile(path_log, 'profile_scores.mat'), 'profile_scores');
        try
            addToReadme(path_readme_log, 'profile_scores.mat', 'File, storing the scores of solvers on each profile.');

            fid = fopen(path_report, 'a');
            if fid < 0, error('OptiProfiler:ReportOutput','Cannot append profile scores to the report.'); end
            report_cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, "\n");
            fprintf(fid, "## Scores of the solvers\n\n");
            max_solver_name_length = max(cellfun(@length, solver_names));
            for i_solver = 1:n_solvers
                fprintf(fid, "%-*s:    %.4f\n", max_solver_name_length, solver_names{i_solver}, solver_scores(i_solver));
            end
            clear report_cleanup;
        catch
        end
    end

    if ~profile_options.(ProfileOptionKey.SILENT.value)
        % Print the scores of the solvers.
        fprintf('\n');
        printOptiProfilerMessage('INFO', 'Scores of the solvers:');
        max_solver_name_length = max(cellfun(@length, solver_names));
        for i_solver = 1:n_solvers
            format_info_str = sprintf('%%-%ds:    %%.4f', max_solver_name_length);
            printOptiProfilerMessage('INFO', sprintf(format_info_str, solver_names{i_solver}, solver_scores(i_solver)));
        end
    end

    if ~isempty(eval_report) && ~profile_options.score_only
        eval_report.setStage('rendering', 'running', 'summary_export');
    end
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && ~native_graphics
        exportPortableProfiles(curves, solver_names, profile_options, path_stamp);
    end

    if native_graphics
        % Store the summary pdf. We will name the summary pdf as "summary_stamp.pdf" and store
        % it under path_stamp. We will also put a "summary.pdf" in the path_out directory, which will
        % be a merged pdf of latest 10 "summary_stamp.pdf" under path_out following descending order
        % of their time stamps, unless a summary.pdf that OptiProfiler did not write is there.
        summary_name = ['summary_', stamp];
        if n_rows > 0
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                fprintf('\n');
                printOptiProfilerMessage('INFO', 'Start creating the summary PDF of all the profiles.');
            end
            applyPlotOptions(fig_summary,profile_options);
            try
                % score_fun runs after the per-tolerance exports and may have
                % changed the environment; do not trust the earlier flag.
                assert(hasNativeGraphics(), 'OptiProfiler:NativeGraphicsUnavailable', ...
                    'Native export is not safe in the current graphics environment.');
                if ispc
                    boundedFigureCall(fig_summary, @() print(fig_summary, fullfile(path_stamp, [summary_name, '.pdf']), '-dpdf', '-vector'));
                else
                    exportGraphicsBounded(fig_summary, fullfile(path_stamp, [summary_name, '.pdf']), 'ContentType', 'vector');
                end
                savefig(fig_summary, fullfile(path_figs, [summary_name, '.fig']));
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    printOptiProfilerMessage('INFO', 'The summary PDF of all the profiles is created.');
                end
            catch cause
                printOptiProfilerMessage('WARNING', sprintf('Native summary export failed; using SVG fallback: %s', cause.message));
                if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'summary', 'cause', cause.identifier), 'native_summary_export_failed'); end
                exportPortableProfiles(curves, solver_names, profile_options, path_stamp);
            end
        end

        try
            if isfile(fullfile(path_stamp, [summary_name, '.pdf']))
                addToReadme(path_readme_feature, [summary_name, '.pdf'], sprintf('File, the summary PDF of all the profiles for the feature ''%s''.', feature_name));
            end
        catch
        end

        % Find all summary PDF files in path_out and its immediate subfolders with the pattern "summary_*.pdf".
        summary_files = dir(fullfile(path_out, '*', 'summary_*.pdf'));
        % Accept both legacy timestamps and same-second collision suffixes.
        summary_keys = NaN(numel(summary_files), 2);
        for i_file = 1:numel(summary_files)
            token = regexp(summary_files(i_file).name, '(\d{8}_\d{6}(?:_\d{3,})?)\.pdf$', 'tokens', 'once');
            if ~isempty(token)
                summary_keys(i_file, :) = parseExperimentTimeStamp(token{1});
            end
        end
        valid_summary = all(isfinite(summary_keys), 2);
        summary_files = summary_files(valid_summary);
        [~, idx] = sortrows(summary_keys(valid_summary, :), [-1, -2]);
        summary_files = summary_files(idx);
        % Keep only the latest 10 summary PDF files.
        summary_files = summary_files(1:min(10, numel(summary_files)));
        path_aggregate = fullfile(path_out, 'summary.pdf');
        publish_aggregate = isManagedSummary(path_aggregate);
        if ~publish_aggregate
            % For example, a load from a working directory that holds the
            % user's own summary.pdf. Leave that file untouched.
            printOptiProfilerMessage('WARNING', sprintf(['%s has no matching OptiProfiler record and may be a user file, so ', ...
                'it is left unchanged and the combined summary of the latest runs is not updated. Move or delete it to let ', ...
                'OptiProfiler maintain it again. The summary of this run is in %s.'], pathForLog(path_aggregate), pathForLog(path_stamp)));
            if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'summary_pdf_aggregate'), 'summary_pdf_not_owned'); end
        end
        try
            % Without a summary of any run there is nothing to merge: every summarize option can be off.
            if publish_aggregate && ~isempty(summary_files)
                % Each run owns its staging directory. Concurrent benchmark calls
                % must not stage or delete temporary PDFs in the shared path_out.
                path_staging = fullfile(path_stamp, '.summary_merge');
                mkdir(path_staging);
                cleanup_summary = onCleanup(@() cleanupSummaryStaging(path_staging));
                for i_file = 1:numel(summary_files)
                    copyfile(fullfile(summary_files(i_file).folder, summary_files(i_file).name), ...
                        fullfile(path_staging, sprintf('%03d.pdf', i_file)));
                end
                mergePdfs(path_staging, 'summary.pdf', path_staging);
                % A same-filesystem atomic replacement preserves the old aggregate
                % if merging/replacement fails and prevents readers seeing a gap.
                atomicReplaceFile(fullfile(path_staging, 'summary.pdf'), path_aggregate);
                recordManagedSummary(path_aggregate);
            end
        catch ME
            % Missing output is actionable even in silent mode. Preserve full
            if ~isempty(eval_report), eval_report.recordRendering('failed', struct('scope', 'summary_pdf_merge'), 'summary_pdf_merge_failed'); end
            % backend diagnostics and provide a visible current-run fallback.
            printOptiProfilerMessage('WARNING', sprintf('Could not merge the summary PDFs: %s', ME.message));
            if isfile(fullfile(path_staging, 'summary.pdf'))
                printOptiProfilerMessage('WARNING', sprintf('Completed unpublished summary retained at: %s', pathForLog(fullfile(path_staging, 'summary.pdf'))));
            end
            writeGraphicsIndex(path_stamp, ['PDF aggregation failed; individual plots are available below. ', ME.message]);
            fid = fopen(fullfile(path_log, 'pdf_merge_failure.txt'), 'w');
            if fid >= 0
                fprintf(fid, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
                fclose(fid);
            end
        end
        clear cleanup_summary;
    end
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && isfile(fullfile(path_stamp, 'summary.svg'))
        addToReadme(path_readme_feature, 'summary.svg', 'File, the summary of the profiles as one SVG chart, written when native MATLAB graphics or the PDF export are unavailable.');
    end
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value) && isfile(fullfile(path_stamp, 'summary.html'))
        % Index creation can follow a failed probe, export, or PDF merge.
        addToReadme(path_readme_feature, 'summary.html', 'File, fallback plot summary/index linking the available SVG or PDF charts.');
    end
    clear warning_cleanup;
    if ~isempty(eval_report) && ~profile_options.score_only
        eval_report.recordRendering('completed', struct('scope', 'profiles'));
    end

    % Close the figures (the summary figure may be gone after a failed export).
    if n_rows > 0 && isgraphics(fig_summary)
        close(fig_summary);
    end

    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf('\n');
        printOptiProfilerMessage('INFO', sprintf('Finished creating profiles with the "%s" feature.', feature_name));
        if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
            fprintf('\n**********************************************************************\n');
            if isfile(fullfile(path_stamp, 'summary.html'))
                printOptiProfilerMessage('INFO', sprintf('Plot summary/index is saved as: %s', pathForLog(fullfile(path_stamp, 'summary.html'))));
            elseif exist('summary_name', 'var') && isfile(fullfile(path_stamp, [summary_name, '.pdf']))
                printOptiProfilerMessage('INFO', sprintf('Summary PDF of the profiles is saved as: %s', pathForLog(fullfile(path_stamp, [summary_name, '.pdf']))));
            end
            fprintf('\n');
            if native_graphics
                printOptiProfilerMessage('INFO', sprintf('Single profiles are stored in: %s', pathForLog(fullfile(path_stamp, 'detailed_profiles'))));
            else
                printOptiProfilerMessage('INFO', sprintf('Portable profiles are stored in: %s', pathForLog(path_stamp)));
            end
            fprintf('\n');
            printOptiProfilerMessage('INFO', sprintf('Report of the experiment is saved as: %s', pathForLog(path_report)));
            fprintf('\n');
            printOptiProfilerMessage('INFO', sprintf('Check the README file for more information about the experiment and the results: %s', pathForLog(path_readme_feature)));
            fprintf('\n***********************************************************************\n');
        end
    end

    % Close the diary file.
    if ~profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        diary off;
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%% Subfunctions for the main function %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Following one function is modified from the code provided by Benjamin Großmann (2024). Merge PDF-Documents
% (https://www.mathworks.com/matlabcentral/fileexchange/89127-merge-pdf-documents), MATLAB Central
% File Exchange. Retrieved November 12, 2024.
function mergePdfs(file_path, output_file_name, output_path)

    fileNames = dir(fullfile(file_path, '*.pdf'));
    fileNames = {fileNames.name};
    fileNames = cellfun(@(f) fullfile(file_path, f), fileNames, 'UniformOutput', false);
    output_file = fullfile(output_path, output_file_name);

    if isempty(fileNames)
        error("MATLAB:benchmark:mergePdfsNoPdfFiles", "No PDF files were found in '%s'.", file_path);
    end

    [merged, failure_messages] = mergePdfsWithPdfbox(fileNames, output_file);
    if ~merged
        [merged, failure_messages] = mergePdfsWithExternalTools(fileNames, output_file, failure_messages);
    end
    if ~merged
        error("MATLAB:benchmark:mergePdfsNoBackend", ...
            "Could not merge PDF files because no supported PDF merge backend succeeded. " + ...
            "Tried Apache PDFBox, qpdf, pdfunite, and Ghostscript. " + ...
            "Please install one of these tools or add a compatible PDFBox jar to the MATLAB Java class path. Details: %s", ...
            strjoin(failure_messages, " | "));
    end
end

function [merged, failure_messages] = mergePdfsWithPdfbox(fileNames, output_file)
    merged = false;
    failure_messages = strings(0);
    % R2024b and R2025a (the releases inspected) bundle Apache PDFBox 2.0.24;
    % R2026a removed it (MathWorks Support), and a user may add a PDFBox 2.x
    % jar with javaaddpath. The guarded
    % call below is therefore the only capability test (no class-path name
    % heuristics); an unresolved org.apache.pdfbox name is reported as the
    % absent dependency it is, so pdf_merge_failure.txt and the report stay
    % actionable.
    if ~usejava('jvm')
        failure_messages(end + 1) = "PDFBox: unavailable without a JVM";
        return;
    end
    temp_output = [tempname(fileparts(output_file)), '.pdf'];
    cleanup_temp_output = onCleanup(@() deleteFileIfExists(temp_output));
    try
        memSet = org.apache.pdfbox.io.MemoryUsageSetting.setupMainMemoryOnly();
        merger = org.apache.pdfbox.multipdf.PDFMergerUtility;
        % The page order of the merged document is the order of the
        % addSource calls; a plain loop makes that order explicit (cellfun
        % does not promise an evaluation order).
        for i_file = 1:numel(fileNames)
            merger.addSource(fileNames{i_file});
        end
        merger.setDestinationFileName(temp_output);
        merger.mergeDocuments(memSet);
        movefile(temp_output, output_file, 'f');
        merged = true;
    catch ME
        message = string(ME.message);
        if contains(message, "org.apache.pdfbox") && (contains(message, "Unable to resolve") || contains(message, "Undefined"))
            message = "the org.apache.pdfbox 2.x classes are not on the Java class path (MATLAB R2026a and later do not bundle PDFBox; " + ...
                "add a PDFBox 2.x jar with javaaddpath or install qpdf, pdfunite or Ghostscript): " + message;
        end
        failure_messages(end + 1) = "PDFBox: " + message;
    end
end

function [merged, failure_messages] = mergePdfsWithExternalTools(fileNames, output_file, failure_messages)
    merged = false;
    command_builders = {
        @buildQpdfCommand
        @buildPdfuniteCommand
        @buildGhostscriptCommand
    };
    tool_names = ["qpdf", "pdfunite", "Ghostscript"];

    for i_tool = 1:numel(command_builders)
        temp_output = [tempname(fileparts(output_file)), '.pdf'];
        cleanup_temp_output = onCleanup(@() deleteFileIfExists(temp_output));
        command = command_builders{i_tool}(fileNames, temp_output);
        [status, output] = runPdfToolCommand(command, temp_output);
        if status == 0 && isfile(temp_output)
            movefile(temp_output, output_file, 'f');
            merged = true;
            return;
        end
        output = string(strtrim(output));
        if status == 0 && ~isfile(temp_output)
            output = "command reported success without producing a PDF output";
        end
        if strlength(output) == 0
            output = "command failed or was not found";
        end
        failure_messages(end + 1) = tool_names(i_tool) + ": " + output; %#ok<AGROW>
        clear cleanup_temp_output;
    end
end

function command = buildQpdfCommand(fileNames, output_file)
    command = strjoin(["qpdf", "--empty", "--pages", shellQuote(fileNames), "--", shellQuote(output_file)], " ");
end

function command = buildPdfuniteCommand(fileNames, output_file)
    command = strjoin(["pdfunite", shellQuote(fileNames), shellQuote(output_file)], " ");
end

function command = buildGhostscriptCommand(fileNames, output_file)
    if ispc
        executable = "gswin64c";
    else
        executable = "gs";
    end
    command = strjoin([executable, "-dBATCH", "-dNOPAUSE", "-q", "-sDEVICE=pdfwrite", ...
        "-sOutputFile=" + shellQuote(output_file), shellQuote(fileNames)], " ");
end

function quoted = shellQuote(values)
    values = string(values);
    if ispc
        quoted = '"' + replace(values, '"', '\"') + '"';
    else
        quoted = "'" + replace(values, "'", "'\''") + "'";
    end
end

function deleteFileIfExists(file)
    if isfile(file)
        delete(file);
    end
end

function managed = isManagedSummary(aggregate)
    % The aggregate may be (re)written only if it is absent or is still the
    % file that recordManagedSummary recorded when OptiProfiler published it.
    % A file of that name without a matching record (a user's file, or one
    % written by a version without records) is not OptiProfiler's to replace.
    managed = ~isfile(aggregate) && ~isfolder(aggregate);
    if managed
        return
    end
    try
        record = strsplit(strtrim(fileread(summaryRecordFile(aggregate))), newline);
        info = dir(aggregate);
        managed = isscalar(info) && ~info.isdir && strcmp(record{1}, 'OptiProfiler summary.pdf aggregate') && ...
            (isequal(record(2:end), {['sha256=', summaryHash(aggregate)]}) || ...
            isequal(record(2:end), {sprintf('bytes=%d', info.bytes), sprintf('datenum=%.17g', info.datenum)}));
    catch
        managed = false;
    end
end

function hash = summaryHash(aggregate)
    % Empty where no hash is available. The record then holds the size and
    % the modification time, as the records of earlier builds do.
    try
        hash = optiprofiler_internal.EvalReport.sha256(aggregate);
    catch
        hash = '';
    end
end

function recordManagedSummary(aggregate)
    % Record the identity of the aggregate just published. A missing record
    % only makes the next run leave the aggregate unchanged.
    record = char(summaryRecordFile(aggregate));
    staging = [record, '.tmp'];
    fid = -1;
    try
        info = dir(aggregate);
        hash = summaryHash(aggregate);
        fid = fopen(staging, 'w');
        assert(fid >= 0, 'OptiProfiler:SummaryRecord', 'Cannot write %s.', staging);
        if isempty(hash)
            fprintf(fid, 'OptiProfiler summary.pdf aggregate\nbytes=%d\ndatenum=%.17g\n', info.bytes, info.datenum);
        else
            fprintf(fid, 'OptiProfiler summary.pdf aggregate\nsha256=%s\n', hash);
        end
        closed = fclose(fid);
        fid = -1;
        assert(closed == 0, 'OptiProfiler:SummaryRecord', 'Cannot close %s.', staging);
        [ok, message] = movefile(staging, record, 'f');
        assert(ok, 'OptiProfiler:SummaryRecord', '%s', message);
    catch cause
        if fid >= 0, fclose(fid); end
        if isfile(staging), delete(staging); end
        printOptiProfilerMessage('WARNING', sprintf('Could not record that OptiProfiler wrote %s; later runs will leave it unchanged: %s', aggregate, cause.message));
    end
end

function record = summaryRecordFile(aggregate)
    record = fullfile(fileparts(aggregate), '.summary.pdf.optiprofiler');
end

function cleanupSummaryStaging(folder)
    % Keep a completed merged file if final publication failed. Successful
    % atomic publication consumes it; incomplete backend work is disposable.
    if isfolder(folder) && ~isfile(fullfile(folder, 'summary.pdf'))
        rmdir(folder, 's');
    end
end

function solver_scores = solverScoreVector(solver_scores, n_solvers)
    % One real score per solver, checked before any score is reported,
    % printed or saved. A row or a column is kept as returned; another array
    % whose n_solvers values lie along one dimension becomes a column.
    if ~(isnumeric(solver_scores) && isreal(solver_scores))
        kind = class(solver_scores);
        if isnumeric(solver_scores), kind = ['complex ', kind]; end
        error("MATLAB:benchmark:score_funOutputNotReal", ...
            "The option `score_fun` must return real numeric scores, one per solver; it returned a value of class %s.", kind);
    end
    if numel(solver_scores) ~= n_solvers || nnz(size(solver_scores) ~= 1) > 1
        error("MATLAB:benchmark:score_funOutputWrongSize", ...
            "The option `score_fun` must return one score per solver, i.e. a vector of length %d; it returned size %s.", ...
            n_solvers, strjoin(arrayfun(@num2str, size(solver_scores), 'UniformOutput', false), 'x'));
    end
    if ~isvector(solver_scores)
        solver_scores = solver_scores(:);
    end
    % A sparse vector is one score per solver, but the report cannot encode it.
    solver_scores = full(solver_scores);
end

function closeFigures(figures)
    % Close the given figures of this call that are still open; never raise.
    for k = 1:numel(figures)
        try
            if ~isempty(figures{k}) && isgraphics(figures{k})
                close(figures{k});
            end
        catch
        end
    end
end

function rejectProblemWithLoad(options)
    % A load reanalyses saved data and executes no solver. Refuse a problem
    % before any output instead of ignoring it or solving it.
    if isfield(options, 'problem')
        error("MATLAB:benchmark:ProblemWithLoad", "The options `load` and `problem` cannot be combined: `load` reanalyses a saved experiment without solving any problem.");
    end
end

function merit_failure = meritFailure(merit_error)
    % The error raised after a merit callback failed on completed solver
    % results; the callback's own error is kept as the cause.
    merit_failure = MException("MATLAB:benchmark:merit_fun_error", "Error occurred while calculating the merit values. Please check the merit function.");
    merit_failure = merit_failure.addCause(merit_error);
end
