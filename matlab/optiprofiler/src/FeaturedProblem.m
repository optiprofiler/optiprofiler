classdef FeaturedProblem < Problem
%FEATUREDPROBLEM is a subclass of Problem class and defines an optimization problem
%   with a specific feature.
%
%   Problem and its subclass FEATUREDPROBLEM describe the following
%   optimization problem:
%
%       min fun(x)
%       s.t. xl <= x <= xu,
%            aub * x <= bub,
%            aeq * x = beq,
%            cub(x) <= 0,
%            ceq(x) = 0,
%       with initial point x0.
%
%   FEATUREDPROBLEM should be initialized by the following signature:
%
%       FP = FEATUREDPROBLEM(P, F, MAX_EVAL, SEED);
%
%   where the return FP is an instance of FEATUREDPROBLEM, the input P is an
%   instance of Problem, the input F is an instance of Feature, the input
%   MAX_EVAL is a positive integer, and the input SEED is a nonnegative integer
%   seed less than 2^32.
%
%   The output FP contains the following properties:
%
%       - problem: the original optimization problem.
%       - feature: the feature applied to the optimization problem.
%       - max_eval: the maximum number of function evaluations.
%       - seed: the seed for the random number generator.
%       - fun_hist: the history of the evaluated objective function values.
%       - cub_hist: the history of the evaluated nonlinear inequality
%         constraints.
%       - ceq_hist: the history of the evaluated nonlinear equality
%         constraints.
%       - maxcv_hist: the history of the maximum constraint violation.
%       - n_eval_fun: the minimum between the number of objective function
%         evaluations and max_eval.
%       - n_eval_cub: the minimum between the number of nonlinear inequality
%         constraint evaluations and max_eval.
%       - n_eval_ceq: the minimum between the number of nonlinear equality
%         constraint evaluations and max_eval.
%       - fun_init: the objective function value at the initial point.
%       - maxcv_init: the maximum constraint violation at the initial point.
%
%   The output FP contains all the methods of Problem, but the methods `fun`,
%   `cub`, `ceq`, and `maxcv` are modified by the input Feature.
%
%   Note the following two points.
%
%   1. When the number of function evaluations reaches the input MAX_EVAL, the
%   methods `fun`, `cub`, and `ceq` will return the values of the objective
%   function and constraints at the point where the maximum number of function
%   evaluations is reached, respectively.
%
%   2. When the number of function evaluations reaches two times the input
%   MAX_EVAL, the methods `fun`, `cub`, and `ceq` will raise an error
%   to terminate the optimization process.
%
%   3. The derivative methods `grad`, `hess`, `jcub`, `jceq`, `hcub` and `hceq`
%   return the derivatives of the original problem with respect to the
%   variables the solver works in. A feature that changes the variables by
%   x = A * y + b ('permuted', 'linearly_transformed', 'custom' with
%   mod_affine) applies the chain rule at the point x: `grad` is A' * grad(x),
%   `hess` is A' * hess(x) * A, `jcub` and `jceq` are J(x) * A, and every
%   element of `hcub` and `hceq` is A' * H(x) * A. Every other feature leaves
%   them as they are. They are never derivatives of the observed values:
%   noise, truncation, NaN, a mesh or a custom mod_fun, mod_cub or mod_ceq do
%   not enter them. They cost no evaluation and record no history, and a
%   derivative the problem does not provide stays empty. `benchmark` passes no
%   derivative to a solver.
%

    properties (GetAccess = public, SetAccess = private)

        problem
        feature
        max_eval
        seed
        fun_hist
        cub_hist
        ceq_hist
        maxcv_hist
        fun_init
        maxcv_init
    end

    properties (GetAccess = private, SetAccess = private)

        real_n_eval_fun
        real_n_eval_cub
        real_n_eval_ceq
        last_fun
        last_cub
        last_ceq
        % Whether the object serves a solver of `benchmark` (see recordRun).
        serves_a_run = false
    end

    properties (GetAccess = private, SetAccess = private, Transient)

        % True in the object itself. MATLAB does not copy a transient property to a worker of a
        % parallel pool or to a file, so that a copy finds the default here.
        is_the_original = false
    end

    properties (Hidden, GetAccess = public, SetAccess = private)

        % Whether an evaluation was refused at two times max_eval. `benchmark` reports a run that
        % ends this way apart from the failures of a solver.
        evaluation_limit_reached = false
    end

    properties (Dependent)

        n_eval_fun
        n_eval_cub
        n_eval_ceq
    end

    methods

        function obj = FeaturedProblem(problem, feature, max_eval, seed)
            %{
            Initialize an optimization problem with a specific feature.

            Parameters
            ----------
            problem : Problem
                The original optimization problem.
            feature : Feature
                The feature to apply to the optimization problem.
            max_eval : int
                The maximum number of function evaluations.
            seed : int
                The seed for the random number generator.
            %}

            % Preprocess the problem and the feature.
            if ~isa(problem, 'Problem')
                error("MATLAB:FeaturedProblem:NotProblemClass", "The first argument of `FeaturedProblem` must be an instance of the class Problem.");
            end
            if ~isa(feature, 'Feature')
                error("MATLAB:FeaturedProblem:NotFeatureClass", "The second argument of `FeaturedProblem` must be an instance of the class Feature.");
            end

            % Preprocess the maximum number of function evaluations.
            if ~(isintegerscalar(max_eval) && max_eval > 0)
                error("MATLAB:FeaturedProblem:max_evalNotPositiveInteger", "The argument `max_eval` of `FeaturedProblem` must be a positive integer.");
            end

            % Preprocess the seed.
            if ~(isintegerscalar(seed) && seed >= 0 && seed < 2^32)
                error("MATLAB:FeaturedProblem:seedNotNonnegativeInteger", "The argument `seed` of `FeaturedProblem` must be a nonnegative integer seed less than 2^32");
            end

            pb_struct = struct();
            pb_struct.name = problem.name;
            % Modify the initial point.
            pb_struct.x0 = feature.modifier_x0(seed, problem);
            % Modify the bounds.
            [pb_struct.xl, pb_struct.xu] = feature.modifier_bounds(seed, problem);
            % Modify the linear inequality constraints.
            [pb_struct.aub, pb_struct.bub] = feature.modifier_linear_ub(seed, problem);
            % Modify the linear equality constraints.
            [pb_struct.aeq, pb_struct.beq] = feature.modifier_linear_eq(seed, problem);
            % First inherit some properties from the original problem.
            pb_struct.fun = problem.fun_;
            pb_struct.grad = problem.grad_;
            pb_struct.hess = problem.hess_;
            pb_struct.cub = problem.cub_;
            pb_struct.ceq = problem.ceq_;
            pb_struct.jcub = problem.jcub_;
            pb_struct.jceq = problem.jceq_;
            pb_struct.hcub = problem.hcub_;
            pb_struct.hceq = problem.hceq_;

            % Initialize the FeaturedProblem object.
            obj@Problem(pb_struct);
            obj.problem = problem;
            obj.feature = feature;
            obj.max_eval = max_eval;
            obj.seed = seed;
            obj.real_n_eval_fun = 0;
            obj.real_n_eval_cub = 0;
            obj.real_n_eval_ceq = 0;

            % Initialize the history of the objective function, nonlinear inequality and equality constraints, and
            % the maximum constraint violation.
            % Note: maxcv_hist records the maximum constraint violation only at the points where the objective function
            % is evaluated.
            obj.fun_hist = [];
            obj.cub_hist = [];
            obj.ceq_hist = [];
            obj.maxcv_hist = [];
            obj.last_fun = NaN;
            obj.last_cub = NaN;
            obj.last_ceq = NaN;

            % Evaluate the objective function and the maximum constraint violation at the initial point.
            % Pay attention to the case when the feature is 'quantized' and the option ``ground_truth'' is set to true.
            % Note: For some problems (e.g., 'NOZZLEfp' from S2MPJ), the evaluation of the objective function or
            % constraints at the initial point may fail and return an empty value, especially when a feature
            % (e.g., 'linearly_transformed') is applied. This is likely due to the numerical sensitivity of the
            % underlying problem interfaces (e.g., MEX files) to the tiny numerical perturbations (around machine
            % precision) introduced by the affine transformation. A specific example of this was observed during
            % a random test with seed 2632 on problem 'NOZZLEfp'. To handle this, we check whether the evaluation
            % returns an empty value and, if so, attempt to use the evaluation at the original initial point.
            [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);
            if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                val = obj.feature.modifier_fun(A * obj.x0 + b, obj.seed, obj.problem, obj.n_eval_fun);
                if isempty(val)
                    val = obj.feature.modifier_fun(obj.problem.x0, obj.seed, obj.problem, obj.n_eval_fun);
                    if isempty(val)
                        val = NaN;
                    end
                end
                obj.fun_init = val;
            else
                val = obj.problem.fun(A * obj.x0 + b);
                % We check whether `val` is empty.
                if isempty(val)
                    val = obj.problem.fun(obj.problem.x0); 
                    if isempty(val)
                        val = NaN;
                    end
                end
                obj.fun_init = val;
            end

            % Similar check for maxcv_init.
            val = obj.problem.maxcv(A * obj.x0 + b);
            if isempty(val)
                val = obj.problem.maxcv(obj.problem.x0);
                if isempty(val)
                    val = NaN;
                end
            end
            obj.maxcv_init = val;

        end

        function value = get.n_eval_fun(obj)
            % Return number of objective function evaluations.

            value = length(obj.fun_hist);
        end

        function value = get.n_eval_cub(obj)
            % Return number of nonlinear inequality constraint evaluations.

            value = length(obj.cub_hist);
        end

        function value = get.n_eval_ceq(obj)
            % Return number of nonlinear equality constraint evaluations.

            value = length(obj.ceq_hist);
        end

        function value = get.fun_hist(obj)
            value = obj.fun_hist;
        end

        function value = get.cub_hist(obj)
            value = obj.cub_hist;
        end

        function value = get.ceq_hist(obj)
            value = obj.ceq_hist;
        end

        function value = get.maxcv_hist(obj)
            value = obj.maxcv_hist;
        end

        function f = fun(obj, x)
            %{
            Evaluate the objective function.

            Parameters
            ----------
            x : double, size (n,)
                Decision variables.

            Returns
            -------
            f : double
                Modified objective function value.
            %}

            obj.refuseCopy();
            if obj.real_n_eval_fun >= 2 * obj.max_eval
                obj.evaluation_limit_reached = true;
                error("MATLAB:FeaturedProblem:funExceedTerminationEval", "The number of the objective function evaluations has reached %d (two times the maximum function evaluations).", 2 * obj.max_eval);
            end
            obj.real_n_eval_fun = obj.real_n_eval_fun + 1;

            if obj.n_eval_fun >= obj.max_eval
                % If the maximum number of function evaluations has been reached,
                % return the last evaluated objective function value.
                f = obj.last_fun;
                return
            end

            % Generate the affine transformation.
            [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);

            % Evaluate the modified the objective function value according to the feature and return the
            % modified value. We should not store the modified value because the performance 
            % of an optimization solver should be measured using the original objective function.
            [f, base] = obj.feature.modifier_fun(A * x + b, obj.seed, obj.problem, obj.n_eval_fun);
            obj.last_fun = f;

            % If the feature is 'quantized' and the option ``ground_truth'' is set to true, the truth is
            % f. Otherwise it is the value of the original objective function, which the feature has
            % computed already unless it evaluated the function at another point.
            if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                f_true = f;
            elseif ~isempty(base)
                f_true = base{1};
            else
                f_true = obj.problem.fun(A * x + b);
            end
            obj.fun_hist = [obj.fun_hist, f_true];
            try
                obj.maxcv_hist = [obj.maxcv_hist, obj.maxcv(x)];
            catch
                obj.maxcv_hist = [obj.maxcv_hist, NaN];
            end
        end

        function cub_ = cub(obj, x, record_hist)
            %{
            Evaluate the nonlinear inequality constraints.

            Parameters
            ----------
            x : double, size (n,)
                Decision variables.

            Returns
            -------
            cub_ : double, size (m_nonlinear_ub,)
                Modified nonlinear inequality constraints.    
            %}

            obj.refuseCopy();
            if obj.real_n_eval_cub >= 2 * obj.max_eval
                obj.evaluation_limit_reached = true;
                error("MATLAB:FeaturedProblem:cubExceedTerminationEval", "The number of the nonlinear inequality constraint evaluations has reached %d (two times the maximum function evaluations).", 2 * obj.max_eval);
            end
            obj.real_n_eval_cub = obj.real_n_eval_cub + 1;

            if obj.n_eval_cub >= obj.max_eval
                % If the maximum number of function evaluations has been reached,
                % return the last evaluated nonlinear inequality constraints.
                cub_ = obj.last_cub;
                return
            end

            % Generate the affine transformation.
            [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);

            % Evaluate the nonlinear inequality constraints and store the results.
            [cub_, base] = obj.feature.modifier_cub(A * x + b, obj.seed, obj.problem, obj.n_eval_cub);
            obj.last_cub = cub_;

            % Record the history of the nonlinear inequality constraints only when `record_hist` is true.
            if nargin < 3 || record_hist
                % The truth is chosen as for the objective function.
                if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                    cub_true = cub_;
                elseif ~isempty(base)
                    cub_true = base{1};
                else
                    cub_true = obj.problem.cub(A * x + b);
                end
                obj.cub_hist = [obj.cub_hist, cub_true];
            end
        end

        function ceq_ = ceq(obj, x, record_hist)
            %{
            Evaluate the nonlinear equality constraints.

            Parameters
            ----------
            x : double, size (n,)
                Decision variables.

            Returns
            -------
            ceq_ : double, size (m_nonlinear_eq,)
                Modified nonlinear equality constraints.
            %}

            obj.refuseCopy();
            if obj.real_n_eval_ceq >= 2 * obj.max_eval
                obj.evaluation_limit_reached = true;
                error("MATLAB:FeaturedProblem:ceqExceedTerminationEval", "The number of the nonlinear equality constraint evaluations has reached %d (two times the maximum function evaluations).", 2 * obj.max_eval);
            end
            obj.real_n_eval_ceq = obj.real_n_eval_ceq + 1;

            if obj.n_eval_ceq >= obj.max_eval
                % If the maximum number of function evaluations has been reached,
                % return the last evaluated nonlinear equality constraints.
                ceq_ = obj.last_ceq;
                return
            end

            % Generate the affine transformation.
            [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);

            % Evaluate the nonlinear equality constraints and store the results.
            [ceq_, base] = obj.feature.modifier_ceq(A * x + b, obj.seed, obj.problem, obj.n_eval_ceq);
            obj.last_ceq = ceq_;

            % Record the history of the nonlinear equality constraints only when `record_hist` is true.
            if nargin < 3 || record_hist
                % The truth is chosen as for the objective function.
                if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                    ceq_true = ceq_;
                elseif ~isempty(base)
                    ceq_true = base{1};
                else
                    ceq_true = obj.problem.ceq(A * x + b);
                end
                obj.ceq_hist = [obj.ceq_hist, ceq_true];
            end
        end

        function cv = maxcv(obj, x, uncounted)
            %{
            Evaluate the maximum constraint violation.

            Parameters
            ----------
            x : double, size (n,)
                Decision variables.
            uncounted : logical, optional
                Whether to evaluate the featured nonlinear constraints without
                counting the evaluation (see evaluateTruth). Default is false.

            Returns
            -------
            cv : double
                Maximum constraint violation.
            %}

            if nargin < 3
                uncounted = false;
            end

            % If the Feature is ``quantized'' and the option ``ground_truth'' is set to true, we should
            % use the modified constraint violation.
            if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                if strcmp(obj.ptype, 'u')
                    cv = 0;
                    return
                end
                
                if any(isfinite(obj.xl))
                    cv_bounds = max(max(obj.xl - x), 0);
                else
                    cv_bounds = 0;
                end
                if any(isfinite(obj.xu))
                    cv_bounds = max(max(x - obj.xu), cv_bounds);
                end
                if strcmp(obj.ptype, 'b')
                    cv = cv_bounds;
                    return
                end

                if ~isempty(obj.aub)
                    cv_linear = max(max(obj.aub * x - obj.bub), 0);
                else
                    cv_linear = 0;
                end
                if ~isempty(obj.aeq)
                    cv_linear = max(max(abs(obj.aeq * x - obj.beq)), cv_linear);
                end
                if strcmp(obj.ptype, 'l')
                    cv = max([cv_bounds; cv_linear]);
                    return
                end

                if uncounted
                    [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);
                end
                if ~isempty(obj.cub_)
                    if uncounted
                        cub_val = obj.feature.modifier_cub(A * x + b, obj.seed, obj.problem, obj.n_eval_cub);
                    else
                        cub_val = obj.cub(x, false);    % Do not record history
                    end
                    if ~isempty(cub_val)
                        cv_nonlinear = max(max(cub_val), 0);
                    else
                        cv_nonlinear = 0;
                    end
                else
                    cv_nonlinear = 0;
                end
                if ~isempty(obj.ceq_)
                    if uncounted
                        ceq_val = obj.feature.modifier_ceq(A * x + b, obj.seed, obj.problem, obj.n_eval_ceq);
                    else
                        ceq_val = obj.ceq(x, false);    % Do not record history
                    end
                    if ~isempty(ceq_val)
                        cv_nonlinear = max(max(abs(ceq_val)), cv_nonlinear);
                    end
                end

                cv = max([cv_bounds; cv_linear; cv_nonlinear]);
            else
                % Generate the affine transformation.
                [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);
                cv = obj.problem.maxcv(A * x + b);
            end
        end

        function [f, cv] = evaluateTruth(obj, x)
            %{
            Evaluate, at the coordinates of the solver, the values that are recorded for
            the point a solver returns. This is not an evaluation of the oracle: nothing
            is counted, nothing is added to the histories, and the budget does not
            replace the values by the last ones.

            With the 'quantized' feature and ``ground_truth'' true, the featured problem
            is the ground truth, as in the histories. Otherwise the original problem is.

            Parameters
            ----------
            x : double, size (n,)
                Decision variables.

            Returns
            -------
            f : double
                Objective function value recorded for x.
            cv : double
                Maximum constraint violation recorded for x.
            %}

            [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);
            if strcmp(obj.feature.name, FeatureName.QUANTIZED.value) && obj.feature.options.(FeatureOptionKey.GROUND_TRUTH.value)
                f = obj.feature.modifier_fun(A * x + b, obj.seed, obj.problem, obj.n_eval_fun);
                cv = obj.maxcv(x, true);
            else
                f = obj.problem.fun(A * x + b);
                cv = obj.problem.maxcv(A * x + b);
            end
        end


        % The derivatives of the original problem with respect to the variables the solver works
        % in. A feature that changes the variables by x = A * y + b needs the chain rule; the
        % methods inherited from Problem evaluated the derivatives of the original problem at the
        % point of the solver, which are not derivatives of `fun`, `cub` or `ceq`.
        function value = grad(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = grad@Problem(obj, x); return; end
            value = obj.problem.grad(point);
            % Problem accepts a row or a column gradient.
            if ~isempty(value), value = A' * value(:); end
        end
        function value = hess(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = hess@Problem(obj, x); return; end
            value = obj.problem.hess(point);
            if ~isempty(value), value = A' * value * A; end
        end
        function value = jcub(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = jcub@Problem(obj, x); return; end
            value = obj.problem.jcub(point);
            if ~isempty(value), value = value * A; end
        end
        function value = jceq(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = jceq@Problem(obj, x); return; end
            value = obj.problem.jceq(point);
            if ~isempty(value), value = value * A; end
        end
        function value = hcub(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = hcub@Problem(obj, x); return; end
            value = obj.problem.hcub(point);
            for k = 1:numel(value)
                if ~isempty(value{k}), value{k} = A' * value{k} * A; end
            end
        end
        function value = hceq(obj, x)
            [A, point] = obj.originalPoint(x);
            if isempty(A), value = hceq@Problem(obj, x); return; end
            value = obj.problem.hceq(point);
            for k = 1:numel(value)
                if ~isempty(value{k}), value{k} = A' * value{k} * A; end
            end
        end

    end

    methods (Access = private)
        function refuseCopy(obj)
            % An evaluation through a copy cannot be recorded (see recordRun).
            if obj.serves_a_run && ~obj.is_the_original
                error('OptiProfiler:EvaluationElsewhere', ['The functions that OptiProfiler gives to a solver were called on a worker of a parallel ', ...
                    'pool, or through a copy of them, where the evaluation cannot be recorded. Let the solver evaluate in the process in which ', ...
                    'it was called, and use the option n_jobs to use several processors.']);
            end
        end

        function [A, point] = originalPoint(obj, x)
            % The matrix A and the point A * x + b of the original problem, if the feature changes
            % the variables ('permuted', 'linearly_transformed', 'custom' with mod_affine) and x is
            % a point of this problem. A is empty otherwise, and the method of Problem serves the
            % call: for a feature that leaves the variables alone, or with its error for a wrong
            % point.
            A = [];
            point = [];
            name = obj.feature.name;
            changes = ismember(name, {FeatureName.PERMUTED.value, FeatureName.LINEARLY_TRANSFORMED.value}) || ...
                (strcmp(name, FeatureName.CUSTOM.value) && isfield(obj.feature.options, FeatureOptionKey.MOD_AFFINE.value));
            if changes && isnumeric(x) && isreal(x) && isvector(x) && numel(x) == obj.n
                [A, b] = obj.feature.modifier_affine(obj.seed, obj.problem);
                point = A * x(:) + b;
            end
        end
    end

    methods (Hidden)
        function recordRun(obj)
            % Let the functions answer the solver that is about to be called, and only through this object.
            %
            % The history and the budget belong to one object in one process. A solver that evaluates on
            % the workers of a parallel pool (parfor, parfeval, an option such as UseParallel) works on
            % copies of it, so that all or a part of its evaluations would be missing and the run would
            % look much better than it is: such a copy refuses to evaluate. An object that a
            % user builds can be copied and evaluated anywhere.
            obj.serves_a_run = true;
            obj.is_the_original = true;
        end
    end
end
