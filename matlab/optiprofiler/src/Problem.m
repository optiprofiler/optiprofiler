classdef Problem < handle
%PROBLEM is a class that defines an optimization problem.
%
%   PROBLEM describes an optimization problem with the following structure:
%
%       min fun(x)
%       s.t. xl <= x <= xu,
%            aub * x <= bub,
%            aeq * x = beq,
%            cub(x) <= 0,
%            ceq(x) = 0,
%       with initial point x0,
%
%   where `fun` is the objective function, `x` is the variable to optimize,
%   `xl` and `xu` are the lower and upper bounds, `aub` and `bub` are the
%   coefficient matrix and right-hand side vector of the linear inequality
%   constraints, `aeq` and `beq` are the coefficient matrix and right-hand side
%   vector of the linear equality constraints, `cub` is the function of
%   nonlinear inequality constraints, `ceq` is the function of nonlinear
%   equality constraints.
%
%   PROBLEM should be initialized by the following signature:
%
%       P = PROBLEM(P_STRUCT);
%
%   where the return P is an instance of the class PROBLEM and the input
%   P_STRUCT is a struct.
%
%   The input struct P_STRUCT should contain the following fields:
%
%       1. compulsory fields:
%       
%       - fun: the objective function ``fun(x) -> float``.
%       - x0: the initial guess.
%
%       2. optional fields:
%
%       - name: the name of the problem. It should be a string scalar or a
%       char row.
%       Default is 'Unnamed Problem'.
%       - xl: the lower bounds on the variable `x` in the form of ``xl <= x``.
%         It should be a vector of the same size as `x`. Default is -Inf,
%         which means no bound. NaN and Inf are rejected.
%       - xu: the upper bounds on the variable `x` in the form of ``x <= xu``.
%         It should be a vector of the same size as `x`. Default is Inf,
%         which means no bound. NaN and -Inf are rejected.
%       - aub, bub: the coefficient matrix and right-hand side vector of the
%         linear inequality constraints ``aub * x <= bub``. The default setting
%         of `aub` and `bub` are empty matrix and vector. The entries of `aub`
%         must be finite. An entry Inf of `bub` means that the row imposes no
%         constraint; NaN and -Inf are rejected.
%       - aeq, beq: the coefficient matrix and right-hand side vector of the
%         linear equality constraints ``aeq * x = beq``. The default setting
%         of `aeq` and `beq` are empty matrix and vector. Their entries must
%         be finite.
%       - cub: the function of nonlinear inequality constraints
%         ``cub(x) <= 0``, where ``cub(x) -> float vector``. By default, 
%         ``cub(x)`` will return an empty vector.
%       - ceq: the function of nonlinear equality constraints
%         ``ceq(x) = 0``, where ``ceq(x) -> float vector``. By default,
%         ``ceq(x)`` will return an empty vector.
%       - grad: the gradient of the objective function
%         ``grad(x) -> float vector``. By default, `grad(x)` will return an
%         empty vector.
%       - hess: the Hessian of the objective function
%         ``hess(x) -> float matrix``. By default, `hess(x)` will return an
%         empty matrix.
%       - jcub: the Jacobian of the nonlinear inequality constraints
%         ``jcub(x) -> float matrix``. Note that the column size of `jcub(x)`
%         should be the same as the length of `x` while the row size should be
%         the same as the length of `cub(x)`. By default, `jcub(x)` will return
%         an empty matrix.
%       - jceq: the Jacobian of the nonlinear equality constraints
%         ``jceq(x) -> float matrix``. Note that the column size of `jceq(x)`
%         should be the same as the length of `x` while the row size should be
%         the same as the length of `ceq(x)`. By default, `jceq(x)` will return
%         an empty matrix.
%       - hcub: the Hessian of the nonlinear inequality constraints
%         ``hcub(x) -> cell array of float matrices``. The i-th element of
%         `hcub(x)` should be the Hessian of the i-th function in `cub`. By
%         default, `hcub(x)` will return an empty cell.
%       - hceq: the Hessian of the nonlinear equality constraints
%         ``hceq(x) -> cell array of float matrices``. The i-th element of
%         `hceq(x)` should be the Hessian of the i-th function in `ceq`. By
%         default, `hceq(x)` will return an empty cell.
%       - reference: an optional raw fact with fun (finite objective), maxcv
%         (finite nonnegative total violation), kind and source. feasible
%         requires maxcv=0; merit may specify nonzero violation. Optional
%         x_ref is source metadata in original problem coordinates; features
%         never transform it or query its oracle. Old kinds and mapping tokens
%         are compatibility inputs, not required fields of a new record.
%         Validation evaluates no objective or constraint.
%
%   The numeric data `x0`, `xl`, `xu`, `aub`, `bub`, `aeq` and `beq` are kept as
%   double precision numbers whatever numeric class they are given in (an
%   integer class would make MATLAB compute violations and transformed bounds
%   in rounded, saturated integer arithmetic).
%
%   Standard profiles convert the effective featured reference with the
%   current merit_fun(fun,maxcv,maxcv_init), separately for each run and on
%   load. No reference means the unchanged V1 cohort/plain minimum. A custom
%   merit need not preserve lower-bound ordering: kind describes the raw
%   fact, not a theorem about arbitrary callbacks. Actual run merits are not
%   clamped to the reference. Built-in affine maps retain nonzero violation:
%   scoring uses original-coordinate residuals, not the posed constraint scale.
%
%   The output P contains following properties:
%
%       1. properties inherited from the input struct:
%
%       name, x0, xl, xu, aub, bub, aeq, beq, reference
%
%       (`reference` is [] when unknown, otherwise a struct with the fields
%       `fun`, `maxcv`, `kind`, `source` and optional `x_ref`. It is set at construction only
%       and cannot be assigned. A stored record that the contract rejects, for
%       example one loaded from a file written for another record layout,
%       reads as [] with a warning and is never reinterpreted.)
%
%       2. properties dependent on the input struct:
%
%       - ptype: type of the problem. It should be 'u' (unconstrained), 'b'
%         (bound-constrained), 'l' (linearly constrained), or 'n' (nonlinearly
%         constrained).
%       - n: dimension of the problem, which is the length of the variable `x`.
%       - mb: number of the bound constraints, which is the length of finite
%         elements in `xl` and `xu`.
%       - m_linear_ub: number of the linear inequality constraints, which is
%         the number of entries of `bub` that are not Inf. A row with the
%         right-hand side Inf stays in `aub` and `bub`.
%       - m_linear_eq: number of the linear equality constraints, which is the
%         length of `beq`.
%       - m_nonlinear_ub: number of the nonlinear inequality constraints, which
%         is the length of `cub(x0)`, measured once per value of `x0`.
%       - m_nonlinear_eq: number of the nonlinear equality constraints, which
%         is the length of `ceq(x0)`, measured once per value of `x0`.
%       - mlcon: number of the linear constraints, which is the sum of
%         `m_linear_ub` and `m_linear_eq`.
%       - mnlcon: number of the nonlinear constraints, which is the sum of
%         `m_nonlinear_ub` and `m_nonlinear_eq`.
%       - mcon: number of the constraints, which is the sum of `mlcon` and
%         `mnlcon`.
%
%   The output P contains following methods:
%
%       1. methods inherited from the input struct:
%
%       fun, grad, hess, cub, ceq, jcub, jceq, hcub, hceq
%
%       2. other methods:
%
%       - maxcv: the maximum constraint violation ``maxcv(x) -> float``, which
%         is defined as the maximum of the infinity norms of
%         `max(xl - x, 0)`, `max(x - xu, 0)`, `max(aub * x - bub, 0)`,
%         `aeq * x - beq`, `max(cub(x), 0)`, `ceq(x)`. A row `x` is used as
%         the column `x(:)`, also for the `cub`/`ceq` calls.
%       - project_x0: trying to project the initial guess `x0` onto the
%         feasible region if it is not feasible (but it may fail). It
%         returns an empty char when it projected the point (or had nothing
%         to do), and otherwise the reason why it could not: apart from
%         bound constraints and linear equalities, the projection needs
%         lsqlin or fmincon of the Optimization Toolbox, which may be
%         missing or whose licence may be unavailable. `x0` is then left
%         as it is.
%
%   The constructor refuses malformed constraint data. Data assigned to an
%   existing object, as in `p.xl = [Inf; Inf]`, are not checked at the
%   assignment, because a setter that raises would make `load` drop the data of
%   a saved object without an error. They are checked when a trial is built:
%   `benchmark` and `FeaturedProblem` refuse them. In a library run this costs
%   only that problem, which the report lists as `problem_load_failed`. The
%   object itself does not check them, so `p.maxcv(x)` measures what it holds
%   and can return 0.
%


    properties (GetAccess = public, SetAccess = public)

        name = 'Unnamed Problem'
        x0
        xl = []
        xu = []
        aub = []
        bub = []
        aeq = []
        beq = []

    end

    properties (Dependent)

        n
        mb
        m_linear_ub
        m_linear_eq
        m_nonlinear_ub
        m_nonlinear_eq
        mlcon
        mnlcon
        mcon
        ptype

    end

    properties (Dependent, GetAccess = public, SetAccess = protected)

        % Feasible reference fact of the problem ([] when unknown). A
        % validated view of the stored record `reference_`: every read goes
        % through the validator, so whatever a file left in the object, a
        % caller sees a valid four-field record or []. Callers cannot assign
        % it; see `set.reference` for why a protected set method exists.
        reference

    end

    properties (Access = protected)

        fun_
        grad_
        hess_
        cub_
        ceq_
        jcub_
        jceq_
        hcub_
        hceq_

        % Stored reference record. The constructor stores only a validated
        % record, and the subclasses that build a featured trial
        % (FeaturedProblem and its stage views) store only the record
        % propagated from a validated predecessor. Storing never validates
        % and never raises, so loading a file cannot fail here; `get.reference`
        % decides what a caller may see. Never the cohort minimum of a
        % benchmark.
        reference_ = []
        reference_fallback_reason_ = ''

    end

    properties (Access = private)

        % Constraint dimensions per channel, valid for the probe point they
        % were measured at. Callbacks are fixed at construction; x0 is not.
        dimension_cache_ = struct('channel', {}, 'point', {}, 'value', {})

    end

    methods

        % Initialize a PROBLEM.
        function obj = Problem(varargin)

            if nargin < 1
                error("MATLAB:Problem:MissingArguments", "At least one argument is provided for `Problem`.")
            end
        
            if isstruct(varargin{1})
                % Handle the case when a struct is passed
                s = varargin{1};
        
                % Check if the struct contains the required fields
                if ~isfield(s, 'fun') || ~isfield(s, 'x0')
                    error("MATLAB:Problem:MissingFields", "The fields `fun` and `x0` for `Problem` are required.")
                end

                % Optional feasible reference fact, before anything else. The
                % check is structural (raw scalars, kind, provenance and an
                % optional source point) and evaluates nothing, so a malformed record
                % is rejected before any callback of the problem is touched
                % and a reference adds no callback call to building or loading
                % a problem.
                if isfield(s, 'reference')
                    obj.reference_ = normalizeProblemReference(s.reference);
                end

                obj.fun_ = s.fun;

                % Check if the struct contains `grad` and `hess` fields
                if isfield(s, 'grad')
                    obj.grad_ = s.grad;
                end
                if isfield(s, 'hess')
                    obj.hess_ = s.hess;
                end

                % Check if the struct contains `cub` and `ceq` fields
                if isfield(s, 'cub')
                    obj.cub_ = s.cub;
                end
                if isfield(s, 'ceq')
                    obj.ceq_ = s.ceq;
                end

                % Check if the struct contains `jcub`, `jceq`, `hcub`, and `hceq` fields
                if isfield(s, 'jcub')
                    obj.jcub_ = s.jcub;
                end
                if isfield(s, 'jceq')
                    obj.jceq_ = s.jceq;
                end
                if isfield(s, 'hcub')
                    obj.hcub_ = s.hcub;
                end
                if isfield(s, 'hceq')
                    obj.hceq_ = s.hceq;
                end
        
                % Iterate over the struct's fields and assign them to the object's properties
                expected_fields = {'name', 'fun', 'grad', 'hess', 'x0', 'xl', 'xu', 'aub', 'bub', 'aeq', 'beq', 'cub', 'ceq', 'jcub', 'jceq', 'hcub', 'hceq'};
                fields = fieldnames(s);
                for i = 1:numel(expected_fields)
                    if strcmp(expected_fields{i}, 'fun') || strcmp(expected_fields{i}, 'grad') || strcmp(expected_fields{i}, 'hess') || strcmp(expected_fields{i}, 'cub') || strcmp(expected_fields{i}, 'ceq') || strcmp(expected_fields{i}, 'jcub') || strcmp(expected_fields{i}, 'jceq') || strcmp(expected_fields{i}, 'hcub') || strcmp(expected_fields{i}, 'hceq')
                        continue
                    elseif ismember(expected_fields{i}, fields)
                        obj.(expected_fields{i}) = s.(expected_fields{i});
                    end
                end
            else
                error("MATLAB:Problem:NotStruct", "Invalid input for `Problem`. A struct argument is expected.")
            end

            % Check that the arguments are legal and consistent.
            obj.checkName();

            % Check that `x0` is a real vector.
            if ~isrealvector(obj.x0)
                error("MATLAB:Problem:x0_NotRealVector", "The argument `x0` for `Problem` must be a real vector.")
            end
            if ~isempty(obj.reference_) && isfield(obj.reference_,'x_ref') ...
                    && numel(obj.reference_.x_ref) ~= obj.n
                error('MATLAB:Problem:reference_x_ref_Dimension', ...
                    'The reference x_ref must have the same dimension as x0.');
            end

            % Check that `xl` is a real vector having the same size as `x0`.
            if ~isrealvector(obj.xl) || numel(obj.xl) ~= obj.n
                error("MATLAB:Problem:xl_x0_NotConsistent", "The argument `xl` for `Problem` must be a real vector having size %d.", obj.n);
            end
            % Check that `xu` a real vector having the same size as `x0`.
            if ~isrealvector(obj.xu) || numel(obj.xu) ~= obj.n
                error("MATLAB:Problem:xu_x0_NotConsistent", "The argument `xu` for `Problem` must have size %d.", obj.n);
            end
            % Check that `bub` is a real vector.
            if ~isrealvector(obj.bub)
                error("MATLAB:Problem:bub_NotRealVector", "The argument `bub` for `Problem` must be a real vector.")
            end
            % Check that `aub` is a real matrix with shape (numel(obj.bub), n).
            if ~isrealmatrix(obj.aub) || ~isequal(size(obj.aub), [numel(obj.bub), obj.n])
                error("MATLAB:Problem:aub_m_linear_ub_n_NotConsistent", "The argument `aub` for `Problem` must be a real matrix having shape (%d, %d).", numel(obj.bub), obj.n);
            end
            % Check that `beq` is a real vector.
            if ~isrealvector(obj.beq)
                error("MATLAB:Problem:beq_NotRealVector", "The argument `beq` for `Problem` must be a real vector.")
            end
            % Check that `aeq` is a real matrix with shape (numel(obj.beq), n).
            if ~isrealmatrix(obj.aeq) || ~isequal(size(obj.aeq), [obj.m_linear_eq, obj.n])
                error("MATLAB:Problem:aeq_m_linear_eq_n_NotConsistent", "The argument `aeq` for `Problem` must have shape (%d, %d).", obj.m_linear_eq, obj.n);
            end
            % Check that the constraint data have a meaning as constraints. This
            % is not done in the setters: an object that a file left with such
            % data would lose the property on load, without an error.
            % FeaturedProblem repeats the check for such an object.
            obj.checkConstraintData();
        end

        % Getter of the reference fact: the stored record if the contract
        % accepts it, and [] (unknown) otherwise. A rejected stored record can
        % only come from a file written for another record layout or mapping
        % registry. It is reported and read as unknown; it is never repaired
        % or reinterpreted (no field is ever read as the merit of another).
        function value = get.reference(obj)
            value = [];
            if isempty(obj.reference_)
                return
            end
            try
                value = normalizeProblemReference(obj.reference_);
            catch cause
                warning("MATLAB:Problem:reference_StoredRecordRejected", ...
                    "The stored reference of the problem is not valid under the reference contract and is read as unknown; it is not reinterpreted (%s)", ...
                    cause.message);
            end
        end

        % Protected setter of the reference fact: stores the value as is.
        % It exists for loading. A file written for the superseded record
        % layout holds a value for `reference`; without a set method MATLAB
        % cannot assign it, hands a struct to loadobj and warns that the
        % constructor must preserve the class. With this method the value is
        % stored raw and `get.reference` rejects it on every read, so such a
        % file loads as an object whose reference is unknown. Validation on
        % construction is done by the constructor, not here.
        function set.reference(obj, value)
            obj.reference_ = value;
        end

        % Setter functions. The data of a problem (x0, xl, xu, aub, bub, aeq,
        % beq) are kept in double precision whatever numeric class they were
        % given in (see realAsDouble below).

        % Preprocess the initial guess.
        function set.x0(obj, value)
            if ~isvector(value)
                error("MATLAB:Problem:x0_NotVector", "The argument `x0` for `Problem` must be a vector.")
            end
            obj.x0 = reshape(realAsDouble(value), [], 1);
        end

        % Preprocess the objective function.
        function set.fun_(obj, fun)
            % This function only accepts a new function handle.
            if ~isa(fun, 'function_handle')
                error("MATLAB:Problem:fun_NotFunctionHandle", "The argument `fun` for `Problem` must be a function handle.")
            end
            % Check if `fun` can accept only one argument.
            if nargin(fun) ~= 1
                error("MATLAB:Problem:fun_NotOneArguementFun", "The argument `fun` for `Problem` must accept exactly one argument.")
            end
            
            obj.fun_ = fun;
        end

        % Preprocess the bound constraints.
        function set.xl(obj, xl)
            if ~isempty(xl)
                if ~isvector(xl)
                    error("MATLAB:Problem:xl_NotVector", "The argument `xl` for `Problem` must be a vector.")
                end
                obj.xl = reshape(realAsDouble(xl), [], 1);
            else
                obj.xl = [];
            end
        end

        function set.xu(obj, xu)
            if ~isempty(xu)
                if ~isvector(xu)
                    error("MATLAB:Problem:xu_NotVector", "The argument `xu` for `Problem` must be a vector.")
                end
                obj.xu = reshape(realAsDouble(xu), [], 1);
            else
                obj.xu = [];
            end
        end

        % Preprocess the linear constraints.
        function set.aub(obj, aub)
            if ~isempty(aub)
                if ~ismatrix(aub)
                    error("MATLAB:Problem:aub_NotMatrix", "The argument `aub` for `Problem` must be a matrix.")
                end
                obj.aub = realAsDouble(aub);
            else
                obj.aub = [];
            end
        end

        function set.bub(obj, bub)
            if ~isempty(bub)
                if ~isvector(bub)
                    error("MATLAB:Problem:bub_NotVector", "The argument `bub` for `Problem` must be a vector.")
                end
                obj.bub = reshape(realAsDouble(bub), [], 1);
            else
                obj.bub = [];
            end
        end

        function set.aeq(obj, aeq)
            if ~isempty(aeq)
                if ~ismatrix(aeq)
                    error("MATLAB:Problem:aeq_NotMatrix", "The argument `aeq` for `Problem` must be a matrix.")
                end
                obj.aeq = realAsDouble(aeq);
            else
                obj.aeq = [];
            end
        end

        function set.beq(obj, beq)
            if ~isempty(beq)
                if ~isvector(beq)
                    error("MATLAB:Problem:beq_NotVector", "The argument `beq` for `Problem` must be a vector.")
                end
                obj.beq = reshape(realAsDouble(beq), [], 1);
            else
                obj.beq = [];
            end
        end

        % A string name would turn text built from it by concatenation, such
        % as the history file names, into string arrays.
        function set.name(obj, name)
            if isstring(name) && isscalar(name) && ~ismissing(name)
                name = char(name);
            end
            obj.name = name;
        end

        % Preprocess the gradient and the Hessian of the objective function.
        function set.grad_(obj, grad_)
            if ~isa(grad_, 'function_handle') && ~isempty(grad_)
                error("MATLAB:Problem:grad_NotFunctionHandle", "The argument `grad` for `Problem` must be a function handle.")
            end
            obj.grad_ = grad_;
        end

        function set.hess_(obj, hess_)
            if ~isa(hess_, 'function_handle') && ~isempty(hess_)
                error("MATLAB:Problem:hess_NotFunctionHandle", "The argument `hess` for `Problem` must be a function handle.")
            end
            obj.hess_ = hess_;
        end

        % Preprocess the nonlinear constraints.
        function set.cub_(obj, cub_)
            if ~isa(cub_, 'function_handle') && ~isempty(cub_)
                error("MATLAB:Problem:cub_NotFunctionHandle", "The argument `cub` for `Problem` must be a function handle.")
            end
            obj.cub_ = cub_;
        end

        function set.ceq_(obj, ceq_)
            if ~isa(ceq_, 'function_handle') && ~isempty(ceq_)
                error("MATLAB:Problem:ceq_NotFunctionHandle", "The argument `ceq` for `Problem` must be a function handle.")
            end
            obj.ceq_ = ceq_;
        end

        % Preprocess the Jacobian and the Hessian of the nonlinear constraints.
        function set.jcub_(obj, jcub_)
            if ~isa(jcub_, 'function_handle') && ~isempty(jcub_)
                error("MATLAB:Problem:jcub_NotFunctionHandle", "The argument `jcub` for `Problem` must be a function handle.")
            end
            obj.jcub_ = jcub_;
        end

        function set.jceq_(obj, jceq_)
            if ~isa(jceq_, 'function_handle') && ~isempty(jceq_)
                error("MATLAB:Problem:jceq_NotFunctionHandle", "The argument `jceq` for `Problem` must be a function handle.")
            end
            obj.jceq_ = jceq_;
        end

        function set.hcub_(obj, hcub_)
            if ~isa(hcub_, 'function_handle') && ~isempty(hcub_)
                error("MATLAB:Problem:hcub_NotFunctionHandle", "The argument `hcub` for `Problem` must be a function handle.")
            end
            obj.hcub_ = hcub_;
        end

        function set.hceq_(obj, hceq_)
            if ~isa(hceq_, 'function_handle') && ~isempty(hceq_)
                error("MATLAB:Problem:hceq_NotFunctionHandle", "The argument `hceq` for `Problem` must be a function handle.")
            end
            obj.hceq_ = hceq_;
        end

        % Getter functions for dependent properties.

        function value = get.n(obj)
            value = numel(obj.x0);
        end

        function value = get.mb(obj)
            value = sum(~isinf(-obj.xl)) + sum(~isinf(obj.xu));
        end

        function value = get.m_linear_ub(obj)
            value = sum(~isinf(obj.bub));
        end

        function value = get.m_linear_eq(obj)
            value = numel(obj.beq);
        end

        function value = get.m_nonlinear_ub(obj)
            value = obj.constraintDimension('cub');
        end

        function value = get.m_nonlinear_eq(obj)
            value = obj.constraintDimension('ceq');
        end

        function value = get.mlcon(obj)
            value = obj.m_linear_ub + obj.m_linear_eq;
        end

        function value = get.mnlcon(obj)
            value = obj.m_nonlinear_ub + obj.m_nonlinear_eq;
        end

        function value = get.mcon(obj)
            value = obj.mlcon + obj.mnlcon;
        end

        function value = get.ptype(obj)
            try
                if obj.mnlcon > 0
                    value = 'n';
                elseif obj.mlcon > 0
                    value = 'l';
                elseif obj.mb > 0
                    value = 'b';
                else
                    value = 'u';
                end
            catch ME
                value = 'n';
            end
        end

        % Other getter functions.

        function value = get.xl(obj)
            if isempty(obj.xl)
                value = -inf(obj.n, 1);
            else
                value = obj.xl;
            end
        end
    
        function value = get.xu(obj)
            if isempty(obj.xu)
                value = inf(obj.n, 1);
            else
                value = obj.xu;
            end
        end
    
        function value = get.aub(obj)
            if isempty(obj.aub)
                value = NaN(0, obj.n);
            else
                value = obj.aub;
            end
        end
    
        function value = get.bub(obj)
            if isempty(obj.bub)
                value = NaN(0, 1);
            else
                value = obj.bub;
            end
        end
    
        function value = get.aeq(obj)
            if isempty(obj.aeq)
                value = NaN(0, obj.n);
            else
                value = obj.aeq;
            end
        end
    
        function value = get.beq(obj)
            if isempty(obj.beq)
                value = NaN(0, 1);
            else
                value = obj.beq;
            end
        end

        % Other functions.

        function varargout = maxcv(obj, x, detailed)
            % Evaluate the maximum constraint violation.

            if nargin < 3
                detailed = false;
            end

            % Check if x is a vector.
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForMaxCV", "The input `x` for method `maxcv` in `Problem` must be a real vector.")
            end

            % Check if x has the same size as the dimension of the problem.
            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForMaxCV", "The input `x` for method `maxcv` in `Problem` must have size %d.", obj.n)
            end
            x = x(:);

            if strcmp(obj.ptype, 'u')
                cv = 0;
                if detailed
                    varargout{1} = cv;
                    varargout{2} = 0;
                    varargout{3} = 0;
                    varargout{4} = 0;
                else
                    varargout{1} = cv;
                end
                return
            end
            
            if any(isfinite(obj.xl))
                cv_bounds = max([obj.xl - x; 0], [], 'includenan');
            else
                cv_bounds = 0;
            end
            if any(isfinite(obj.xu))
                cv_bounds = max([x - obj.xu; cv_bounds], [], 'includenan');
            end
            if strcmp(obj.ptype, 'b')
                cv = cv_bounds;
                if detailed
                    varargout{1} = cv;
                    varargout{2} = cv_bounds;
                    varargout{3} = 0;
                    varargout{4} = 0;
                else
                    varargout{1} = cv;
                end
                return
            end

            if ~isempty(obj.aub)
                cv_linear = max([obj.aub * x - obj.bub; 0], [], 'includenan');
            else
                cv_linear = 0;
            end
            if ~isempty(obj.aeq)
                cv_linear = max([abs(obj.aeq * x - obj.beq); cv_linear], [], 'includenan');
            end
            if strcmp(obj.ptype, 'l')
                cv = max([cv_bounds; cv_linear], [], 'includenan');
                if detailed
                    varargout{1} = cv;
                    varargout{2} = cv_bounds;
                    varargout{3} = cv_linear;
                    varargout{4} = 0;
                else
                    varargout{1} = cv;
                end
                return
            end

            if ~isempty(obj.cub_)
                cub_val = obj.cub(x);
                if ~isempty(cub_val)
                    cv_nonlinear = max([cub_val(:); 0], [], 'includenan');
                else
                    cv_nonlinear = 0;
                end
            else
                cv_nonlinear = 0;
            end
            if ~isempty(obj.ceq_)
                ceq_val = obj.ceq(x);
                if ~isempty(ceq_val)
                    cv_nonlinear = max([abs(ceq_val(:)); cv_nonlinear], [], 'includenan');
                end
            end

            cv = max([cv_bounds; cv_linear; cv_nonlinear], [], 'includenan');

            if detailed
                varargout{1} = cv;
                varargout{2} = cv_bounds;
                varargout{3} = cv_linear;
                varargout{4} = cv_nonlinear;
            else
                varargout{1} = cv;
            end

        end

        function f = fun(obj, x)
            % Check if x is a vector.
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForFUN", "The input `x` for method `fun` in `Problem` must be a vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForFUN", "The input `x` for method `fun` in `Problem` must have size %d.", obj.n)
            end

            try
                % Try to evaluate the function at x.
                f = obj.fun_(x);
            catch ME
                % If an error occurred, issue a warning and set f to NaN.
                warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                f = NaN;
            end

            try
                f = double(f);
            catch ME
                % If an error occurred, issue a warning and set f to NaN.
                warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                f = NaN;
            end
            % Real-domain functions can return complex values without throwing
            % (e.g., a negative base raised to a fractional power). Treat this
            % as an invalid evaluation, never as a valid objective or its real
            % part: histories, convergence tests and JSON all require scalars
            % on the real line. NaN preserves the existing failed-oracle policy.
            if ~isrealscalar(f)
                warning('MATLAB:Problem:InvalidOutputForFUN', ...
                    'The objective function must return a real scalar; recording NaN.');
                f = NaN;
            end
        end

        function g = grad(obj, x)
            % Check if x is a vector.
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForGRAD", "The input `x` for method `grad` in `Problem` must be a vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForGRAD", "The input `x` for method `grad` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.grad_)
                g = NaN(0, 1);
            else
                try
                    % Try to evaluate the gradient at x.
                    g = obj.grad_(x);
                catch ME
                    % If an error occurred, issue a warning and set g to NaN.
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    g = NaN(obj.n, 1);
                end
                if ~(isrealvector(g) && numel(g) == obj.n) && ~isempty(g)
                    error("MATLAB:Problem:InvalidOutputForGRAD", "The output of method `grad` in `Problem` must be a real vector having size %d.", obj.n)
                end
                try
                    g = double(g);
                catch ME
                    % If an error occurred, issue a warning and set g to NaN.
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    g = NaN(obj.n, 1);
                end
            end
        end

        function h = hess(obj, x)
            % Check if x is a vector.
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForHESS", "The input `x` for method `hess` in `Problem` must be a vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForHESS", "The input `x` for method `hess` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.hess_)
                h = NaN(0, 1);
            else
                try
                    % Try to evaluate the Hessian at x.
                    h = obj.hess_(x);
                catch ME
                    % If an error occurred, issue a warning and set h to NaN.
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    h = NaN(obj.n, obj.n);
                end
                if ~(isrealmatrix(h) && isequal(size(h), [obj.n, obj.n])) && ~isempty(h)
                    error("MATLAB:Problem:InvalidOutputForHESS", "The output of method `hess` in `Problem` must be a real matrix having shape (%d, %d).", obj.n, obj.n)
                end
                try
                    h = double(h);
                catch ME
                    % If an error occurred, issue a warning and set h to NaN.
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    h = NaN(obj.n, obj.n);
                end
            end
        end

        function f = cub(obj, x)
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForCUB", "The input `x` for method `cub` in `Problem` must be a vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForCUB", "The input `x` for method `cub` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.cub_)
                f = NaN(0, 1);
            else
                try
                    f = obj.cub_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    f = NaN(obj.m_nonlinear_ub, 1);
                end
                if ~isrealvector(f) && ~isempty(f)
                    error("MATLAB:Problem:InvalidOutputForCUB", "The output of method `cub` in `Problem` must be a real vector.")
                end
                try
                    f = double(f);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    f = NaN;
                end
            end

            if numel(f) ~= obj.m_nonlinear_ub
                error("MATLAB:Problem:cubx_m_nonlinear_ub_NotConsistent", "The size of cub(x) is not consistent with m_nonlinear_ub=%d.\n\nCurrent x:\n%s\n\nCurrent cub(x):\n%s", obj.m_nonlinear_ub, mat2str(x(:), 16), mat2str(f(:), 16));
            end
        end

        function f = ceq(obj, x)
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForCEQ", "The input `x` for method `ceq` in `Problem` must be a real vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForCEQ", "The input `x` for method `ceq` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.ceq_)
                f = NaN(0, 1);
            else
                try
                    f = obj.ceq_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    f = NaN(obj.m_nonlinear_eq, 1);
                end
                if ~isrealvector(f) && ~isempty(f)
                    error("MATLAB:Problem:InvalidOutputForCEQ", "The output of method `ceq` in `Problem` must be a vector.")
                end
                try
                    f = double(f);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    f = NaN;
                end
            end

            if numel(f) ~= obj.m_nonlinear_eq
                error("MATLAB:Problem:ceqx_m_nonlinear_eq_NotConsistent", "The size of `ceq(x)` is not consistent with `m_nonlinear_eq`=%d.\n\nCurrent x:\n%s\n\nCurrent ceq(x):\n%s", obj.m_nonlinear_eq, mat2str(x(:), 16), mat2str(f(:), 16));
            end
        end

        function J = jcub(obj, x)
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForJCUB", "The input `x` for method `jcub` in `Problem` must be a real vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForJCUB", "The input `x` for method `jcub` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.jcub_)
                J = NaN(0, 1);
            else
                try
                    J = obj.jcub_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    J = NaN(obj.m_nonlinear_ub, obj.n);
                end
                if ~isrealmatrix(J) && ~isempty(J)
                    error("MATLAB:Problem:InvalidOutputForJCUB", "The output of method `jcub` in `Problem` must be a real matrix.")
                end
                if ~isequal(size(J), [obj.m_nonlinear_ub, obj.n]) && ~isempty(J)
                    error("MATLAB:Problem:jcubx_m_nonlinear_ub_n_NotConsistent", "The shape of `jcub(x)` is not consistent with `m_nonlinear_ub`=%d and `n`=%d.", obj.m_nonlinear_ub, obj.n)
                end
                try
                    J = double(J);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    J = NaN(obj.m_nonlinear_ub, obj.n);
                end
            end
        end

        function J = jceq(obj, x)
            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForJCEQ", "The input `x` for method `jceq` in `Problem` must be a real vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForJCEQ", "The input `x` for method `jceq` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.jceq_)
                J = NaN(0, 1);
            else
                try
                    J = obj.jceq_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    J = NaN(obj.m_nonlinear_eq, obj.n);
                end
                if ~isrealmatrix(J) && ~isempty(J)
                    error("MATLAB:Problem:InvalidOutputForJCEQ", "The output of method `jceq` in `Problem` must be a real matrix.")
                end
                if ~isequal(size(J), [obj.m_nonlinear_eq, obj.n]) && ~isempty(J)
                    error("MATLAB:Problem:jceqx_m_nonlinear_eq_n_NotConsistent", "The shape of `jceq(x)` is not consistent with `m_nonlinear_eq`=%d and `n`=%d.", obj.m_nonlinear_eq, obj.n)
                end
                try
                    J = double(J);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    J = NaN(obj.m_nonlinear_eq, obj.n);
                end
            end
        end

        function H = hcub(obj, x)
            % H is a cell whose i-th element is the Hessian of the i-th nonlinear inequality constraint.

            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForHCUB", "The input `x` for method `hcub` in `Problem` must be a real vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForHCUB", "The input `x` for method `hcub` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.hcub_)
                H = cell(0, 1);
            else
                try
                    H = obj.hcub_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    H = cell(obj.m_nonlinear_ub, 1);
                    for i = 1:obj.m_nonlinear_ub
                        H{i} = NaN(obj.n, obj.n);
                    end
                end
                if ~(iscell(H) && numel(H) == obj.m_nonlinear_ub) && ~isempty(H)
                    error("MATLAB:Problem:InvalidOutputForHCUB", "The output of method `hcub` in `Problem` must be a cell with %d elements.", obj.m_nonlinear_ub)
                end
                for i = 1:obj.m_nonlinear_ub
                    if ~isrealmatrix(H{i}) && ~isempty(H{i})
                        error("MATLAB:Problem:InvalidOutputForHCUB", "The output of method `hcub` in `Problem` must be a cell whose i-th element is a real matrix.")
                    end
                    if ~isequal(size(H{i}), [obj.n, obj.n]) && ~isempty(H{i})
                        error("MATLAB:Problem:hcubx_m_nonlinear_ub_n_NotConsistent", "The shape of the i-th Hessian in `hcub(x)` is not consistent with `n`=%d.", obj.n)
                    end
                    try
                        H{i} = double(H{i});
                    catch ME
                        warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                        H{i} = NaN(obj.n, obj.n);
                    end
                end
            end
        end

        function H = hceq(obj, x)
            % H is a cell whose i-th element is the Hessian of the i-th nonlinear equality constraint.

            if ~isrealvector(x)
                error("MATLAB:Problem:InvalidInputForHCEQ", "The input `x` for method `hceq` in `Problem` must be a real vector.")
            end

            if numel(x) ~= obj.n
                error("MATLAB:Problem:WrongSizeInputForHCEQ", "The input `x` for method `hceq` in `Problem` must have size %d.", obj.n)
            end

            if isempty(obj.hceq_)
                H = cell(0, 1);
            else
                try
                    H = obj.hceq_(x);
                catch ME
                    warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                    H = cell(obj.m_nonlinear_eq, 1);
                    for i = 1:obj.m_nonlinear_eq
                        H{i} = NaN(obj.n, obj.n);
                    end
                end
                if ~(iscell(H) && numel(H) == obj.m_nonlinear_eq) && ~isempty(H)
                    error("MATLAB:Problem:InvalidOutputForHCEQ", "The output of method `hceq` in `Problem` must be a cell with %d elements.", obj.m_nonlinear_eq)
                end
                for i = 1:obj.m_nonlinear_eq
                    if ~isrealmatrix(H{i}) && ~isempty(H{i})
                        error("MATLAB:Problem:InvalidOutputForHCEQ", "The output of method `hceq` in `Problem` must be a cell whose i-th element is a real matrix.")
                    end
                    if ~isequal(size(H{i}), [obj.n, obj.n]) && ~isempty(H{i})
                        error("MATLAB:Problem:hceqx_m_nonlinear_eq_n_NotConsistent", "The shape of the i-th Hessian in `hceq(x)` is not consistent with `n`=%d.", obj.n)
                    end
                    try
                        H{i} = double(H{i});
                    catch ME
                        warning(ME.identifier, '%s', shortenMessageForLog(ME.message));
                        H{i} = NaN(obj.n, obj.n);
                    end
                end
            end
        end

        function reason = project_x0(obj)
            % Project the initial guess onto the feasible region. REASON is empty when the point
            % was projected (or nothing was to be done) and otherwise says why it could not be.
            reason = '';
            function val = dist_x0_sq(x)
                val = norm(x - obj.x0)^2;
            end
            function [c, ceq] = nonlcon(x)
                c = obj.cub(x);
                ceq = obj.ceq(x);
            end
            tol = 1e-16;
            if strcmp(obj.ptype, 'u')
                return
            elseif strcmp(obj.ptype, 'b')
                obj.x0 = min(max(obj.x0, obj.xl), obj.xu);
            elseif strcmp(obj.ptype, 'l') && obj.m_linear_ub == 0 && all(obj.xl == -Inf) && all(obj.xu == Inf)
                try
                    [~, res] = evalc('lsqr(obj.aeq, obj.beq - obj.aeq * obj.x0, tol)');
                    obj.x0 = obj.x0 + res;
                catch err
                    reason = err.message;
                end
            elseif strcmp(obj.ptype, 'l') && exist('lsqlin') == 2
                try
                    opts = optimoptions('lsqlin', 'OptimalityTolerance', tol, 'ConstraintTolerance', tol);
                    [~, res] = evalc('lsqlin(eye(obj.n), obj.x0, obj.aub, obj.bub, obj.aeq, obj.beq, obj.xl, obj.xu, obj.x0, opts)');
                    obj.x0 = res;
                catch err
                    reason = err.message;
                end
            elseif ~strcmp(obj.ptype, 'u') && exist('fmincon') == 2
                try
                    opts = optimoptions('fmincon', 'OptimalityTolerance', tol, 'ConstraintTolerance', tol);
                    [~, res] = evalc('fmincon(@(x) dist_x0_sq(x), obj.x0, obj.aub, obj.bub, obj.aeq, obj.beq, obj.xl, obj.xu, @(x) nonlcon(x), opts)');
                    obj.x0 = res;
                catch err
                    reason = err.message;
                end
            else
                reason = 'lsqlin and fmincon of the Optimization Toolbox are not available';
            end
        end
    end

    methods (Hidden)
        function checkConstraintData(obj)
            % Refuse constraint data that have no meaning as constraints.
            for name = {'xl', 'xu', 'aub', 'bub', 'aeq', 'beq'}
                refuseInvalidEntries(obj.(name{1}), name{1});
            end
        end

        function reason = referenceFallbackReason(obj)
            % Retained metadata for reports, not a user reference mode.
            reason = obj.reference_fallback_reason_;
        end

        % The name becomes file names and labels, so it must be one piece of
        % text. This is not done in set.name: a setter that raises makes `load`
        % reset the name of a saved object to the default, without a warning.
        function checkName(obj)
            if ~isScalarText(obj.name)
                error("MATLAB:Problem:name_NotText", "The argument `name` for `Problem` must be a char row or a string scalar.")
            end
        end
    end

    methods (Access = protected)
        function value = constraintDimension(obj,channel)
            % Ordinary Problem dimensions follow the current probe point (x0).
            % Composable views override only this metadata boundary, never
            % observed callbacks. Absence or a successfully empty result means
            % no constraints. A failed probe must propagate, not silently
            % classify the problem as unconstrained, and is not cached.
            if strcmp(channel,'cub')
                callback = obj.cub_;
            else
                callback = obj.ceq_;
            end
            if isempty(callback)
                value = 0;
                return
            end
            point = obj.constraintProbePoint();
            k = find(strcmp({obj.dimension_cache_.channel}, channel), 1);
            if ~isempty(k) && isequaln(obj.dimension_cache_(k).point, point)
                value = obj.dimension_cache_(k).value;
                return
            end
            value = numel(callback(point));
            entry = struct('channel', channel, 'point', point, 'value', value);
            if isempty(k)
                obj.dimension_cache_(end + 1) = entry;
            else
                obj.dimension_cache_(k) = entry;
            end
        end
        function x = constraintProbePoint(obj)
            % Dependent dimensions remain live when x0/callbacks are changed.
            x = obj.x0;
        end
    end
end

function refuseInvalidEntries(value, name)
    [entry, rule] = optiprofiler_internal.invalidConstraintEntry(value, name);
    if ~isempty(entry)
        error("MATLAB:Problem:" + name + "_InvalidValue", ...
            "The argument `%s` for `Problem` has the invalid entry %g: %s.", name, entry, rule);
    end
end

function value = realAsDouble(value)
% Real numeric data as double precision numbers; anything else is returned as
% it is and rejected by the checks of the constructor. MATLAB combines an
% integer with a SCALAR double in integer arithmetic, rounded and saturated,
% and refuses to combine it with an array: with int32 data, xl - x was 0 for
% xl = 0 and x = -0.3, a feature that moves the variables posed the bounds
% -1 and 2 for -0.25 and 1.75, and problems of several variables failed with
% MATLAB:mixedClasses. Single precision data were transported in single
% precision. The Python implementation converts the same data to float.
    if isnumeric(value) && isreal(value) && ~isa(value, 'double')
        value = double(value);
    end
end
