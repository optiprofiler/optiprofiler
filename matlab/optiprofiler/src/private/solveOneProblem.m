function [result, projection_failure] = solveOneProblem(solvers, problem, feature, problem_name, len_problem_names, profile_options, is_plot, path_hist_plots, capture_presentation, experiment_plan)
%SOLVEONEPROBLEM solves one problem with all the solvers in solvers list.
%   The input is an ordinary Problem; one FeaturedProblem records each actual
%   solver invocation. The controller supplies the already resolved role plan.
    if nargin < 9, capture_presentation = false; end

    solver_names = profile_options.(ProfileOptionKey.SOLVER_NAMES.value);
    solver_names = cellfun(@(s) strrep(s, '\_', '_'), solver_names, 'UniformOutput', false);    % Remove backslash from the solver names.
    if isfield(profile_options, 'solver_log_names')
        solver_log_names = profile_options.solver_log_names;
    else
        solver_log_names = solver_names;
    end
    solver_log_names = cellfun(@(s) strrep(s, '\_', '_'), solver_log_names, 'UniformOutput', false);
    result = struct();

    if ~isa(problem, 'Problem')
        error("MATLAB:solveOneProblem:invalid_problem", "The problem provided is not a valid Problem object.\n");
    end

    % Project the initial point if necessary. When it cannot be done (the Optimization Toolbox, which
    % provides lsqlin and fmincon, may be missing or its licence unavailable), the solvers start from
    % the initial point of the problem, as before, and the caller says so: PROJECTION_FAILURE holds
    % the reason.
    projection_failure = '';
    if profile_options.(ProfileOptionKey.PROJECT_X0.value)
        projection_failure = problem.project_x0;
        if ~isempty(projection_failure)
            projection_failure = shortenMessageForLog(projection_failure);
        end
    end

    % Solve the problem with each solver.
    n_solvers = length(solvers);
    n_runs = experiment_plan.n_runs;
    max_eval = profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value) * problem.n;
    max_eval = ceil(max_eval);  % Ensure max_eval is an integer greater than or equal to 1.
    checkHistoryMemory(problem, problem_name, n_solvers, n_runs, max_eval, profile_options);
    n_eval = zeros(n_solvers, n_runs);
    fun_history = NaN(n_solvers, n_runs, max_eval);
    fun_out = NaN(n_solvers, n_runs);
    maxcv_history = NaN(n_solvers, n_runs, max_eval);
    maxcv_out = NaN(n_solvers, n_runs);
    fun_inits = NaN(n_runs, 1);
    maxcv_inits = NaN(n_runs, 1);
    reference_records = cell(n_runs, 1);
    reference_fallback_reasons = cell(n_runs, 1);
    preflighted = false(n_runs, 1);
    computation_time = NaN(n_solvers, n_runs);
    solvers_success = false(n_solvers, n_runs);
    % solver_abnormal_terminations(i_solver, i_run) is true when the
    % solver call raised an exception; solver_output_fallbacks is true
    % when the output x was reset to the initial guess because the
    % solver did not return a usable point (raised, or returned an
    % empty value). These two flags feed dedicated report sections in
    % benchmark.m so the user can see which (problem, solver, run)
    % triples were affected by the OUTPUT-BASED PENALTY mechanism
    % documented above.
    solver_abnormal_terminations = false(n_solvers, n_runs);
    solver_output_fallbacks = false(n_solvers, n_runs);
    % Among the abnormal terminations, the runs that ended because the package refused an evaluation
    % at two times the budget; the report lists them apart from the failures of a solver.
    solver_evaluation_limit_stops = false(n_solvers, n_runs);
    refused_evaluations = false(n_solvers, n_runs);

    % The controller resolved policy once for this role. A planned call is not
    % an observation; real_n_runs is updated only when a solver is invoked.
    planned_runs = experiment_plan.planned_runs;
    real_n_runs = zeros(n_solvers, 1);
    runtime_receipts = cell(n_solvers, n_runs);

    len_solver_log_names = max(cellfun(@length, solver_log_names));

    for i_solver = 1:n_solvers
        for i_run = 1:planned_runs(i_solver)
            if ~profile_options.(ProfileOptionKey.SILENT.value)
                fprintf('\n');
                format_info_start = sprintf("Start  solving    %%-%ds with %%-%ds (run %%2d/%%2d).", len_problem_names, len_solver_log_names);
                printOptiProfilerMessage('INFO', sprintf(format_info_start, problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver)));
            end

            % Construct featured_problem.
            real_seed = mod(23333 * profile_options.(ProfileOptionKey.SEED.value) + 211 * i_run, 2^32);
            featured_problem = FeaturedProblem(problem, feature, max_eval, real_seed);

            % Save the problem information.
            problem_type = featured_problem.ptype;
            problem_dim = featured_problem.n;
            problem_mb = featured_problem.mb;
            problem_mlcon = featured_problem.mlcon;
            problem_mnlcon = featured_problem.mnlcon;
            problem_mcon = featured_problem.mcon;
            fun_inits(i_run) = featured_problem.fun_init;
            reference_records{i_run} = featured_problem.reference;
            reference_fallback_reasons{i_run} = featured_problem.referenceFallbackReason();
            maxcv_inits(i_run) = featured_problem.maxcv_init;
            % Preflight: scoring converts each primary record with this merit
            % and this run's maxcv_init, so a non-finite target is already
            % certain here. Fail before the run's first solver call rather than
            % after every solve. Plain-baseline records are never targets.
            if strcmp(experiment_plan.role, 'primary') && ~isempty(reference_records{i_run}) && ~preflighted(i_run)
                preflighted(i_run) = true;
                referenceTarget(normalizeProblemReference(reference_records{i_run}), ...
                    profile_options.(ProfileOptionKey.MERIT_FUN.value), maxcv_inits(i_run), problem_name, i_run);
            end

            % Solve the problem with the solver.
            %
            % Pre-assign x to the modified initial guess so that we always
            % have a valid point at which to evaluate the output, even if
            % the solver crashes inside the inner try below (and therefore
            % never assigns x). This fallback to x0 is an INTENTIONAL
            % output-based penalty for failed runs: the output value is
            % recorded at x0 and the flagged run never passes the
            % output-based test (the value alone could, if it meets the
            % target), while the history-based profile / score is
            % unaffected because it is built from featured_problem.fun_hist /
            % featured_problem.maxcv_hist which already contain every
            % evaluation the solver actually performed before crashing. We
            % deliberately do NOT recover the best evaluated point from
            % the history for the output-based score: the user only ever
            % sees the point a solver returns, so a crashed run must be
            % punished there. Falling back to x0 is the most basic choice
            % that is solver-independent.
            x = featured_problem.x0;
            % From here on, a copy of the problem on a worker of a parallel pool refuses to evaluate.
            featured_problem.recordRun();
            % Solver callbacks may change warning settings or throw. A caller's
            % disabled warnings must not become enabled after a benchmark.
            warning_state = warning;
            warning_cleanup = onCleanup(@() warning(warning_state));
            warning('off', 'all');
            % Record the START timestamp as a POSIX second (double).
            % We deliberately avoid tic/toc here because the
            % underlying high-resolution counter that tic/toc reads
            % can occasionally appear to step backward on some
            % systems (observed on Linux with OptiProfiler; the
            % originally documented case was AMD/Windows). tic/toc
            % subtracts two uint64 ticks MODULO 2^64, so any tiny
            % backward step produces an elapsed time near
            % 2^64/1e6 ~ 1.8e13 s. By storing the start and end as
            % plain doubles and subtracting them directly, the
            % result is always a regular IEEE double difference; a
            % non-monotonic event surfaces as a small NEGATIVE
            % number, which we can detect and clamp. The MathWorks
            % Support Team accepted answer at MathWorks Answers
            % #97194 describes the root cause (a non-monotonic CPU
            % cycle counter used as the time source) which is
            % platform-agnostic:
            %   https://www.mathworks.com/matlabcentral/answers/97194
            time_start_posix = posixtime(datetime('now'));
            try
                try
                    real_n_runs(i_solver) = real_n_runs(i_solver) + 1;
                    if profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) == 2
                        switch problem_type
                            case 'u'
                                x = solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0);
                            case 'b'
                                x = solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu);
                            case 'l'
                                x = solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu, featured_problem.aub, featured_problem.bub, featured_problem.aeq, featured_problem.beq);
                            case 'n'
                                x = solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu, featured_problem.aub, featured_problem.bub, featured_problem.aeq, featured_problem.beq, @(x) featured_problem.cub(x), @(x) featured_problem.ceq(x));
                        end
                    else
                        switch problem_type
                            case 'u'
                                [~, x] = evalc('solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0)');
                            case 'b'
                                [~, x] = evalc('solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu)');
                            case 'l'
                                [~, x] = evalc('solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu, featured_problem.aub, featured_problem.bub, featured_problem.aeq, featured_problem.beq)');
                            case 'n'
                                [~, x] = evalc('solvers{i_solver}(@(x) featured_problem.fun(x), featured_problem.x0, featured_problem.xl, featured_problem.xu, featured_problem.aub, featured_problem.bub, featured_problem.aeq, featured_problem.beq, @(x) featured_problem.cub(x), @(x) featured_problem.ceq(x))');
                        end
                    end
                catch Exception
                    % Mark this (solver, run) as abnormally terminated;
                    % x keeps its pre-assigned featured_problem.x0 value
                    % and the fallback flag will also be set below
                    % (since x is featured_problem.x0 here).
                    solver_abnormal_terminations(i_solver, i_run) = true;
                    solver_output_fallbacks(i_solver, i_run) = true;
                    solver_evaluation_limit_stops(i_solver, i_run) = featured_problem.evaluation_limit_reached;
                    refused_evaluations(i_solver, i_run) = isRefusedEvaluation(Exception);
                    if profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) ~= 0
                        if solver_evaluation_limit_stops(i_solver, i_run)
                            % Not a failure of the solver, and not worth a warning for each run: the
                            % library that is being solved gets one warning for all of them.
                            printOptiProfilerMessage('INFO', sprintf('%s did not stop within the budget on %s (run %d/%d): OptiProfiler ended the run after %d evaluations, two times the budget of %d.', solver_log_names{i_solver}, problem_name, i_run, planned_runs(i_solver), 2 * max_eval, max_eval));
                        else
                            printOptiProfilerMessage('WARNING', sprintf('An error occurred while solving %s with %s (run %d/%d): %s', problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver), shortenMessageForLog(Exception.message)));
                        end
                    end
                end

                % Ensure x is a valid non-empty vector. If the solver did
                % not raise but returned an empty value, still fall back
                % to the initial guess. This is the same OUTPUT-BASED
                % PENALTY mechanism described above for the crash case:
                % an empty return is treated as "no usable output", so
                % the run never passes the output-based test while the
                % history-based score keeps using featured_problem.*_hist.
                if isempty(x)
                    x = featured_problem.x0;
                    solver_output_fallbacks(i_solver, i_run) = true;
                end

                % Read the END timestamp (POSIX second, double) and
                % take the straightforward double difference. Both
                % endpoints are kept as plain doubles, so the result
                % is a regular IEEE difference: a non-monotonic clock
                % shows up as a small negative number, not as a
                % uint64 wrap-around (~2^64/1e6 s).
                time_end_posix = posixtime(datetime('now'));
                elapsed_s = time_end_posix - time_start_posix;

                if elapsed_s < 0
                    % Backward clock event between the two POSIX
                    % reads (NTP step, suspend/resume, or per-core
                    % cycle-counter desynchronization). Warn on a
                    % single line with both raw timestamps + the
                    % MathWorks #97194 link for traceability, and
                    % clamp the recorded duration to 0.
                    if ~profile_options.(ProfileOptionKey.SILENT.value)
                        printOptiProfilerMessage('WARNING', sprintf('Negative elapsed time for %s with %s (run %d/%d): t_start=%.6f t_end=%.6f diff=%.6g s (clamped to 0; see https://www.mathworks.com/matlabcentral/answers/97194).', problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver), time_start_posix, time_end_posix, elapsed_s));
                    end
                    elapsed_s = 0;
                elseif ~isfinite(elapsed_s) || elapsed_s > 1e7
                    % Defensive upper bound: NTP jumps forward,
                    % manual clock changes, etc. >1e7 s (~115 days)
                    % is far beyond any realistic single solver run.
                    % Record NaN so downstream omitnan sums skip it.
                    if ~profile_options.(ProfileOptionKey.SILENT.value)
                        printOptiProfilerMessage('WARNING', sprintf('Implausibly large elapsed time %.6g s for %s with %s (run %d/%d): t_start=%.6f t_end=%.6f (recorded as NaN; see https://www.mathworks.com/matlabcentral/answers/97194).', elapsed_s, problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver), time_start_posix, time_end_posix));
                    end
                    elapsed_s = NaN;
                end
                computation_time(i_solver, i_run) = elapsed_s;

                % Use initialization/history truth without recording another
                % oracle call. The helper applies the affine map internally;
                % the solver's returned point is never snapped to a mesh.
                [fun_out(i_solver, i_run), maxcv_out(i_solver, i_run)] = featured_problem.evaluateTruth(x);
                % Calculate the minimum function value and the minimum constraint violation, omitting the NaN values.
                if isempty(featured_problem.fun_hist)
                    fun_min = NaN;
                else
                    fun_min = min(featured_problem.fun_hist, [], 'omitnan');
                end
                if isempty(featured_problem.maxcv_hist)
                    maxcv_min = NaN;
                else
                    maxcv_min = min(featured_problem.maxcv_hist, [], 'omitnan');
                end
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    format_info_end = sprintf("Finish solving    %%-%ds with %%-%ds (run %%2d/%%2d) in %%.2f seconds.", len_problem_names, len_solver_log_names);
                    printOptiProfilerMessage('INFO', sprintf(format_info_end, problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver), computation_time(i_solver, i_run)));
                    % A run without a point of the solver (it raised an error, was ended at the
                    % limit, or returned nothing) is recorded at the initial point: the log says so
                    % instead of presenting that value as the output of the solver. A run without
                    % any evaluation has no best value.
                    run_label = sprintf(sprintf('%%-%ds with %%-%ds (run %%2d/%%2d)', len_problem_names, len_solver_log_names), problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver));
                    output_values = sprintf('f = %10.4e', fun_out(i_solver, i_run));
                    best_values = sprintf('f = %10.4e', fun_min);
                    if ~strcmp(problem_type, 'u')
                        output_values = sprintf('%s, maxcv = %10.4e', output_values, maxcv_out(i_solver, i_run));
                        best_values = sprintf('%s, maxcv = %10.4e', best_values, maxcv_min);
                    end
                    if solver_output_fallbacks(i_solver, i_run)
                        output_values = ['none, the initial point is recorded instead: ', output_values];
                    end
                    if isempty(featured_problem.fun_hist)
                        best_values = 'none, no point was evaluated';
                    end
                    printOptiProfilerMessage('INFO', sprintf('Output result for %s: %s.', run_label, output_values));
                    printOptiProfilerMessage('INFO', sprintf('Best   result for %s: %s.', run_label, best_values));
                end

                % Clear the solution.
                clear x;
            catch Exception
                if profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) ~= 0
                    printOptiProfilerMessage('WARNING', sprintf('An error occurred while processing the solution of %s from %s (run %d/%d): %s', problem_name, solver_log_names{i_solver}, i_run, planned_runs(i_solver), shortenMessageForLog(Exception.message)));
                end
                % Clear the solution.
                clear x;
            end
            clear warning_cleanup;
            failure = featured_problem.historyFailure();
            if ~isempty(failure) && ~profile_options.(ProfileOptionKey.SILENT.value)
                printOptiProfilerMessage('WARNING', sprintf( ...
                    'Reference history unavailable for %s with %s (run %d): %s: %s', ...
                    problem_name, solver_log_names{i_solver}, i_run, failure.identifier, failure.message));
            end
            n_eval(i_solver, i_run) = featured_problem.n_eval_fun;
            fun_history(i_solver, i_run, 1:n_eval(i_solver, i_run)) = featured_problem.fun_hist(1:n_eval(i_solver, i_run));
            maxcv_history(i_solver, i_run, 1:n_eval(i_solver, i_run)) = featured_problem.maxcv_hist(1:n_eval(i_solver, i_run));
            if n_eval(i_solver, i_run) > 0
                fun_history(i_solver, i_run, n_eval(i_solver, i_run)+1:end) = fun_history(i_solver, i_run, n_eval(i_solver, i_run));
                maxcv_history(i_solver, i_run, n_eval(i_solver, i_run)+1:end) = maxcv_history(i_solver, i_run, n_eval(i_solver, i_run));
                solvers_success(i_solver, i_run) = true;
            end
            % Snapshot only after actual execution and non-recording output
            % scoring. Copied slots stay empty: they did not run an oracle.
            runtime_receipts{i_solver, i_run} = featured_problem.runtimeReceipt();
            if ~isempty(failure)
                % The native archive already retains actual runtime receipts.
                % Keep the first bounded cause there even in silent mode;
                % controller logging/reporting must not rely on live objects.
                runtime_receipts{i_solver, i_run}.reference_history_failure = failure;
            end
        end
        % If real_n_runs(i_solver) == 1 ~= n_runs, then we need to copy the result to the other runs.
        if real_n_runs(i_solver) == 1 && n_runs > 1
            for j = 2:n_runs
                n_eval(i_solver, j) = n_eval(i_solver, 1);
                fun_history(i_solver, j, :) = fun_history(i_solver, 1, :);
                maxcv_history(i_solver, j, :) = maxcv_history(i_solver, 1, :);
                fun_out(i_solver, j) = fun_out(i_solver, 1);
                maxcv_out(i_solver, j) = maxcv_out(i_solver, 1);
                solver_abnormal_terminations(i_solver, j) = solver_abnormal_terminations(i_solver, 1);
                solver_output_fallbacks(i_solver, j) = solver_output_fallbacks(i_solver, 1);
                solver_evaluation_limit_stops(i_solver, j) = solver_evaluation_limit_stops(i_solver, 1);
                refused_evaluations(i_solver, j) = refused_evaluations(i_solver, 1);
            end
        end
    end
    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf("\n");
    end

    % Complete fun_inits and maxcv_inits if real_n_runs(i_solver) < n_runs for all solvers.
    % In this case, real_n_runs(i_solver) should be 1 for all solvers.
    if max(real_n_runs) < n_runs
        for i_run = 2:n_runs
            fun_inits(i_run) = fun_inits(1);
            maxcv_inits(i_run) = maxcv_inits(1);
            reference_records{i_run} = reference_records{1};
            reference_fallback_reasons{i_run} = reference_fallback_reasons{1};
        end
    end

    % Return the result.
    result.fun_history = fun_history;
    result.maxcv_history = maxcv_history;
    result.fun_out = fun_out;
    result.maxcv_out = maxcv_out;
    result.fun_inits = fun_inits;
    result.maxcv_inits = maxcv_inits;
    result.reference_records = reference_records;
    result.reference_fallback_reasons = reference_fallback_reasons;
    result.n_eval = n_eval;
    result.problem_name = problem_name;
    result.problem_type = problem_type;
    result.problem_dim = problem_dim;
    result.problem_mb = problem_mb;
    result.problem_mlcon = problem_mlcon;
    result.problem_mnlcon = problem_mnlcon;
    result.problem_mcon = problem_mcon;
    result.computation_time = computation_time;
    result.solvers_success = solvers_success;
    result.solver_abnormal_termination = solver_abnormal_terminations;
    result.solver_output_fallback = solver_output_fallbacks;
    result.solver_evaluation_limit_stop = solver_evaluation_limit_stops;
    % For one warning of the library (see solveAllProblems); not saved with the experiment.
    result.refused_evaluations = refused_evaluations;
    % Controller metadata. retainedExecutionMetadata keeps real_n_runs,
    % oracle_seeds and runtime_receipts in the numerical archive (see
    % solveAllProblems); presentation caches stay transient.
    % oracle_seeds are the actual FeaturedProblem seeds of runs 1..n_runs
    % under MATLAB's 1-based rule (see real_seed above); repeated slots
    % reuse run 1. Python records its own 0-based rule; neither is changed.
    result.eval_report_metadata = struct('real_n_runs', real_n_runs, 'render_status', 'not_requested', ...
        'runtime_receipts', {runtime_receipts}, ...
        'oracle_seeds', mod(23333 * profile_options.(ProfileOptionKey.SEED.value) + 211 * (1:n_runs), 2^32));

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%% History plots of the computation %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    if is_plot && strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'parallel')
        if capture_presentation
            [result.eval_report_metadata.render_status, result.eval_report_metadata.plot_presentation] = exportHist(problem_name, problem_type, problem_dim, solver_names, solvers_success, fun_history, maxcv_history, fun_inits, maxcv_inits, n_eval, profile_options, path_hist_plots);
        else
            result.eval_report_metadata.render_status = exportHist(problem_name, problem_type, problem_dim, solver_names, solvers_success, fun_history, maxcv_history, fun_inits, maxcv_inits, n_eval, profile_options, path_hist_plots);
        end
    end
end

function refused = isRefusedEvaluation(err)
% Whether an error, or an error that caused it, is the refusal of an evaluation (see FeaturedProblem).
% The errors of a worker arrive with their identifier, or as the remote cause of a parallel error;
% a solver may put them into the message of an error of its own.
    refused = strcmp(err.identifier, 'OptiProfiler:EvaluationElsewhere') || ...
        contains(err.message, 'The functions that OptiProfiler gives to a solver were called on a worker');
    causes = err.cause;
    if isprop(err, 'remotecause')
        causes = [causes(:); err.remotecause(:)];
    end
    for i = 1:numel(causes)
        refused = refused || isRefusedEvaluation(causes{i});
    end
end
