function [results, n_selected, names_left] = solveAllProblems(solvers, plib, feature, problem_options, profile_options, is_plot, path_hist_plots, names_left, is_last_library)
%SOLVEALLPROBLEMS solves all problems in plib satisfying problem_options using solvers in the solvers and stores the computing results.
%   NAMES_LEFT holds the names of the option problem_names that no library has offered so far; what
%   is left at the last library is named in a warning before its problems are solved.

    results = struct();
    n_selected = 0;
    if nargin < 9, names_left = {}; is_last_library = false; end

    % Get satisfied problem names.
    option_select = problem_options;
    if isfield(option_select, ProblemOptionKey.PLIBS.value)
        option_select = rmfield(option_select, ProblemOptionKey.PLIBS.value);
    end
    if isfield(option_select, ProblemOptionKey.PROBLEM_NAMES.value)
        option_select = rmfield(option_select, ProblemOptionKey.PROBLEM_NAMES.value);
    end
    if isfield(option_select, ProblemOptionKey.EXCLUDELIST.value)
        option_select = rmfield(option_select, ProblemOptionKey.EXCLUDELIST.value);
    end
    selector_name = [plib, '_select'];
    select = str2func(selector_name);
    try
        if isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value)
            problem_names = problem_options.(ProblemOptionKey.PROBLEM_NAMES.value);
        else
            problem_names = {};
        end
        if isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
            exclude_list = problem_options.(ProblemOptionKey.EXCLUDELIST.value);
        else
            exclude_list = {};
        end
        % Try to use selector function to select problems.
        selected_problem_names = select(option_select);
        % Make sure selected_problem_names is a cell row vector.
        if size(selected_problem_names, 1) > 1
            selected_problem_names = selected_problem_names';
        end
        names_left = setdiff(names_left, selected_problem_names, 'stable');
        if isempty(problem_names)
            problem_names = selected_problem_names;
        else
            % Take an intersection of problem_names and selected_problem_names.
            problem_names = intersect(problem_names, selected_problem_names, 'stable');
            problem_names = unique(problem_names);
        end
        if ~isempty(exclude_list)
            % Remove problems in exclude_list.
            problem_names = setdiff(problem_names, exclude_list, 'stable');
        end
    catch cause
        % A failed selector is not an empty selection, and must never bypass
        % user filters by continuing with an explicit list of problem names.
        failure = MException('OptiProfiler:ProblemSelectionFailed', ...
            'Could not select problems from library ''%s'': %s', plib, cause.message);
        throw(addCause(failure, cause));
    end

    % The number of problems that the options select from the library.
    n_selected = numel(problem_names);
    if is_last_library && ~isempty(names_left)
        % `silent` does not suppress it, because the results lack problems that the caller asked for.
        printOptiProfilerMessage('WARNING', unselectedNamesMessage(names_left, numel(unique(cellstr(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))))));
    end
    if isempty(problem_names)
        if ~profile_options.(ProfileOptionKey.SILENT.value)
            fprintf('\n');
            printOptiProfilerMessage('INFO', sprintf('No problem is selected from "%s".', plib));
        end
        return;
    end

    % Start solving problems.
    loader_name = [plib, '_load'];
    load = str2func(loader_name);
    n_problems = length(problem_names);
    len_problem_names = max(cellfun(@length, problem_names));
    profile_options_log = profile_options;
    profile_options_log.solver_log_names = getSolverLogNames(profile_options.(ProfileOptionKey.SOLVER_NAMES.value), len_problem_names);
    profile_options_log.history_file_names = distinctHistoryFileNames(problem_names);
    max_eval_factor = profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value);
    tmp_results = cell(1, n_problems);
    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf('\n');
        printOptiProfilerMessage('INFO', sprintf('There are %d problems from "%s" to test.', n_problems, plib));
        printSolverLogAliases(profile_options.(ProfileOptionKey.SOLVER_NAMES.value), profile_options_log.solver_log_names);
        fprintf('\n');
    end

    % Determine whether to use sequential mode or parallel mode.
    seqential_mode = (profile_options.(ProfileOptionKey.N_JOBS.value) == 1) || ~setupPool(profile_options.(ProfileOptionKey.N_JOBS.value), profile_options.(ProfileOptionKey.SILENT.value));

    % The following code uses either a for-loop or a parfor-loop depending on the situation.
    % Although the code blocks look similar, this distinction is necessary. When n_jobs == 1 or the
    % parallel pool fails to start, sequential execution is the most reasonable choice.
    if seqential_mode
        for i_problem = 1:n_problems
            problem_name = problem_names{i_problem};
            % Load the problem.
            try
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    loading_info = sprintf('Loading problem   %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(loading_info, problem_name, plib));
                end
                problem = load(problem_name);
            catch
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    fail_load_info = sprintf('Failed to load    %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(fail_load_info, problem_name, plib));
                end
                tmp_results{i_problem} = struct();
                continue;
            end
            result = solveOneProblem(solvers, problem, feature, problem_name, len_problem_names, profile_options_log, is_plot, path_hist_plots);
            tmp_results{i_problem} = result;
        end
    else
        parfor (i_problem = 1:n_problems, profile_options.(ProfileOptionKey.N_JOBS.value))
            problem_name = problem_names{i_problem};
            % Load the problem.
            try
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    loading_info = sprintf('Loading problem   %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(loading_info, problem_name, plib));
                end
                problem = load(problem_name);
            catch
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    fail_load_info = sprintf('Failed to load    %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(fail_load_info, problem_name, plib));
                end
                tmp_results{i_problem} = struct();
                continue;
            end
            result = solveOneProblem(solvers, problem, feature, problem_name, len_problem_names, profile_options_log, is_plot, path_hist_plots);
            tmp_results{i_problem} = result;
        end
    end

    % Delete empty elements (struct) in tmp_results.
    tmp_results = tmp_results(~cellfun(@(x) isempty(fieldnames(x)), tmp_results));
    n_problems = length(tmp_results);

    if all(cellfun(@isempty, tmp_results))
        if ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', sprintf('All problems from "%s" are not solved successfully.', plib));
        end
        return;
    else
        % Process results.
        n_solvers = length(solvers);
        n_runs = feature.options.(FeatureOptionKey.N_RUNS.value);
        problem_types = cell(n_problems, 1);
        problem_dims = NaN(n_problems, 1);
        problem_mbs = NaN(n_problems, 1);
        problem_mlcons = NaN(n_problems, 1);
        problem_mnlcons = NaN(n_problems, 1);
        problem_mcons = NaN(n_problems, 1);
        fun_outs = NaN(n_problems, n_solvers, n_runs);
        maxcv_outs = NaN(n_problems, n_solvers, n_runs);
        fun_inits = NaN(n_problems, n_runs);
        maxcv_inits = NaN(n_problems, n_runs);
        n_evals = NaN(n_problems, n_solvers, n_runs);
        problem_names = cell(1, n_problems);
        computation_times = NaN(n_problems, n_solvers, n_runs);
        solvers_successes = NaN(n_problems, n_solvers, n_runs);
        % Per-(problem, solver, run) flags for the §6 report sections.
        solver_abnormal_terminations = false(n_problems, n_solvers, n_runs);
        solver_output_fallbacks = false(n_problems, n_solvers, n_runs);
        solver_evaluation_limit_stops = false(n_problems, n_solvers, n_runs);
        refused_evaluations = false(n_problems, n_solvers, n_runs);
        for i_problem = 1:n_problems
            result = tmp_results{i_problem};
            problem_types{i_problem} = result.problem_type;
            problem_dims(i_problem) = result.problem_dim;
            problem_mbs(i_problem) = result.problem_mb;
            problem_mlcons(i_problem) = result.problem_mlcon;
            problem_mnlcons(i_problem) = result.problem_mnlcon;
            problem_mcons(i_problem) = result.problem_mcon;
            fun_outs(i_problem, :, :) = result.fun_out;
            maxcv_outs(i_problem, :, :) = result.maxcv_out;
            fun_inits(i_problem, :) = result.fun_inits;
            maxcv_inits(i_problem, :) = result.maxcv_inits;
            n_evals(i_problem, :, :) = result.n_eval;
            problem_names{i_problem} = result.problem_name;
            computation_times(i_problem, :, :) = result.computation_time;
            solvers_successes(i_problem, :, :) = result.solvers_success;
            if isfield(result, 'solver_abnormal_termination')
                solver_abnormal_terminations(i_problem, :, :) = result.solver_abnormal_termination;
            end
            if isfield(result, 'solver_output_fallback')
                solver_output_fallbacks(i_problem, :, :) = result.solver_output_fallback;
            end
            if isfield(result, 'solver_evaluation_limit_stop')
                solver_evaluation_limit_stops(i_problem, :, :) = result.solver_evaluation_limit_stop;
            end
            refused_evaluations(i_problem, :, :) = result.refused_evaluations;
        end
        if is_plot
            % The run with the plain feature (run_plain) is not reported a second time.
            warnUnrecordedEvaluations(refused_evaluations, n_evals == 0 & ~solver_output_fallbacks, ...
                sprintf('the problems of "%s"', plib), profile_options.(ProfileOptionKey.SOLVER_NAMES.value));
        end

        if n_problems > 0
            max_max_eval = ceil(max_eval_factor * max(problem_dims));
        else
            max_max_eval = 1;
        end
        fun_histories = NaN(n_problems, n_solvers, n_runs, max_max_eval);
        maxcv_histories = NaN(n_problems, n_solvers, n_runs, max_max_eval);
        for i_problem = 1:n_problems
            max_eval = ceil(max_eval_factor * problem_dims(i_problem));
            result = tmp_results{i_problem};
            fun_histories(i_problem, :, :, 1:max_eval) = result.fun_history;
            maxcv_histories(i_problem, :, :, 1:max_eval) = result.maxcv_history;
            if max_eval > 0
                fun_histories(i_problem, :, :, max_eval+1:end) = repmat(fun_histories(i_problem, :, :, max_eval), 1, 1, 1, size(fun_histories, 4) - max_eval);
                maxcv_histories(i_problem, :, :, max_eval+1:end) = repmat(maxcv_histories(i_problem, :, :, max_eval), 1, 1, 1, size(maxcv_histories, 4) - max_eval);
            end
        end
    end

    results.plib = plib;
    results.solver_names = profile_options.(ProfileOptionKey.SOLVER_NAMES.value);
    results.ptype = problem_options.(ProblemOptionKey.PTYPE.value);
    results.mindim = problem_options.(ProblemOptionKey.MINDIM.value);
    results.maxdim = problem_options.(ProblemOptionKey.MAXDIM.value);
    results.minb = problem_options.(ProblemOptionKey.MINB.value);
    results.maxb = problem_options.(ProblemOptionKey.MAXB.value);
    results.minlcon = problem_options.(ProblemOptionKey.MINLCON.value);
    results.maxlcon = problem_options.(ProblemOptionKey.MAXLCON.value);
    results.minnlcon = problem_options.(ProblemOptionKey.MINNLCON.value);
    results.maxnlcon = problem_options.(ProblemOptionKey.MAXNLCON.value);
    results.mincon = problem_options.(ProblemOptionKey.MINCON.value);
    results.maxcon = problem_options.(ProblemOptionKey.MAXCON.value);
    results.problem_names_options = problem_options.(ProblemOptionKey.PROBLEM_NAMES.value);
    results.excludelist = problem_options.(ProblemOptionKey.EXCLUDELIST.value);
    results.feature_stamp = profile_options.(ProfileOptionKey.FEATURE_STAMP.value);
    % The budget factor of the run. A load draws the history plot of a problem from its padded length,
    % ceil(max_eval_factor * dimension), and cannot take it from its own call.
    results.max_eval_factor = double(profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value));
    results.fun_histories = fun_histories;
    results.maxcv_histories = maxcv_histories;
    results.fun_outs = fun_outs;
    results.maxcv_outs = maxcv_outs;
    results.fun_inits = fun_inits;
    results.maxcv_inits = maxcv_inits;
    results.n_evals = n_evals;
    results.problem_names = problem_names;
    results.problem_types = problem_types;
    results.problem_dims = problem_dims;
    results.problem_mbs = problem_mbs;
    results.problem_mlcons = problem_mlcons;
    results.problem_mnlcons = problem_mnlcons;
    results.problem_mcons = problem_mcons;
    results.computation_times = computation_times;
    results.solvers_successes = solvers_successes;
    results.solver_abnormal_terminations = solver_abnormal_terminations;
    results.solver_output_fallbacks = solver_output_fallbacks;
    results.solver_evaluation_limit_stops = solver_evaluation_limit_stops;
end
