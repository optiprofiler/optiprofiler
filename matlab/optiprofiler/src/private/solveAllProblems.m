function [results, n_selected, names_left] = solveAllProblems(solvers, library, feature, problem_options, profile_options, is_plot, path_hist_plots, eval_report, role, experiment_plan, feature_context, explicit_selection, names_left, is_last_library)
%SOLVEALLPROBLEMS solves all problems from a resolved problem library.
%   N_SELECTED is the number of problems that the options select from the library.
%   EXPLICIT_SELECTION holds the selection options that the caller gave explicitly: a library that
%   is not bundled gets one warning when problems that it selected do not satisfy them.
%   NAMES_LEFT holds the names of the option problem_names that no library has offered so far; what
%   is left at the last library is named in a warning before its problems are solved.

    results = struct();
    n_selected = 0;
    plib = library.name;
    if nargin < 8, eval_report = []; end
    if nargin < 9, role = 'primary'; end
    if nargin < 11, feature_context = struct(); end
    if nargin < 12, explicit_selection = struct(); end
    if nargin < 14, names_left = {}; is_last_library = false; end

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
    select = library.select;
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

    if ~isempty(eval_report)
        % Provider identity without machine paths: registry metadata only.
        provider = struct('name', plib, 'source', 'matlab_problem_library_registry');
        for key = {'select_function', 'load_function', 'api_version', 'role'}
            if isfield(library, key{1}), provider.(key{1}) = library.(key{1}); end
        end
        provider.locked_revision = lockedProblemLibraryRevision(plib);
        eval_report.selection(plib, problem_names, role, provider);
    end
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
    % Metadata belongs to the successfully selected numerical path. Building it
    % earlier would change selector-error/empty-selection behavior and could
    % access a plan absent from legacy private negative-test calls.
    pipeline = optiprofiler_internal.EvalReport.encodeMetadata( ...
        optiprofiler_internal.featureProvenance(feature, experiment_plan, feature_context));
    load = library.load;
    n_problems = length(problem_names);
    len_problem_names = max(cellfun(@length, problem_names));
    profile_options_log = profile_options;
    profile_options_log.solver_log_names = getSolverLogNames(profile_options.(ProfileOptionKey.SOLVER_NAMES.value), len_problem_names);
    % The number of problems that share the arrays of the histories (see checkHistoryMemory).
    profile_options_log.n_selected_problems = n_problems;
    profile_options_log.history_file_names = optiprofiler_internal.distinctHistoryFileNames(problem_names);
    max_eval_factor = profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value);
    tmp_results = cell(1, n_problems);
    load_failure_ids = cell(1, n_problems);
    % The selector of a library applies the selection options itself. The bundled libraries do;
    % another library may not, and then solves problems that the caller excluded.
    check_selection = ~isempty(fieldnames(explicit_selection)) && ~isBundledProblemLibrary(plib);
    selection_mismatches = cell(1, n_problems);
    projection_failures = cell(1, n_problems);
    capture_presentation = ~isempty(eval_report);
    if ~profile_options.(ProfileOptionKey.SILENT.value)
        fprintf('\n');
        if n_problems == 1
            printOptiProfilerMessage('INFO', sprintf('There is 1 problem from "%s" to test.', plib));
        else
            printOptiProfilerMessage('INFO', sprintf('There are %d problems from "%s" to test.', n_problems, plib));
        end
        printSolverLogAliases(profile_options.(ProfileOptionKey.SOLVER_NAMES.value), profile_options_log.solver_log_names);
        fprintf('\n');
    end

    % Determine whether to use sequential mode or parallel mode.
    n_jobs = profile_options.(ProfileOptionKey.N_JOBS.value);
    seqential_mode = n_jobs == 1;
    if ~seqential_mode
        [pool_ready, pool_reason] = setupPool(n_jobs, profile_options.(ProfileOptionKey.SILENT.value));
        seqential_mode = ~pool_ready;
        % The report states the requested n_jobs; record that this library ran sequentially.
        if seqential_mode && ~isempty(eval_report)
            eval_report.addDiagnostic('parallel_pool_unavailable', 'numerical', ...
                struct('library', plib, 'requested_workers', n_jobs, 'reason', pool_reason));
        end
    end

    % The following code uses either a for-loop or a parfor-loop depending on the situation.
    % Although the code blocks look similar, this distinction is necessary. When n_jobs == 1 or the
    % parallel pool fails to start, sequential execution is the most reasonable choice.
    if seqential_mode
        for i_problem = 1:n_problems
            problem_name = problem_names{i_problem};
            load_failure_ids{i_problem} = '';
            selection_mismatches{i_problem} = '';
            projection_failures{i_problem} = '';
            % Load the problem.
            try
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    loading_info = sprintf('Loading problem   %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(loading_info, problem_name, plib));
                end
                problem = load(problem_name);
                % Data set after construction cost this problem, not the run.
                if isa(problem, 'Problem')
                    problem.checkName();
                    problem.checkConstraintData();
                end
            catch load_error
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    fail_load_info = sprintf('Failed to load    %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(fail_load_info, problem_name, plib));
                    % The shortened cause makes provider failures diagnosable from
                    % the log; the report keeps only the exception identifier.
                    printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(load_error.message)));
                end
                tmp_results{i_problem} = struct();
                % Bookkeeping only (report diagnostics); the legacy empty
                % struct sentinel and control flow are unchanged.
                load_failure_ids{i_problem} = loadFailureIdentifier(load_error);
                continue;
            end
            if check_selection
                selection_mismatches{i_problem} = selectionMismatch(problem, explicit_selection);
            end
            [result, projection_failures{i_problem}] = solveOneProblem(solvers, problem, feature, problem_name, len_problem_names, profile_options_log, is_plot, path_hist_plots, capture_presentation, experiment_plan);
            tmp_results{i_problem} = result;
        end
    else
        parfor (i_problem = 1:n_problems, profile_options.(ProfileOptionKey.N_JOBS.value))
            problem_name = problem_names{i_problem};
            load_failure_ids{i_problem} = '';
            selection_mismatches{i_problem} = '';
            projection_failures{i_problem} = '';
            % Load the problem.
            try
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    loading_info = sprintf('Loading problem   %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(loading_info, problem_name, plib));
                end
                problem = load(problem_name);
                % Data set after construction cost this problem, not the run.
                if isa(problem, 'Problem')
                    problem.checkName();
                    problem.checkConstraintData();
                end
            catch load_error
                if ~profile_options.(ProfileOptionKey.SILENT.value)
                    fprintf('\n');
                    fail_load_info = sprintf('Failed to load    %%-%ds from \"%%s\".', len_problem_names);
                    printOptiProfilerMessage('INFO', sprintf(fail_load_info, problem_name, plib));
                    % The shortened cause makes provider failures diagnosable from
                    % the log; the report keeps only the exception identifier.
                    printOptiProfilerMessage('INFO', sprintf('Error message: %s', shortenMessageForLog(load_error.message)));
                end
                tmp_results{i_problem} = struct();
                % Bookkeeping only (report diagnostics); the legacy empty
                % struct sentinel and control flow are unchanged.
                load_failure_ids{i_problem} = loadFailureIdentifier(load_error);
                continue;
            end
            if check_selection
                selection_mismatches{i_problem} = selectionMismatch(problem, explicit_selection);
            end
            [result, projection_failures{i_problem}] = solveOneProblem(solvers, problem, feature, problem_name, len_problem_names, profile_options_log, is_plot, path_hist_plots, capture_presentation, experiment_plan);
            tmp_results{i_problem} = result;
        end
    end

    % Only the controller collects reporting metadata. The handle is never
    % referenced by the parfor body or included in numerical worker options.
    for i_problem = 1:numel(tmp_results)
        if ~isempty(fieldnames(tmp_results{i_problem}))
            tmp_results{i_problem}.feature_pipeline = pipeline;
        end
    end
    if ~isempty(eval_report)
        for i_problem = 1:numel(tmp_results)
            if isempty(fieldnames(tmp_results{i_problem}))
                eval_report.loadFailed(plib, problem_names{i_problem}, role, load_failure_ids{i_problem});
            else
                eval_report.addProblem(tmp_results{i_problem}, plib, role);
            end
        end
    end
    % One warning for the problems outside the selection of the call. `silent` does not suppress it:
    % the results hold problems that the options of the call excluded.
    outside = find(~cellfun(@isempty, selection_mismatches) & ~cellfun(@(x) isempty(fieldnames(x)), tmp_results));
    if ~isempty(outside)
        listed = arrayfun(@(i) sprintf('%s (%s)', problem_names{i}, selection_mismatches{i}), outside(1:min(5, numel(outside))), 'UniformOutput', false);
        shown = strjoin(listed, '; ');
        if numel(outside) > 5
            shown = sprintf('%s; and %d more', shown, numel(outside) - 5);
        end
        printOptiProfilerMessage('WARNING', sprintf(['%d of the %d problems that the problem library "%s" selected do not satisfy the selection options of this call: %s. ', ...
            'The selector of a problem library has to apply the options ptype, mindim, maxdim, minb, maxb, minlcon, maxlcon, minnlcon, maxnlcon, mincon and maxcon ', ...
            'that it receives; OptiProfiler solves the problems that the selector returns, so these are in the results.'], numel(outside), numel(problem_names), plib, shown));
    end
    % One warning for the initial points that could not be projected (option project_x0). `silent`
    % does not suppress it: the solvers did not start where the call asked them to start.
    unprojected = find(~cellfun(@isempty, projection_failures));
    if ~isempty(unprojected)
        listed = strjoin(problem_names(unprojected(1:min(5, numel(unprojected)))), ', ');
        if numel(unprojected) > 5
            listed = sprintf('%s and %d more', listed, numel(unprojected) - 5);
        end
        printOptiProfilerMessage('WARNING', sprintf(['The initial points of %d of the %d problems of "%s" could not be projected onto the feasible region ', ...
            '(option project_x0): %s. The solvers started from the initial points of these problems. The reason for %s: %s'], ...
            numel(unprojected), numel(problem_names), plib, listed, problem_names{unprojected(1)}, projection_failures{unprojected(1)}));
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
        n_runs = experiment_plan.n_runs;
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
        reference_records = cell(n_problems, n_runs);
        reference_fallback_reasons = cell(n_problems, n_runs);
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
            reference_records(i_problem, :) = result.reference_records(:)';
            reference_fallback_reasons(i_problem, :) = result.reference_fallback_reasons(:)';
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
        if strcmp(role, 'primary')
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
    results.feature_pipeline = pipeline;
    if isfield(feature_context, 'full_feature_stamp'), results.full_feature_stamp = feature_context.full_feature_stamp; end
    results.execution_metadata = optiprofiler_internal.retainedExecutionMetadata(tmp_results);
    results.fun_histories = fun_histories;
    results.maxcv_histories = maxcv_histories;
    results.fun_outs = fun_outs;
    results.maxcv_outs = maxcv_outs;
    results.fun_inits = fun_inits;
    results.maxcv_inits = maxcv_inits;
    results.reference_records = reference_records;
    results.reference_fallback_reasons = reference_fallback_reasons;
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

function identifier = loadFailureIdentifier(load_error)
    identifier = load_error.identifier;
    if isempty(identifier), identifier = 'unidentified_load_error'; end
end

function text = selectionMismatch(problem, selection)
%SELECTIONMISMATCH What a loaded problem does not satisfy of the selection options of the call, as
%   a short text (empty when it satisfies them all). Only the properties that the given options
%   concern are read from the problem.
    text = '';
    reasons = {};
    sizes = {ProblemOptionKey.MINDIM.value, ProblemOptionKey.MAXDIM.value, 'dimension', 'n'; ...
        ProblemOptionKey.MINB.value, ProblemOptionKey.MAXB.value, 'number of bound constraints', 'mb'; ...
        ProblemOptionKey.MINLCON.value, ProblemOptionKey.MAXLCON.value, 'number of linear constraints', 'mlcon'; ...
        ProblemOptionKey.MINNLCON.value, ProblemOptionKey.MAXNLCON.value, 'number of nonlinear constraints', 'mnlcon'; ...
        ProblemOptionKey.MINCON.value, ProblemOptionKey.MAXCON.value, 'number of constraints', 'mcon'};
    try
        if isfield(selection, 'ptype') && ~ismember(problem.ptype, selection.ptype)
            reasons{end + 1} = sprintf('type ''%s'' is not in ptype = ''%s''', problem.ptype, selection.ptype);
        end
        for i_size = 1:size(sizes, 1)
            lower_key = sizes{i_size, 1};
            upper_key = sizes{i_size, 2};
            if ~isfield(selection, lower_key) && ~isfield(selection, upper_key)
                continue;
            end
            value = problem.(sizes{i_size, 4});
            if isfield(selection, lower_key) && value < selection.(lower_key)
                reasons{end + 1} = sprintf('%s %d < %s = %g', sizes{i_size, 3}, value, lower_key, selection.(lower_key)); %#ok<AGROW>
            end
            if isfield(selection, upper_key) && value > selection.(upper_key)
                reasons{end + 1} = sprintf('%s %d > %s = %g', sizes{i_size, 3}, value, upper_key, selection.(upper_key)); %#ok<AGROW>
            end
        end
    catch
        % A problem whose properties cannot be read is the business of the run, not of this check.
        return;
    end
    text = strjoin(reasons, ', ');
end
