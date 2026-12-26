function [results_plibs, profile_options, problem_options] = loadResults(problem_options, profile_options, eval_report)
%LOADRESULTS loads the results by the given options.
%   The returned `problem_options` is the input with every problem-selection
%   field the user did not supply backfilled from the saved (and, when explicit
%   filters were given, already intersected) metadata of the selected problem
%   libraries, so that the new experiment stamp describes the loaded subset.

    results_plibs = {};
    if nargin < 3, eval_report = []; end
    if ~isfield(profile_options, ProfileOptionKey.LOAD.value) || isempty(profile_options.(ProfileOptionKey.LOAD.value))
        return;
    end
    % Progress information follows `silent`, as in a benchmark run.
    silent = isfield(profile_options, ProfileOptionKey.SILENT.value) && profile_options.(ProfileOptionKey.SILENT.value);

    load_value = char(profile_options.(ProfileOptionKey.LOAD.value));
    if ~strcmp(load_value, 'latest') && any(isnan(parseExperimentTimeStamp(load_value)))
        error("MATLAB:checkValidityProfileOptions:loadNotValid", "The option `load` should be 'latest' or a time stamp in the format 'yyyyMMdd_HHmmss', optionally followed by a suffix such as '_001'.");
    end

    % savepath controls new output, not the archive being loaded. Preserve
    % cwd/benchmark_id as the source so reanalysis can use another output root.
    if isfield(profile_options, ProfileOptionKey.BENCHMARK_ID.value)
        search_path = fullfile(pwd, profile_options.(ProfileOptionKey.BENCHMARK_ID.value));
    else
        search_path = pwd;
        profile_options.(ProfileOptionKey.BENCHMARK_ID.value) = '.';
    end

    % New markers follow successful saves. Ignore incomplete legacy entries
    % without data, and malformed marker names, rather than selecting them.
    time_stamp_files = struct('name', {}, 'folder', {}, 'date', {}, 'bytes', {}, 'isdir', {}, 'datenum', {});
    if strcmp(load_value, 'latest')
        pattern = 'time_stamp_*.txt';
    else
        pattern = ['time_stamp_', load_value, '.txt'];
    end
    time_stamp_files = search_in_dir(search_path, pattern, 5, 0, time_stamp_files);
    keys = NaN(numel(time_stamp_files), 2);
    for i_file = 1:numel(time_stamp_files)
        entry = time_stamp_files(i_file);
        if isfile(fullfile(entry.folder, 'data_for_loading.mat'))
            keys(i_file, :) = parseExperimentTimeStamp(entry.name(12:end-4));
        end
    end
    valid = all(isfinite(keys), 2);
    time_stamp_files = time_stamp_files(valid);
    keys = keys(valid, :);
    % An experiment that is also reached through a symbolic link is one experiment: its real folder is
    % the key, and the path without a link is preferred.
    folders = {time_stamp_files.folder};
    real_folders = cellfun(@realFolder, folders, 'UniformOutput', false);
    [~, direct_first] = sort(~strcmp(real_folders, folders));
    markers = fullfile(real_folders, {time_stamp_files.name});
    [~, first] = unique(markers(direct_first), 'stable');
    kept = sort(direct_first(first));
    time_stamp_files = time_stamp_files(kept);
    keys = keys(kept, :);
    if isempty(time_stamp_files)
        error("MATLAB:loadResults:NoTimeStamps", "No saved experiment matching '%s' was found in '%s'. The search is limited to 5 levels of subdirectories. The search location is the current working directory joined with benchmark_id; savepath only sets where new results are written.", load_value, search_path);
    end
    if ~strcmp(load_value, 'latest') && numel(time_stamp_files) > 1
        error('OptiProfiler:AmbiguousTimeStamp', 'Time stamp ''%s'' matches multiple saved experiments. Change to the intended experiment directory and use benchmark_id=''.'' to disambiguate.', load_value);
    end
    % Sort folder paths first to make ties independent of traversal order.
    [~, path_order] = sort(string({time_stamp_files.folder}), 'descend');
    time_stamp_files = time_stamp_files(path_order);
    [~, order] = sortrows(keys(path_order, :), [-1, -2]);
    selected = time_stamp_files(order(1));
    path_data = selected.folder;
    time_stamp = selected.name(12:end-4);
    path_experiment = fileparts(path_data);
    if ~isempty(eval_report), eval_report.setSource(fullfile(path_data, 'data_for_loading.mat')); end

    % Load data from the 'data_for_loading.mat' file in the path_data directory.
    % Loading can throw (for example a damaged MAT file). Restore the caller's
    % individual warning settings on both success and failure, not all-on.
    warning_state = warning;
    warning_cleanup = onCleanup(@() warning(warning_state));
    warning('off');
    if ~silent
        printOptiProfilerMessage('INFO', sprintf("Loading data from the directory '%s'...", pathForLog(path_data)));
    end
    load(fullfile(path_data, 'data_for_loading.mat'), 'results_plibs');
    clear warning_cleanup;
    if ~exist('results_plibs', 'var')
        error("MATLAB:loadResults:NoResultsPlibsDataMatFile", "Failed to load the variable 'results_plibs' from the 'data_for_loading.mat' file in the directory '%s'.", path_data);
    end

    % The history plot of a problem is drawn from its padded length, ceil(max_eval_factor * dimension),
    % with the factor of the saved run. An archive written before the factor was recorded gives it
    % through the length of its histories, which are padded for the largest problem of the library:
    % exactly if the factor is an integer, and too large by less than 1 / n otherwise. Take it before
    % any problem is filtered out.
    for i_plib = 1:numel(results_plibs)
        if ~isfield(results_plibs{i_plib}, 'max_eval_factor')
            largest = max([double(results_plibs{i_plib}.problem_dims(:)); 0]);
            results_plibs{i_plib}.max_eval_factor = size(results_plibs{i_plib}.fun_histories, 4) / max(largest, 1);
        end
    end

    % Process the 'solvers_to_load' field.
    n_solvers_loaded = size(results_plibs{1}.fun_histories, 2);
    if isfield(profile_options, ProfileOptionKey.SOLVERS_TO_LOAD.value)
        solvers_to_load = profile_options.(ProfileOptionKey.SOLVERS_TO_LOAD.value);
        if any(solvers_to_load > n_solvers_loaded) || (isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value) && numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) ~= numel(solvers_to_load))
            error("MATLAB:loadResults:solvers_to_loadNotValid", "The option `solvers_to_load` should be a vector of different integers selected from 1 to the total number of solvers in the loaded data, and at least two indices should be provided.");
        end
    else
        solvers_to_load = 1:n_solvers_loaded;
    end

    % Assign values to 'profile_options' by the loaded 'results_plibs'.
    if ~isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value)
        profile_options.(ProfileOptionKey.SOLVER_NAMES.value) = results_plibs{1}.solver_names(solvers_to_load);
    end
    if ~isfield(profile_options, ProfileOptionKey.FEATURE_STAMP.value)
        profile_options.(ProfileOptionKey.FEATURE_STAMP.value) = results_plibs{1}.feature_stamp;
    end

    % Select problem libraries to load by the 'plibs' field.
    if isfield(problem_options, ProblemOptionKey.PLIBS.value)
        valid_plib_names = cellfun(@(x) x.plib, results_plibs, 'UniformOutput', false);
        plibs = problem_options.(ProblemOptionKey.PLIBS.value);
        if ~all(cellfun(@ischarstr, plibs)) || ~all(ismember(plibs, valid_plib_names))
            error("MATLAB:loadResults:plibNotValid", "When you use the option `load`, the option `plibs` should be a cell array of strings or chars, or a string array, and each name should be one of the problem libraries in the loaded data ('%s').", strjoin(valid_plib_names, "', '"));
        end
        % Select the problem libraries to load.
        results_plibs = results_plibs(cellfun(@(x) ismember(x.plib, plibs), results_plibs));
        if isempty(results_plibs)
            error("MATLAB:loadResults:NoValidPlibs", "No problem libraries are selected from the loaded data.");
        end
    end

    % Truncate data by the 'solvers_to_load' field.
    for i_plib = 1:size(results_plibs, 2)
        results_plib = results_plibs{i_plib};
        results_plib = truncate_solvers(results_plib, solvers_to_load);
        if isfield(results_plib, 'results_plib_plain')
            results_plib.results_plib_plain = truncate_solvers(results_plib.results_plib_plain, solvers_to_load);
        end
        results_plibs{i_plib} = results_plib;
    end

    % Truncate data by 'problem_options'.
    for i_plib = 1:size(results_plibs, 2)
        results_plib = results_plibs{i_plib};
        results_plib = truncate_problems(results_plib, problem_options);
        if isfield(results_plib, 'results_plib_plain')
            results_plib.results_plib_plain = truncate_problems(results_plib.results_plib_plain, problem_options, results_plib.problem_names);
        end
        results_plibs{i_plib} = results_plib;
    end

    % The new experiment uses the solver names of this call everywhere: in its folder name and
    % figures as before, and also in its report and in the data it saves, so that a later load of
    % it shows the same names. When they differ from the names of the loaded experiment, the record
    % keeps the latter as `source_solver_names`: the names under which the solvers were run, through
    % any number of renaming loads.
    new_names = reshape(cellstr(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)), 1, []);
    for i_plib = 1:numel(results_plibs)
        results_plibs{i_plib} = renameLoadedSolvers(results_plibs{i_plib}, new_names);
        if isfield(results_plibs{i_plib}, 'results_plib_plain') && isstruct(results_plibs{i_plib}.results_plib_plain)
            results_plibs{i_plib}.results_plib_plain = renameLoadedSolvers(results_plibs{i_plib}.results_plib_plain, new_names);
        end
    end

    % Recompute merit values if profile_options.merit_fun is provided.
    if ~isempty(eval_report)
        eval_report.addResults(results_plibs);
        eval_report.completeNumerical();
    end
    % Resolve the effective load-time merit once for every cached quantity:
    % histories, outputs, initial values and the optional plain baseline.
    % - A supplied merit_fun always recomputes them.
    % - Without merit_fun, explicit references are converted with the default
    %   merit when scoring, so cached merits of another (custom) merit must
    %   not be compared with them: recompute everything with the default
    %   merit. Archives saved after a merit failure have no cached merits and
    %   are recomputed the same way.
    % - Otherwise (V1 behaviour) the cached merits and the empirical targets
    %   derived from them are already in one merit space and are reused.
    rescore_reason = '';
    if isfield(profile_options, ProfileOptionKey.MERIT_FUN.value)
        merit_fun = profile_options.(ProfileOptionKey.MERIT_FUN.value);
    else
        merit_fun = [];
        if any(cellfun(@carries_reference_records, results_plibs))
            rescore_reason = 'explicit_references';
        elseif any(cellfun(@lacks_cached_merits, results_plibs))
            rescore_reason = 'missing_cached_merits';
        end
        if ~isempty(rescore_reason)
            merit_fun = @defaultMerit;
        end
    end
    if ~isempty(merit_fun)
        if ~isempty(eval_report), eval_report.setStage('scoring', 'running'); end
        changed = strcmp(rescore_reason, 'missing_cached_merits');
        for i_plib = 1:size(results_plibs, 2)
            results_plib = results_plibs{i_plib};
            cached = cached_merits(results_plib);
            results_plib = recompute_merits(results_plib, merit_fun);
            if isfield(results_plib, 'results_plib_plain')
                results_plib.results_plib_plain = recompute_merits(results_plib.results_plib_plain, merit_fun);
            end
            changed = changed || ~isequaln(cached, cached_merits(results_plib));
            results_plibs{i_plib} = results_plib;
        end
        if ~isempty(rescore_reason) && changed
            % Deliberate, documented rescoring: say so instead of silently
            % reporting scores of a different merit than the archived one.
            if ~silent
                printOptiProfilerMessage('WARNING', sprintf(['The saved merit values were recomputed with the default merit (%s). ' ...
                    'Pass the original merit_fun to reproduce the scores of an experiment run with a custom merit function.'], ...
                    strrep(rescore_reason, '_', ' ')));
            end
            if ~isempty(eval_report)
                eval_report.addDiagnostic('cached_merits_recomputed', 'scoring', struct('reason', rescore_reason, 'merit', 'default'));
            end
        end
    end

    % Count the number of selected problems.
    problem_nums = 0;
    for i_plib = 1:size(results_plibs, 2)
        if ~isempty(results_plibs{i_plib})
            problem_nums = problem_nums + size(results_plibs{i_plib}.fun_histories, 1);
        end
    end

    % Check whether there is any problem to load.
    if problem_nums == 0
        % A warning, also when `silent` is true: the caller gets no scores and no new experiment.
        warning("MATLAB:loadResults:NoProblemSelected", "No problem is selected to load by the given options, so no profile is drawn and no experiment is written. Please check your options and try again.");
        results_plibs = {};
        return;
    end

    if isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value) && ~isempty(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))
        given = unique(reshape(cellstr(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value)), 1, []), 'stable');
        names_left = given;
        if isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
            names_left = setdiff(names_left, cellstr(problem_options.(ProblemOptionKey.EXCLUDELIST.value)), 'stable');
        end
        for i_plib = 1:size(results_plibs, 2)
            if ~isempty(results_plibs{i_plib})
                names_left = setdiff(names_left, results_plibs{i_plib}.problem_names, 'stable');
            end
        end
        if ~isempty(names_left)
            printOptiProfilerMessage('WARNING', unselectedNamesMessage(names_left, numel(given), 'the loaded experiment has for'));
        end
    end

    % Backfill the unspecified problem-selection options from the saved metadata
    % so that the new stamp describes the loaded subset instead of defaults.
    problem_options = backfill_problem_options(problem_options, results_plibs);

    % Print the information about the loaded experiment.
    if ~silent
        printOptiProfilerMessage('INFO', 'Loaded experiment successfully.');
        fprintf('\n');
        printOptiProfilerMessage('INFO', 'Information about the loaded experiment:');
        printOptiProfilerMessage('INFO', sprintf('- Time stamp: %s', time_stamp));
        printOptiProfilerMessage('INFO', sprintf('- Path: %s', pathForLog(path_experiment)));
        printOptiProfilerMessage('INFO', sprintf('- Solvers: %s', strjoin(results_plibs{1}.solver_names, ', ')));
        printOptiProfilerMessage('INFO', sprintf('- Feature stamp: %s', results_plibs{1}.feature_stamp));
        printOptiProfilerMessage('INFO', sprintf('- Number of selected problems: %d', problem_nums));
    end
end

function problem_options = backfill_problem_options(problem_options, results_plibs)
    % Backfill the problem-selection options that the user did not supply from the
    % saved metadata, aggregated over the selected problem libraries: problem types
    % are united, lower bounds take the minimum, and upper bounds take the maximum.
    valid_plibs = results_plibs(~cellfun(@isempty, results_plibs));
    if isempty(valid_plibs)
        return;
    end

    if ~isfield(problem_options, ProblemOptionKey.PTYPE.value)
        chars = '';
        for i_plib = 1:numel(valid_plibs)
            if isfield(valid_plibs{i_plib}, 'ptype')
                chars = [chars, valid_plibs{i_plib}.ptype];
            end
        end
        canonical = 'ubln';
        ptype = canonical(ismember(canonical, chars));
        if ~isempty(ptype)
            problem_options.(ProblemOptionKey.PTYPE.value) = ptype;
        end
    end

    min_keys = {ProblemOptionKey.MINDIM.value, ProblemOptionKey.MINB.value, ProblemOptionKey.MINLCON.value, ProblemOptionKey.MINNLCON.value, ProblemOptionKey.MINCON.value};
    max_keys = {ProblemOptionKey.MAXDIM.value, ProblemOptionKey.MAXB.value, ProblemOptionKey.MAXLCON.value, ProblemOptionKey.MAXNLCON.value, ProblemOptionKey.MAXCON.value};
    for i_key = 1:numel(min_keys)
        problem_options = backfill_numeric_option(problem_options, valid_plibs, min_keys{i_key}, @min);
        problem_options = backfill_numeric_option(problem_options, valid_plibs, max_keys{i_key}, @max);
    end

    if ~isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value)
        names = {};
        for i_plib = 1:numel(valid_plibs)
            if isfield(valid_plibs{i_plib}, 'problem_names_options')
                names = [names, cellstr(valid_plibs{i_plib}.problem_names_options)];
            end
        end
        if ~isempty(names)
            problem_options.(ProblemOptionKey.PROBLEM_NAMES.value) = unique(names, 'stable');
        end
    end

    if ~isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
        excludelist = {};
        for i_plib = 1:numel(valid_plibs)
            if isfield(valid_plibs{i_plib}, 'excludelist')
                excludelist = [excludelist, cellstr(valid_plibs{i_plib}.excludelist)];
            end
        end
        if ~isempty(excludelist)
            problem_options.(ProblemOptionKey.EXCLUDELIST.value) = unique(excludelist, 'stable');
        end
    end
end

function problem_options = backfill_numeric_option(problem_options, valid_plibs, key, aggregate)
    % Backfill one numeric problem-selection option by aggregating the saved values.
    if isfield(problem_options, key)
        return;
    end
    values = [];
    for i_plib = 1:numel(valid_plibs)
        if isfield(valid_plibs{i_plib}, key)
            values(end + 1) = valid_plibs{i_plib}.(key); %#ok<AGROW>
        end
    end
    if ~isempty(values)
        problem_options.(key) = aggregate(values);
    end
end

function folder = realFolder(folder)
    % The folder without symbolic links. Without Java, the folder as it is given.

    % The first use of Java in a session makes MATLAB turn off one of its own warnings.
    warning_state = warning;
    restore_warnings = onCleanup(@() warning(warning_state)); %#ok<NASGU>
    try
        folder = char(java.io.File(folder).getCanonicalPath());
    catch
    end
end

function files = search_in_dir(current_path, pattern, max_depth, current_depth, files)
    % Recursive function to search for files with a specified pattern within a limited directory depth.

    % Check if the current depth exceeds the maximum depth
    if current_depth > max_depth
        return; % Stop searching deeper
    end

    % Get files in the current directory matching the pattern
    file_list = dir(fullfile(current_path, pattern));
    for i = 1:length(file_list)
        if ~file_list(i).isdir
            % Append the file information to the result list
            files = [files; file_list(i)];
        end
    end

    % Get all subdirectories in the current directory
    sub_dirs = dir(current_path);
    for i = 1:length(sub_dirs)
        % Skip '.' and '..' directories
        if sub_dirs(i).isdir && ~strcmp(sub_dirs(i).name, '.') && ~strcmp(sub_dirs(i).name, '..')
            % Recursively search in the subdirectory
            files = search_in_dir(fullfile(current_path, sub_dirs(i).name), pattern, max_depth, current_depth + 1, files);
        end
    end
end

function results_plib = truncate_solvers(results_plib, solvers_to_load)
    % Truncate the loaded data by the 'solvers_to_load' field.
    original_count = numel(results_plib.solver_names);
    if ~isfield(results_plib, 'retained_solver_indices')
        results_plib.retained_solver_indices = 1:original_count;
    end
    results_plib.retained_solver_indices = results_plib.retained_solver_indices(solvers_to_load);
    if isfield(results_plib, 'execution_metadata') && iscell(results_plib.execution_metadata)
        for p = 1:numel(results_plib.execution_metadata)
            record = results_plib.execution_metadata{p};
            if ~isstruct(record) || ~isscalar(record), continue; end
            if isfield(record, 'real_n_runs') && numel(record.real_n_runs) == original_count
                record.real_n_runs = record.real_n_runs(solvers_to_load);
            end
            if isfield(record, 'runtime_receipts') && size(record.runtime_receipts, 1) == original_count
                record.runtime_receipts = record.runtime_receipts(solvers_to_load, :);
            end
            results_plib.execution_metadata{p} = record;
        end
    end
    results_plib.solver_names = results_plib.solver_names(solvers_to_load);
    % The names under which the solvers were run, kept by a load that renamed them.
    if isfield(results_plib, 'source_solver_names')
        results_plib.source_solver_names = results_plib.source_solver_names(solvers_to_load);
    end
    results_plib.fun_histories = results_plib.fun_histories(:, solvers_to_load, :, :);
    results_plib.maxcv_histories = results_plib.maxcv_histories(:, solvers_to_load, :, :);
    results_plib.fun_outs = results_plib.fun_outs(:, solvers_to_load, :);
    results_plib.maxcv_outs = results_plib.maxcv_outs(:, solvers_to_load, :);
    results_plib.n_evals = results_plib.n_evals(:, solvers_to_load, :);
    results_plib.computation_times = results_plib.computation_times(:, solvers_to_load, :);
    results_plib.solvers_successes = results_plib.solvers_successes(:, solvers_to_load, :);
    % Cached merits are absent when a merit callback failed after solving;
    % loadResults then recomputes them from the raw values.
    if isfield(results_plib, 'merit_histories')
        results_plib.merit_histories = results_plib.merit_histories(:, solvers_to_load, :, :);
    end
    if isfield(results_plib, 'merit_outs')
        results_plib.merit_outs = results_plib.merit_outs(:, solvers_to_load, :);
    end
    % Optional per-(problem, solver, run) diagnostic flags introduced
    % together with the §6 report sections; absent in legacy saved data.
    if isfield(results_plib, 'solver_abnormal_terminations')
        results_plib.solver_abnormal_terminations = results_plib.solver_abnormal_terminations(:, solvers_to_load, :);
    end
    if isfield(results_plib, 'solver_output_fallbacks')
        results_plib.solver_output_fallbacks = results_plib.solver_output_fallbacks(:, solvers_to_load, :);
    end
    if isfield(results_plib, 'solver_evaluation_limit_stops')
        results_plib.solver_evaluation_limit_stops = results_plib.solver_evaluation_limit_stops(:, solvers_to_load, :);
    end
end

function results_plib = truncate_problems(results_plib, problem_options, kept_names)
    % Truncate the loaded data by the 'problem_options' field. The results of the plain feature keep the
    % problems KEPT_NAMES, those that the experiment keeps. They cannot be filtered by themselves: a
    % feature can change the type of a problem and the numbers of its constraints (a rotation turns bounds
    % into linear constraints), and a filter would then drop the baseline of problems that stay.
    p_to_load = true(size(results_plib.problem_names));

    if isfield(problem_options, ProblemOptionKey.PTYPE.value)
        % Judge whether the type of the problems in the loaded data satisfies the options.
        results_plib.ptype = intersect(results_plib.ptype, problem_options.(ProblemOptionKey.PTYPE.value));
        for i = 1:numel(results_plib.problem_types)
            if ~ismember(results_plib.problem_types{i}, problem_options.(ProblemOptionKey.PTYPE.value))
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MINDIM.value)
        % Judge whether the dimension of the problems in the loaded data satisfies the options.
        results_plib.mindim = max(results_plib.mindim, problem_options.(ProblemOptionKey.MINDIM.value));
        for i = 1:numel(results_plib.problem_dims)
            if results_plib.problem_dims(i) < problem_options.(ProblemOptionKey.MINDIM.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MAXDIM.value)
        % Judge whether the dimension of the problems in the loaded data satisfies the options.
        results_plib.maxdim = min(results_plib.maxdim, problem_options.(ProblemOptionKey.MAXDIM.value));
        for i = 1:numel(results_plib.problem_dims)
            if results_plib.problem_dims(i) > problem_options.(ProblemOptionKey.MAXDIM.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MINB.value)
        % Judge whether the number of bound constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.minb = max(results_plib.minb, problem_options.(ProblemOptionKey.MINB.value));
        for i = 1:numel(results_plib.problem_mbs)
            if results_plib.problem_mbs(i) < problem_options.(ProblemOptionKey.MINB.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MAXB.value)
        % Judge whether the number of bound constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.maxb = min(results_plib.maxb, problem_options.(ProblemOptionKey.MAXB.value));
        for i = 1:numel(results_plib.problem_mbs)
            if results_plib.problem_mbs(i) > problem_options.(ProblemOptionKey.MAXB.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MINLCON.value)
        % Judge whether the number of linear constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.minlcon = max(results_plib.minlcon, problem_options.(ProblemOptionKey.MINLCON.value));
        for i = 1:numel(results_plib.problem_mlcons)
            if results_plib.problem_mlcons(i) < problem_options.(ProblemOptionKey.MINLCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MAXLCON.value)
        % Judge whether the number of linear constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.maxlcon = min(results_plib.maxlcon, problem_options.(ProblemOptionKey.MAXLCON.value));
        for i = 1:numel(results_plib.problem_mlcons)
            if results_plib.problem_mlcons(i) > problem_options.(ProblemOptionKey.MAXLCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MINNLCON.value)
        % Judge whether the number of nonlinear constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.minnlcon = max(results_plib.minnlcon, problem_options.(ProblemOptionKey.MINNLCON.value));
        for i = 1:numel(results_plib.problem_mnlcons)
            if results_plib.problem_mnlcons(i) < problem_options.(ProblemOptionKey.MINNLCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MAXNLCON.value)
        % Judge whether the number of nonlinear constraints of the problems in the loaded data
        % satisfies the options.
        results_plib.maxnlcon = min(results_plib.maxnlcon, problem_options.(ProblemOptionKey.MAXNLCON.value));
        for i = 1:numel(results_plib.problem_mnlcons)
            if results_plib.problem_mnlcons(i) > problem_options.(ProblemOptionKey.MAXNLCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MINCON.value)
        % Judge whether the number of constraints of the problems in the loaded data satisfies
        % the options.
        results_plib.mincon = max(results_plib.mincon, problem_options.(ProblemOptionKey.MINCON.value));
        for i = 1:numel(results_plib.problem_mcons)
            if results_plib.problem_mcons(i) < problem_options.(ProblemOptionKey.MINCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.MAXCON.value)
        % Judge whether the number of constraints of the problems in the loaded data satisfies
        % the options.
        results_plib.maxcon = min(results_plib.maxcon, problem_options.(ProblemOptionKey.MAXCON.value));
        for i = 1:numel(results_plib.problem_mcons)
            if results_plib.problem_mcons(i) > problem_options.(ProblemOptionKey.MAXCON.value)
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value)
        % Only load the problems whose names are in the 'problem_names' field. As for the options
        % above, the record (and with it the report of the new experiment) describes the selection
        % of the load.
        results_plib.problem_names_options = reshape(cellstr(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value)), 1, []);
        for i = 1:numel(results_plib.problem_names)
            if ~ismember(results_plib.problem_names{i}, problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
        % Judge whether the problems in the loaded data are in the exclude list.
        excluded = {};
        if isfield(results_plib, 'excludelist') && ~isempty(results_plib.excludelist)
            excluded = reshape(cellstr(results_plib.excludelist), 1, []);
        end
        results_plib.excludelist = unique([excluded, reshape(cellstr(problem_options.(ProblemOptionKey.EXCLUDELIST.value)), 1, [])], 'stable');
        for i = 1:numel(results_plib.problem_names)
            if ismember(results_plib.problem_names{i}, problem_options.(ProblemOptionKey.EXCLUDELIST.value))
                p_to_load(i) = false;
            end
        end
    end

    if nargin > 2
        p_to_load = ismember(results_plib.problem_names, kept_names);
    end

    % Truncate the loaded data.
    if ~isfield(results_plib, 'retained_problem_indices')
        results_plib.retained_problem_indices = 1:numel(p_to_load);
    end
    results_plib.retained_problem_indices = results_plib.retained_problem_indices(p_to_load);
    if isfield(results_plib, 'execution_metadata') && iscell(results_plib.execution_metadata) ...
            && numel(results_plib.execution_metadata) == numel(p_to_load)
        results_plib.execution_metadata = results_plib.execution_metadata(p_to_load);
    end
    results_plib.fun_histories = results_plib.fun_histories(p_to_load, :, :, :);
    results_plib.maxcv_histories = results_plib.maxcv_histories(p_to_load, :, :, :);
    results_plib.fun_outs = results_plib.fun_outs(p_to_load, :, :);
    results_plib.maxcv_outs = results_plib.maxcv_outs(p_to_load, :, :);
    results_plib.fun_inits = results_plib.fun_inits(p_to_load, :);
    results_plib.maxcv_inits = results_plib.maxcv_inits(p_to_load, :);
    if isfield(results_plib, 'reference_records')
        results_plib.reference_records = results_plib.reference_records(p_to_load, :);
        % Normalize only the in-memory view. The original archive stays byte
        % identical, while current reports consistently expose the two kinds.
        for r = 1:numel(results_plib.reference_records)
            results_plib.reference_records{r} = normalizeProblemReference(results_plib.reference_records{r});
        end
    end
    if isfield(results_plib, 'reference_fallback_reasons')
        results_plib.reference_fallback_reasons = results_plib.reference_fallback_reasons(p_to_load, :);
    end
    results_plib.n_evals = results_plib.n_evals(p_to_load, :, :);
    results_plib.problem_names = results_plib.problem_names(p_to_load);
    results_plib.problem_types = results_plib.problem_types(p_to_load);
    results_plib.problem_dims = results_plib.problem_dims(p_to_load);
    results_plib.problem_mbs = results_plib.problem_mbs(p_to_load);
    results_plib.problem_mlcons = results_plib.problem_mlcons(p_to_load);
    results_plib.problem_mnlcons = results_plib.problem_mnlcons(p_to_load);
    results_plib.problem_mcons = results_plib.problem_mcons(p_to_load);
    results_plib.computation_times = results_plib.computation_times(p_to_load, :, :);
    results_plib.solvers_successes = results_plib.solvers_successes(p_to_load, :, :);
    % Cached merits are optional (see truncate_solvers).
    if isfield(results_plib, 'merit_histories')
        results_plib.merit_histories = results_plib.merit_histories(p_to_load, :, :, :);
    end
    if isfield(results_plib, 'merit_outs')
        results_plib.merit_outs = results_plib.merit_outs(p_to_load, :, :);
    end
    if isfield(results_plib, 'merit_inits')
        results_plib.merit_inits = results_plib.merit_inits(p_to_load, :);
    end
    if isfield(results_plib, 'solver_abnormal_terminations')
        results_plib.solver_abnormal_terminations = results_plib.solver_abnormal_terminations(p_to_load, :, :);
    end
    if isfield(results_plib, 'solver_output_fallbacks')
        results_plib.solver_output_fallbacks = results_plib.solver_output_fallbacks(p_to_load, :, :);
    end
    if isfield(results_plib, 'solver_evaluation_limit_stops')
        results_plib.solver_evaluation_limit_stops = results_plib.solver_evaluation_limit_stops(p_to_load, :, :);
    end
end

function tf = carries_reference_records(results_plib)
    % Whether a library record contains at least one explicit reference fact.
    tf = isstruct(results_plib) && isfield(results_plib, 'reference_records') && ...
        iscell(results_plib.reference_records) && ~all(cellfun(@isempty, results_plib.reference_records(:)));
end

function tf = lacks_cached_merits(results_plib)
    % Whether a library record (or its plain baseline) was saved without merits.
    tf = false;
    if ~isstruct(results_plib) || isempty(fieldnames(results_plib))
        return
    end
    keys = {'merit_histories', 'merit_outs', 'merit_inits'};
    tf = ~all(isfield(results_plib, keys));
    if isfield(results_plib, 'results_plib_plain') && isstruct(results_plib.results_plib_plain) && ...
            ~isempty(fieldnames(results_plib.results_plib_plain))
        tf = tf || ~all(isfield(results_plib.results_plib_plain, keys));
    end
end

function merits = cached_merits(results_plib)
    % The cached merit arrays of a library record and of its plain baseline.
    keys = {'merit_histories', 'merit_outs', 'merit_inits'};
    records = {results_plib};
    if isfield(results_plib, 'results_plib_plain') && isstruct(results_plib.results_plib_plain)
        records{end+1} = results_plib.results_plib_plain;
    end
    merits = {};
    for i_record = 1:numel(records)
        for i_key = 1:numel(keys)
            if isfield(records{i_record}, keys{i_key})
                merits{end+1} = records{i_record}.(keys{i_key}); %#ok<AGROW>
            else
                merits{end+1} = 'missing'; %#ok<AGROW>
            end
        end
    end
end

function results_plib = recompute_merits(results_plib, merit_fun)
    % Recompute the merit values for the loaded data if the 'merit_fun' is provided.
    
    try
        results_plib.merit_histories = meritFunCompute(merit_fun, results_plib.fun_histories, results_plib.maxcv_histories, results_plib.maxcv_inits, 'multiple');
        results_plib.merit_outs = meritFunCompute(merit_fun, results_plib.fun_outs, results_plib.maxcv_outs, results_plib.maxcv_inits, 'multiple');
        results_plib.merit_inits = meritFunCompute(merit_fun, results_plib.fun_inits, results_plib.maxcv_inits, results_plib.maxcv_inits);
    catch
        error("MATLAB:loadResults:meritFunError", "The merit function provided in the options is not valid. Please check the function and try again.");
    end
end
