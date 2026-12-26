function [results_plibs, profile_options, problem_options] = loadResults(problem_options, profile_options)
%LOADRESULTS loads the results by the given options.
%   The returned `problem_options` is the input with every problem-selection
%   field the user did not supply backfilled from the saved (and, when explicit
%   filters were given, already intersected) metadata of the selected problem
%   libraries, so that the new experiment stamp describes the loaded subset.

    results_plibs = {};
    if ~isfield(profile_options, ProfileOptionKey.LOAD.value) || isempty(profile_options.(ProfileOptionKey.LOAD.value))
        return;
    end

    % Check whether it is 'latest' or a string (or char) in the format of 'yyyyMMdd_HHmmss'.
    time_stamp_pattern = '^\d{4}(\d{2})(\d{2})_(\d{2})(\d{2})(\d{2})$';
    if ~strcmp(profile_options.(ProfileOptionKey.LOAD.value), 'latest') && isempty(regexp(profile_options.(ProfileOptionKey.LOAD.value), time_stamp_pattern, 'once'))
        error("MATLAB:checkValidityProfileOptions:loadNotValid", "The option `load` should be either 'latest' or a time stamp in the format of 'yyyyMMdd_HHmmss'.");
    end

    % Set the path to search for the data to load.
    if isfield(profile_options, ProfileOptionKey.BENCHMARK_ID.value)
        search_path = fullfile(pwd, profile_options.(ProfileOptionKey.BENCHMARK_ID.value));
    else
        search_path = pwd;
        profile_options.(ProfileOptionKey.BENCHMARK_ID.value) = '.';
    end

    % Find the path of the data to load.
    time_stamp_files = struct('name', {}, 'folder', {}, 'date', {}, 'bytes', {}, 'isdir', {}, 'datenum', {});
    if strcmp(profile_options.(ProfileOptionKey.LOAD.value), 'latest')
        % Try to find all the txt files named by time_stamp in the search_path directory and find the latest one.
        % Note that we limit the search to 5 levels of subdirectories.
        time_stamp_files = search_in_dir(search_path, 'time_stamp_*.txt', 5, 0, time_stamp_files);
        if isempty(time_stamp_files)
            error("MATLAB:loadResults:NoTimeStamps", "Failed to load data since no time_stamp files are found in the directory '%s'. Note that the search is limited to 5 levels of subdirectories.", search_path);
        end
        time_stamps = arrayfun(@(f) datetime(f.name(12:end-4), 'InputFormat', 'yyyyMMdd_HHmmss'), time_stamp_files);
        [~, indexes] = sort(time_stamps, 'descend');
        % Get the latest time_stamp file. If there are multiple files with the same time_stamp, we take the first one.
        latest_idx = indexes(1);
        latest_time_stamp_file = time_stamp_files(latest_idx);
        path_data = latest_time_stamp_file.folder;
        time_stamp = time_stamps(latest_idx);
    else
        % Same as above, but we only search for the specific time_stamp file.
        pattern = ['time_stamp_', profile_options.(ProfileOptionKey.LOAD.value), '.txt'];
        time_stamp_file = search_in_dir(search_path, pattern, 5, 0, time_stamp_files);
        if isempty(time_stamp_file)
            error("MATLAB:loadResults:NoTimeStamps", "Failed to load data since no time_stamp named '%s' is found in the directory '%s'. Note that the search is limited to 5 levels of subdirectories.", ['time_stamp_', profile_options.(ProfileOptionKey.LOAD.value), '.txt'], search_path);
        end
        path_data = time_stamp_file.folder;
        time_stamp = profile_options.(ProfileOptionKey.LOAD.value);
    end
    path_experiment = fileparts(path_data);

    % Load data from the 'data_for_loading.mat' file in the path_data directory.
    warning_state = warning;
    warning_cleanup = onCleanup(@() warning(warning_state));
    warning('off');
    % Progress information follows `silent`, as in a benchmark run; warnings do not.
    silent = isfield(profile_options, ProfileOptionKey.SILENT.value) && profile_options.(ProfileOptionKey.SILENT.value);
    if ~silent
        printOptiProfilerMessage('INFO', sprintf("Loading data from the directory '%s'...", path_data));
    end
    load(fullfile(path_data, 'data_for_loading.mat'), 'results_plibs');
    clear warning_cleanup;
    if ~exist('results_plibs', 'var')
        error("MATLAB:loadResults:NoResultsPlibsDataMatFile", "Failed to load the variable 'results_plibs' from the 'data_for_loading.mat' file in the directory '%s'.", path_data);
    end

    % The history plot of a problem is drawn from its padded length, ceil(max_eval_factor * dimension),
    % with the factor of the saved run. An experiment saved before the factor was recorded gives it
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
            error("MATLAB:loadResults:plibNotValid", "When you use the option `load`, the option `plibs` should be a cell array of strings or chars, and each string or char should be one of the problem libraries in the loaded data ('%s').", strjoin(valid_plib_names, "', '"));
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
    if isfield(profile_options, ProfileOptionKey.MERIT_FUN.value)
        merit_fun = profile_options.(ProfileOptionKey.MERIT_FUN.value);
        for i_plib = 1:size(results_plibs, 2)
            results_plib = results_plibs{i_plib};
            results_plib = recompute_merits(results_plib, merit_fun);
            if isfield(results_plib, 'results_plib_plain')
                results_plib.results_plib_plain = recompute_merits(results_plib.results_plib_plain, merit_fun);
            end
            results_plibs{i_plib} = results_plib;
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

    % Backfill the unspecified problem-selection options from the saved metadata
    % so that the new stamp describes the loaded subset instead of defaults.
    problem_options = backfill_problem_options(problem_options, results_plibs);

    % Print the information about the loaded experiment.
    if ~silent
        printOptiProfilerMessage('INFO', 'Loaded experiment successfully.');
        fprintf('\n');
        printOptiProfilerMessage('INFO', 'Information about the loaded experiment:');
        printOptiProfilerMessage('INFO', sprintf('- Time stamp: %s', time_stamp));
        printOptiProfilerMessage('INFO', sprintf('- Path: %s', path_experiment));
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
    results_plib.merit_histories = results_plib.merit_histories(:, solvers_to_load, :, :);
    results_plib.merit_outs = results_plib.merit_outs(:, solvers_to_load, :);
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
        % Only load the problems whose names are in the 'problem_names' field.
        for i = 1:numel(results_plib.problem_names)
            if ~ismember(results_plib.problem_names{i}, problem_options.(ProblemOptionKey.PROBLEM_NAMES.value))
                p_to_load(i) = false;
            end
        end
    end
    if isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
        % Judge whether the problems in the loaded data are in the exclude list.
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
    results_plib.fun_histories = results_plib.fun_histories(p_to_load, :, :, :);
    results_plib.maxcv_histories = results_plib.maxcv_histories(p_to_load, :, :, :);
    results_plib.fun_outs = results_plib.fun_outs(p_to_load, :, :);
    results_plib.maxcv_outs = results_plib.maxcv_outs(p_to_load, :, :);
    results_plib.fun_inits = results_plib.fun_inits(p_to_load, :);
    results_plib.maxcv_inits = results_plib.maxcv_inits(p_to_load, :);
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
    results_plib.merit_histories = results_plib.merit_histories(p_to_load, :, :, :);
    results_plib.merit_outs = results_plib.merit_outs(p_to_load, :, :);
    results_plib.merit_inits = results_plib.merit_inits(p_to_load, :);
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
