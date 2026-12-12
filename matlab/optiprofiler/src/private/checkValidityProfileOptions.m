function profile_options = checkValidityProfileOptions(solvers, profile_options)
%CHECKVALIDITYPROFILEOPTIONS Check the validity of the options in profile_options
    if isfield(profile_options,ProfileOptionKey.PLOT_OPTIONS.value)
        profile_options.(ProfileOptionKey.PLOT_OPTIONS.value) = validatePlotOptions( ...
            profile_options.(ProfileOptionKey.PLOT_OPTIONS.value));
    end

    % Repetitions belong to the experiment, not to Feature. Validate before the
    % savepath check can create a directory; []/NaN/Inf are explicit errors.
    if isfield(profile_options, ProfileOptionKey.N_RUNS.value)
        if ~isintegerscalar(profile_options.(ProfileOptionKey.N_RUNS.value)) || profile_options.(ProfileOptionKey.N_RUNS.value) <= 0
            error('MATLAB:checkValidityProfileOptions:n_runsNotValid', 'The option `n_runs` must be a positive integer.');
        end
        profile_options.(ProfileOptionKey.N_RUNS.value) = double(profile_options.(ProfileOptionKey.N_RUNS.value));
    end

    % Judge whether profile_options.n_jobs is a integer greater than or equal to 1. If it is smaller than 1, set it to 1 and print a message.
    if isfield(profile_options, ProfileOptionKey.N_JOBS.value)
        if ~isintegerscalar(profile_options.(ProfileOptionKey.N_JOBS.value))
            error("MATLAB:checkValidityProfileOptions:n_jobsNotValid", "The option `n_jobs` should be a integer.");
        elseif profile_options.(ProfileOptionKey.N_JOBS.value) < 1
            profile_options.(ProfileOptionKey.N_JOBS.value) = 1;
            printOptiProfilerMessage('WARNING', 'The option `n_jobs` is set to 1 because it cannot be smaller than 1.');
        end
        profile_options.(ProfileOptionKey.N_JOBS.value) = double(profile_options.(ProfileOptionKey.N_JOBS.value));
    end


    % Judge whether profile_options.seed is a nonnegative integer.
    if isfield(profile_options, ProfileOptionKey.SEED.value)
        if ~isintegerscalar(profile_options.(ProfileOptionKey.SEED.value)) || profile_options.(ProfileOptionKey.SEED.value) < 0
            error("MATLAB:checkValidityProfileOptions:seedNotValid", "The option `seed` should be a nonnegative integer.");
        end
        profile_options.(ProfileOptionKey.SEED.value) = double(profile_options.(ProfileOptionKey.SEED.value));
    end


    % Judge whether profile_options.benchmark_id is a char or a string and satisfies the file name requirements.
    if isfield(profile_options, ProfileOptionKey.BENCHMARK_ID.value)
        is_valid_foldername = @(x) ischarstr(x) && strlength(string(x)) > 0 && all(ismember(char(x), ['a':'z', 'A':'Z', '0':'9', '_', '-', '.']));
        if ~isScalarText(profile_options.(ProfileOptionKey.BENCHMARK_ID.value)) || ~is_valid_foldername(profile_options.(ProfileOptionKey.BENCHMARK_ID.value))
            error("MATLAB:checkValidityProfileOptions:benchmark_idNotValid", "The option `benchmark_id` should be a char or a string satisfying the strict file name requirements (only containing letters, numbers, underscores, hyphens, and dots).");
        end
        profile_options.(ProfileOptionKey.BENCHMARK_ID.value) = char(profile_options.(ProfileOptionKey.BENCHMARK_ID.value));
        % The option names a folder inside `savepath` ('.' is `savepath` itself). A file system
        % does not take a name of more than 255 characters.
        if numel(profile_options.(ProfileOptionKey.BENCHMARK_ID.value)) > 255
            error("MATLAB:checkValidityProfileOptions:benchmark_idTooLong", "The option `benchmark_id` is the name of a folder and cannot have more than 255 characters (it has %d).", numel(profile_options.(ProfileOptionKey.BENCHMARK_ID.value)));
        end
    end


    % Judge whether profile_options.solver_names is a cell of chars or strings.
    if isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value)
        if ~iscell(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) || ~all(cellfun(@isScalarText, profile_options.(ProfileOptionKey.SOLVER_NAMES.value)))
            error("MATLAB:checkValidityProfileOptions:solver_namesNotCellOfcharstr", "The option `solver_names` of options must be a cell of chars or strings.");
        end
        % Stamps, logs and file names join the names as char.
        profile_options.(ProfileOptionKey.SOLVER_NAMES.value) = cellfun(@char, ...
            profile_options.(ProfileOptionKey.SOLVER_NAMES.value), 'UniformOutput', false);
        if ~isempty(solvers) && numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) ~= 0 && numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) ~= numel(solvers)
            error("MATLAB:checkValidityProfileOptions:solver_namesAndsolversLengthNotSame", "The number of elements in the option `solver_names` must equal the number of solvers.");
        end
        % A name without any visible character leaves a curve without a label in the legends.
        if any(cellfun(@(name) isempty(strtrim(name)), profile_options.(ProfileOptionKey.SOLVER_NAMES.value)))
            error("MATLAB:checkValidityProfileOptions:solver_namesEmptyName", "The option `solver_names` must give each solver a name that is not empty.");
        end
        % Two solvers with one name cannot be told apart in the legends, in the report or in the
        % saved data.
        given_names = reshape(profile_options.(ProfileOptionKey.SOLVER_NAMES.value), 1, []);
        [~, first] = unique(given_names, 'stable');
        repeated = unique(given_names(setdiff(1:numel(given_names), first)), 'stable');
        if ~isempty(repeated)
            error("MATLAB:checkValidityProfileOptions:solver_namesNotUnique", "The option `solver_names` must give each solver a different name, but the following names are given more than once: %s.", strjoin(reshape(repeated, 1, []), ', '));
        end
        if numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value)) == 0 && ~isempty(solvers)
            profile_options.(ProfileOptionKey.SOLVER_NAMES.value) = cellfun(@(s) func2str(s), solvers, 'UniformOutput', false);
        end
    end


    % Judge whether profile_options.solver_isrand is a logical array of the same length as the number of solvers.
    if isfield(profile_options, ProfileOptionKey.SOLVER_ISRAND.value)
        if ~islogical(profile_options.(ProfileOptionKey.SOLVER_ISRAND.value)) || (~isempty(solvers) && numel(profile_options.(ProfileOptionKey.SOLVER_ISRAND.value)) ~= numel(solvers))
            error("MATLAB:checkValidityProfileOptions:solver_israndNotLogical", "The option `solver_isrand` must be a logical array of the same length as the number of solvers.");
        end
    end


    % Judge whether profile_options.feature_stamp is a char or a string and satisfies the file name requirements.
    if isfield(profile_options, ProfileOptionKey.FEATURE_STAMP.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.FEATURE_STAMP.value))
            error("MATLAB:checkValidityProfileOptions:feature_stampNotcharstr", "The option `feature_stamp` must be a char or string.");
        end
        is_valid_foldername = @(x) ischarstr(x) && strlength(string(x)) > 0 && all(ismember(char(x), ['a':'z', 'A':'Z', '0':'9', '_', '-', '.']));
        if ~isScalarText(profile_options.(ProfileOptionKey.FEATURE_STAMP.value)) || ~is_valid_foldername(profile_options.(ProfileOptionKey.FEATURE_STAMP.value))
            error("MATLAB:checkValidityProfileOptions:feature_stampNotValid", "The option `feature_stamp` should be a char or a string satisfying the strict file name requirements (only containing letters, numbers, underscores, hyphens, and dots).");
        end
    end


    % Judge whether profile_options.errorbar_type is among 'minmax' and 'meanstd'.
    if isfield(profile_options, ProfileOptionKey.ERRORBAR_TYPE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.ERRORBAR_TYPE.value)) || ~ismember(char(profile_options.(ProfileOptionKey.ERRORBAR_TYPE.value)), {'minmax', 'meanstd'})
            error("MATLAB:checkValidityProfileOptions:errorbar_typeNotValid", "The option `errorbar_type` should be either 'minmax' or 'meanstd'.");
        end
        profile_options.(ProfileOptionKey.ERRORBAR_TYPE.value) = char(profile_options.(ProfileOptionKey.ERRORBAR_TYPE.value));
    end


    % Judge whether profile_options.hist_aggregation is among 'min', 'mean', and 'max'.
    if isfield(profile_options, ProfileOptionKey.HIST_AGGREGATION.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.HIST_AGGREGATION.value)) || ~ismember(char(profile_options.(ProfileOptionKey.HIST_AGGREGATION.value)), {'min', 'mean', 'max'})
            error("MATLAB:checkValidityProfileOptions:hist_aggregationNotValid", "The option `hist_aggregation` should be one of 'min', 'mean', or 'max'.");
        end
        profile_options.(ProfileOptionKey.HIST_AGGREGATION.value) = char(profile_options.(ProfileOptionKey.HIST_AGGREGATION.value));
    end


    % Judge whether profile_options.savepath is a path that is, or can become, a folder. The folder
    % is created when the experiment starts, so that a call rejected by a later check leaves nothing
    % behind. What can be known now is checked now: the path, or its nearest existing parent, must
    % be a folder.
    if isfield(profile_options, ProfileOptionKey.SAVEPATH.value)
        if ~isScalarText(profile_options.(ProfileOptionKey.SAVEPATH.value))
            error("MATLAB:checkValidityProfileOptions:savepathNotValid", "The option `savepath` should be a char or a string.");
        end
        profile_options.(ProfileOptionKey.SAVEPATH.value) = char(profile_options.(ProfileOptionKey.SAVEPATH.value));
        given_path = profile_options.(ProfileOptionKey.SAVEPATH.value);
        if isempty(strtrim(given_path))
            error("MATLAB:checkValidityProfileOptions:savepathNotValid", "The option `savepath` cannot be empty.");
        end
        existing = given_path;
        while ~isfolder(existing) && ~isfile(existing)
            parent = fileparts(existing);
            if isempty(parent) || strcmp(parent, existing)
                % A relative path below the current folder, or the root of a drive that is not there.
                existing = '';
                break;
            end
            existing = parent;
        end
        if ~isempty(existing) && ~isfolder(existing)
            if strcmp(existing, given_path)
                error("MATLAB:checkValidityProfileOptions:savepathNotFolder", "The option `savepath` is not a folder: %s", given_path);
            else
                error("MATLAB:checkValidityProfileOptions:savepathNotFolder", "The option `savepath` cannot be created, because %s is not a folder: %s", existing, given_path);
            end
        end
    end


    % Judge whether profile_options.max_tol_order is a positive integer smaller than or equal to 16.
    if isfield(profile_options, ProfileOptionKey.MAX_TOL_ORDER.value)
        if ~isintegerscalar(profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value)) || profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) <= 0 || profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) > 16
            error("MATLAB:checkValidityProfileOptions:max_tol_orderNotValid", "The option `max_tol_order` should be a positive integer smaller than or equal to 16.");
        end
        % An integer of another class (int8(2), ...) would fail later in the powers of ten.
        profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) = double(profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value));
    end


    % Judge whether profile_options.max_eval_factor is a positive real number.
    if isfield(profile_options, ProfileOptionKey.MAX_EVAL_FACTOR.value)
        if ~isrealscalar(profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value)) || ~isfinite(profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value)) || profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value) <= 0
            error("MATLAB:checkValidityProfileOptions:max_eval_factorNotValid", "The option `max_eval_factor` should be a finite positive real number.");
        end
        profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value) = double(profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value));
    end


    % Judge whether profile_options.merit_fun is a function handle.
    if isfield(profile_options, ProfileOptionKey.MERIT_FUN.value)
        if ~isa(profile_options.(ProfileOptionKey.MERIT_FUN.value), 'function_handle')
            error("MATLAB:checkValidityProfileOptions:merit_funNotValid", "The option `merit_fun` should be a function handle.");
        end
    end


    % Judge whether profile_options.project_x0 is a boolean.
    if isfield(profile_options, ProfileOptionKey.PROJECT_X0.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.PROJECT_X0.value))
            error("MATLAB:checkValidityProfileOptions:project_x0NotValid", "The option `project_x0` should be a boolean.");
        end
    end


    % Judge whether profile_options.run_plain is a boolean.
    if isfield(profile_options, ProfileOptionKey.RUN_PLAIN.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.RUN_PLAIN.value))
            error("MATLAB:checkValidityProfileOptions:run_plainNotValid", "The option `run_plain` should be a boolean.");
        end
    end


    % Judge whether profile_options.score_only is a boolean.
    if isfield(profile_options, ProfileOptionKey.SCORE_ONLY.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SCORE_ONLY.value))
            error("MATLAB:checkValidityProfileOptions:score_onlyNotValid", "The option `score_only` should be a boolean.");
        end
    end


    % Judge whether profile_options.draw_hist_plots is among 'none', 'parallel', and 'sequential'.
    if isfield(profile_options, ProfileOptionKey.DRAW_HIST_PLOTS.value)
        valid_modes = {'none', 'parallel', 'sequential'};
        if ischarstr(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value))
            profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = char(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value));
        end
        if ~ischarstr(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value)) || ~ismember(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), valid_modes)
            error("MATLAB:checkValidityProfileOptions:draw_hist_plotsNotValid", "The option `draw_hist_plots` should be either 'none', 'parallel', or 'sequential'.");
        end
    end


    % Judge whether profile_options.summarize_performance_profiles is a boolean.
    if isfield(profile_options, ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value))
            error("MATLAB:checkValidityProfileOptions:summarize_performance_profilesNotValid", "The option `summarize_performance_profiles` should be a boolean.");
        end
    end


    % Judge whether profile_options.summarize_data_profiles is a boolean.
    if isfield(profile_options, ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value))
            error("MATLAB:checkValidityProfileOptions:summarize_data_profilesNotValid", "The option `summarize_data_profiles` should be a boolean.");
        end
    end


    % Judge whether profile_options.summarize_log_ratio_profiles is a boolean.
    if isfield(profile_options, ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value))
            error("MATLAB:checkValidityProfileOptions:summarize_log_ratio_profilesNotValid", "The option `summarize_log_ratio_profiles` should be a boolean.");
        end
        if profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) && numel(solvers) > 2
            warning("MATLAB:checkValidityProfileOptions:summarize_log_ratio_profilesOnlyWhenTwoSolvers", "The log-ratio profiles are available only when there are exactly two solvers. We will not generate the log-ratio profiles.");
            profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) = false;
        end
    end


    % Judge whether profile_options.summarize_output_based_profiles is a boolean.
    if isfield(profile_options, ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value))
            error("MATLAB:checkValidityProfileOptions:summarize_output_based_profilesNotValid", "The option `summarize_output_based_profiles` should be a boolean.");
        end
    end


    % Judge whether profile_options.silent is a boolean.
    if isfield(profile_options, ProfileOptionKey.SILENT.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SILENT.value))
            error("MATLAB:checkValidityProfileOptions:silentNotValid", "The option `silent` should be a boolean.");
        end
    end


    % Judge whether profile_options.solver_verbose is among 0, 1, and 2. If silent is true, solver_verbose is set to 0 with a warning, which getDefaultProfileOptions also does when the option is omitted.
    if isfield(profile_options, ProfileOptionKey.SOLVER_VERBOSE.value)
        if ~isintegerscalar(profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value)) || ~ismember(profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value), [0, 1, 2])
            error("MATLAB:checkValidityProfileOptions:solver_verboseNotValid", "The option `solver_verbose` should be either 0, 1, or 2.");
        end
        profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) = double(profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value));
        if isfield(profile_options, ProfileOptionKey.SILENT.value) && profile_options.(ProfileOptionKey.SILENT.value) ...
                && profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) ~= 0
            warning("MATLAB:checkValidityProfileOptions:solver_verboseSetToZero", "The option `solver_verbose` will be set to 0 because silent is true.");
            profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) = 0;
        end
    end


    % Judge whether profile_options.semilogx is a boolean.
    if isfield(profile_options, ProfileOptionKey.SEMILOGX.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.SEMILOGX.value))
            error("MATLAB:checkValidityProfileOptions:semilogxNotValid", "The option `semilogx` should be a boolean.");
        end
    end


    % Judge whether profile_options.normalized_scores is a boolean.
    if isfield(profile_options, ProfileOptionKey.NORMALIZED_SCORES.value)
        if ~islogicalscalar(profile_options.(ProfileOptionKey.NORMALIZED_SCORES.value))
            error("MATLAB:checkValidityProfileOptions:normalized_scoresNotValid", "The option `normalized_scores` should be a boolean.");
        end
    end


    % Judge whether profile_options.score_weight_fun is a function handle.
    if isfield(profile_options, ProfileOptionKey.SCORE_WEIGHT_FUN.value)
        if ~isa(profile_options.(ProfileOptionKey.SCORE_WEIGHT_FUN.value), 'function_handle')
            error("MATLAB:checkValidityProfileOptions:score_weight_funNotValid", "The option `score_weight_fun` should be a function handle.");
        end
    end


    % Judge whether profile_options.score_fun is a function handle.
    if isfield(profile_options, ProfileOptionKey.SCORE_FUN.value)
        if ~isa(profile_options.(ProfileOptionKey.SCORE_FUN.value), 'function_handle')
            error("MATLAB:checkValidityProfileOptions:score_funNotValid", "The option `score_fun` should be a function handle.");
        end
    end


    % Judge whether profile_options.load is a char or a string.
    if isfield(profile_options, ProfileOptionKey.LOAD.value)
        if isempty(profile_options.(ProfileOptionKey.LOAD.value))
            profile_options.(ProfileOptionKey.LOAD.value) = '';
        end
        if ~ischarstr(profile_options.(ProfileOptionKey.LOAD.value))
            error("MATLAB:checkValidityProfileOptions:loadNotValid", "The option `load` should be a char or a string.");
        end
        profile_options.(ProfileOptionKey.LOAD.value) = char(profile_options.(ProfileOptionKey.LOAD.value));
    end


    % Judge whether profile_options.solvers_to_load is a vector of different integers (with the same size as profile_options.solver_names if it exists).
    if isfield(profile_options, ProfileOptionKey.SOLVERS_TO_LOAD.value)
        if ~isfield(profile_options, ProfileOptionKey.LOAD.value) || isempty(profile_options.(ProfileOptionKey.LOAD.value))
            error("MATLAB:checkValidityProfileOptions:solvers_to_loadNoLoad", "The option `solvers_to_load` can only be used when the option `load` is set.");
        end
        % The solvers are loaded in the order given, as in Python. Sorting the indices (`unique`) would give
        % the scores, the curves and `solver_names` to other solvers than the caller asked for.
        solvers_to_load = profile_options.(ProfileOptionKey.SOLVERS_TO_LOAD.value);
        if ~isnumeric(solvers_to_load) || ~isintegervector(solvers_to_load) || any(solvers_to_load < 1) || numel(solvers_to_load) < 2
            error("MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid", "The option `solvers_to_load` should be a vector of different integers greater than or equal to 1. At least two indices should be provided.");
        end
        solvers_to_load = double(solvers_to_load);
        [~, first] = unique(solvers_to_load, 'stable');
        repeated = unique(solvers_to_load(setdiff(1:numel(solvers_to_load), first)), 'stable');
        if ~isempty(repeated)
            error("MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid", "The option `solvers_to_load` should be a vector of different integers greater than or equal to 1, but the following indices are given more than once: %s.", strjoin(arrayfun(@(index) sprintf('%d', index), reshape(repeated, 1, []), 'UniformOutput', false), ', '));
        end
        profile_options.(ProfileOptionKey.SOLVERS_TO_LOAD.value) = solvers_to_load;
        if isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value)
            if numel(profile_options.(ProfileOptionKey.SOLVERS_TO_LOAD.value)) ~= numel(profile_options.(ProfileOptionKey.SOLVER_NAMES.value))
                error("MATLAB:checkValidityProfileOptions:solvers_to_loadAndsolver_namesLengthNotSame", "The option `solvers_to_load` should have the same length as the option `solver_names`.");
            end
        end
    end


    % Judge whether profile_options.line_colors is a cell array of strings or a matrix whose rows are RGB triplets.
    if isfield(profile_options, ProfileOptionKey.LINE_COLORS.value)
        % If it is a cell array of strings, check whether each string is a valid color short name.
        if iscell(profile_options.(ProfileOptionKey.LINE_COLORS.value))
            % An empty cell passed the check of its elements and left the figures without a colour.
            if isempty(profile_options.(ProfileOptionKey.LINE_COLORS.value))
                error("MATLAB:checkValidityProfileOptions:line_colorsEmpty", "The option `line_colors` cannot be empty.");
            end
            % Convert it to a row cell array of strings.
            if size(profile_options.(ProfileOptionKey.LINE_COLORS.value), 1) > 1
                profile_options.(ProfileOptionKey.LINE_COLORS.value) = profile_options.(ProfileOptionKey.LINE_COLORS.value)';
            end
            if ~all(cellfun(@(x) isScalarText(x) && ismember(x, {'r', 'g', 'b', 'c', 'm', 'y', 'k'}), profile_options.(ProfileOptionKey.LINE_COLORS.value)))
                error("MATLAB:checkValidityProfileOptions:line_colorsCellNotValid", "The option `line_colors` can only contain 'r', 'g', 'b', 'c', 'm', 'y', 'k' when it is a cell array of strings.");
            end
            % Convert the cell array of strings to a matrix whose rows are RGB triplets.
            profile_options.(ProfileOptionKey.LINE_COLORS.value) = cellfun(@char, profile_options.(ProfileOptionKey.LINE_COLORS.value), 'UniformOutput', false);
            profile_options.(ProfileOptionKey.LINE_COLORS.value) = cellfun(@shortname2rgb, profile_options.(ProfileOptionKey.LINE_COLORS.value), 'UniformOutput', false);
            profile_options.(ProfileOptionKey.LINE_COLORS.value) = cell2mat(profile_options.(ProfileOptionKey.LINE_COLORS.value)');
        % If it is a matrix, check whether each row is an RGB triplet.
        elseif isnumeric(profile_options.(ProfileOptionKey.LINE_COLORS.value))
            if size(profile_options.(ProfileOptionKey.LINE_COLORS.value), 2) ~= 3 || isempty(profile_options.(ProfileOptionKey.LINE_COLORS.value)) || ~all(all(profile_options.(ProfileOptionKey.LINE_COLORS.value) >= 0 & profile_options.(ProfileOptionKey.LINE_COLORS.value) <= 1))
                error("MATLAB:checkValidityProfileOptions:line_colorsMatrixNotValid", "The option `line_colors` should be a matrix whose rows are RGB triplets when it is a matrix.");
            end
        else
            error("MATLAB:checkValidityProfileOptions:line_colorsNotValid", "The option `line_colors` should be a cell array of short color names or a matrix whose rows are RGB triplets.");
        end
    end


    % Judge whether profile_options.line_styles is a cell array of chars or strings that are the combinations of line styles ('-', '-.', ':', '--') and markers ('o', '+', '*', '.', 'x', 's', 'd', '^', 'v', '>', '<', 'p', 'h'), where line styles cannot be 'none'.
    if isfield(profile_options, ProfileOptionKey.LINE_STYLES.value)
        % List all the valid combinations of line styles and markers.
        valid_line_style_marker_combinations = {...
        '-', '-o', '-+', '-*', '-.', '-x', '-s', '-d', '-^', '-v', '->', '-<', '-p', '-h', 'o-', '+-', '*-', '.-', 'x-', 's-', 'd-', '^-', 'v-', '>-', '<-', 'p-', 'h-',...
        '-.', '-.o', '-.+', '-.*', '-..', '-.x', '-.s', '-.d', '-.^', '-.v', '-.>', '-.<', '-.p', '-.h', 'o-.', '+-.', '*-.', '.-.', 'x-.', 's-.', 'd-.', '^-.', 'v-.', '>-.', '<-.', 'p-.', 'h-.',...
        ':', ':o', ':+', ':*', ':.', ':x', ':s', ':d', ':^', ':v', ':>', ':<', ':p', ':h', 'o:', '+:', '*:', '.:', 'x:', 's:', 'd:', '^:', 'v:', '>:', '<:', 'p:', 'h:',...
        '--', '--o', '--+', '--*', '--.', '--x', '--s', '--d', '--^', '--v', '-->', '--<', '--p', '--h', 'o--', '+--', '*--', '.--', 'x--', 's--', 'd--', '^--', 'v--', '>--', '<--', 'p--', 'h--'...
        };
        if iscell(profile_options.(ProfileOptionKey.LINE_STYLES.value)) && isempty(profile_options.(ProfileOptionKey.LINE_STYLES.value))
            error("MATLAB:checkValidityProfileOptions:line_stylesEmpty", "The option `line_styles` cannot be empty.");
        end
        if ~iscell(profile_options.(ProfileOptionKey.LINE_STYLES.value)) || ~all(cellfun(@(x) isScalarText(x) && ismember(x, valid_line_style_marker_combinations), profile_options.(ProfileOptionKey.LINE_STYLES.value)))
            error("MATLAB:checkValidityProfileOptions:line_stylesNotValid", "The option `line_styles` should be a cell array of chars or strings that are the combinations of line styles ('-', '-.', ':', '--') and markers ('none', 'o', '+', '*', '.', 'x', 's', 'd', '^', 'v', '>', '<', 'p', 'h').");
        end
        % Convert it to a row cell array of strings.
        if size(profile_options.(ProfileOptionKey.LINE_STYLES.value), 1) > 1
            profile_options.(ProfileOptionKey.LINE_STYLES.value) = profile_options.(ProfileOptionKey.LINE_STYLES.value)';
        end
    end


    % Judge whether profile_options.line_widths is a positive scalar or vector. A width that is
    % empty or not finite cannot be drawn, and MATLAB ends abruptly when it is asked to draw a line
    % of an astronomical width (2^70 points did it): widths are in points, and no page is wider
    % than a few thousand of them.
    if isfield(profile_options, ProfileOptionKey.LINE_WIDTHS.value)
        line_widths = profile_options.(ProfileOptionKey.LINE_WIDTHS.value);
        if ~isnumeric(line_widths) || isempty(line_widths) || ~isrealvector(line_widths) || ~all(isfinite(line_widths)) || any(line_widths <= 0)
            error("MATLAB:checkValidityProfileOptions:line_widthsNotValid", "The option `line_widths` should be a positive finite scalar or vector.");
        end
        if any(line_widths > 1000)
            error("MATLAB:checkValidityProfileOptions:line_widthsTooLarge", "The option `line_widths` gives the widths of the lines in points and cannot be larger than 1000 (it holds %g).", max(line_widths));
        end
        profile_options.(ProfileOptionKey.LINE_WIDTHS.value) = double(line_widths);
    end


    % Judge whether profile_options.bar_colors is a cell array of strings or a matrix whose rows are RGB triplets.
    if isfield(profile_options, ProfileOptionKey.BAR_COLORS.value)
        % If it is a cell array of strings, check whether each string is a valid color short name.
        if iscell(profile_options.(ProfileOptionKey.BAR_COLORS.value))
            % An empty cell passed the check of its elements and left the figures without a colour.
            if isempty(profile_options.(ProfileOptionKey.BAR_COLORS.value))
                error("MATLAB:checkValidityProfileOptions:bar_colorsEmpty", "The option `bar_colors` cannot be empty.");
            end
            % Convert it to a row cell array of strings.
            if size(profile_options.(ProfileOptionKey.BAR_COLORS.value), 1) > 1
                profile_options.(ProfileOptionKey.BAR_COLORS.value) = profile_options.(ProfileOptionKey.BAR_COLORS.value)';
            end
            if ~all(cellfun(@(x) isScalarText(x) && ismember(x, {'r', 'g', 'b', 'c', 'm', 'y', 'k'}), profile_options.(ProfileOptionKey.BAR_COLORS.value)))
                error("MATLAB:checkValidityProfileOptions:bar_colorsCellNotValid", "The option `bar_colors` can only contain 'r', 'g', 'b', 'c', 'm', 'y', 'k' when it is a cell array of strings.");
            end
            % Convert the cell array of strings to a matrix whose rows are RGB triplets.
            profile_options.(ProfileOptionKey.BAR_COLORS.value) = cellfun(@char, profile_options.(ProfileOptionKey.BAR_COLORS.value), 'UniformOutput', false);
            profile_options.(ProfileOptionKey.BAR_COLORS.value) = cellfun(@shortname2rgb, profile_options.(ProfileOptionKey.BAR_COLORS.value), 'UniformOutput', false);
            profile_options.(ProfileOptionKey.BAR_COLORS.value) = cell2mat(profile_options.(ProfileOptionKey.BAR_COLORS.value)');
        % If it is a matrix, check whether each row is an RGB triplet.
        elseif isnumeric(profile_options.(ProfileOptionKey.BAR_COLORS.value))
            if size(profile_options.(ProfileOptionKey.BAR_COLORS.value), 2) ~= 3 || isempty(profile_options.(ProfileOptionKey.BAR_COLORS.value)) || ~all(all(profile_options.(ProfileOptionKey.BAR_COLORS.value) >= 0 & profile_options.(ProfileOptionKey.BAR_COLORS.value) <= 1))
                error("MATLAB:checkValidityProfileOptions:bar_colorsMatrixNotValid", "The option `bar_colors` should be a matrix whose rows are RGB triplets when it is a matrix.");
            end
        else
            error("MATLAB:checkValidityProfileOptions:bar_colorsNotValid", "The option `bar_colors` should be a cell array of short color names or a matrix whose rows are RGB triplets.");
        end
    end


    % Judge whether profile_options.xlabel_performance_profile, profile_options.ylabel_performance_profile, profile_options.xlabel_data_profile, profile_options.ylabel_data_profile, profile_options.xlabel_log_ratio_profile, and profile_options.ylabel_log_ratio_profile are char or string.
    if isfield(profile_options, ProfileOptionKey.XLABEL_PERFORMANCE_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.XLABEL_PERFORMANCE_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:xlabel_performance_profileNotValid", "The option `xlabel_performance_profile` should be a char or a string.");
        end
    end
    if isfield(profile_options, ProfileOptionKey.YLABEL_PERFORMANCE_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.YLABEL_PERFORMANCE_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:ylabel_performance_profileNotValid", "The option `ylabel_performance_profile` should be a char or a string.");
        end
    end
    if isfield(profile_options, ProfileOptionKey.XLABEL_DATA_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.XLABEL_DATA_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:xlabel_data_profileNotValid", "The option `xlabel_data_profile` should be a char or a string.");
        end
    end
    if isfield(profile_options, ProfileOptionKey.YLABEL_DATA_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.YLABEL_DATA_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:ylabel_data_profileNotValid", "The option `ylabel_data_profile` should be a char or a string.");
        end
    end
    if isfield(profile_options, ProfileOptionKey.XLABEL_LOG_RATIO_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.XLABEL_LOG_RATIO_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:xlabel_log_ratio_profileNotValid", "The option `xlabel_log_ratio_profile` should be a char or a string.");
        end
    end
    if isfield(profile_options, ProfileOptionKey.YLABEL_LOG_RATIO_PROFILE.value)
        if ~ischarstr(profile_options.(ProfileOptionKey.YLABEL_LOG_RATIO_PROFILE.value))
            error("MATLAB:checkValidityProfileOptions:ylabel_log_ratio_profileNotValid", "The option `ylabel_log_ratio_profile` should be a char or a string.");
        end
    end
end

function rgb = shortname2rgb(shortname)
%SHORTNAME2RGB Convert a short color name to an RGB triplet

    switch shortname
        case 'r'
            rgb = [1, 0, 0];
        case 'g'
            rgb = [0, 1, 0];
        case 'b'
            rgb = [0, 0, 1];
        case 'c'
            rgb = [0, 1, 1];
        case 'm'
            rgb = [1, 0, 1];
        case 'y'
            rgb = [1, 1, 0];
        case 'k'
            rgb = [0, 0, 0];
    end
end
