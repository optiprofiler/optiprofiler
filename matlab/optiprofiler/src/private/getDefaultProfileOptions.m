function [profile_options, full_feature_stamp, n_jobs_reason] = getDefaultProfileOptions(solvers, feature, profile_options)
%GETDEFAULTPROFILEOPTIONS gets the default profile options.
%   N_JOBS_REASON says what has made the default of `n_jobs` smaller than usual ('' if nothing).

    n_jobs_reason = '';
    if ~isfield(profile_options,ProfileOptionKey.PLOT_OPTIONS.value)
        profile_options.(ProfileOptionKey.PLOT_OPTIONS.value) = struct();
    end

    if ~isfield(profile_options, ProfileOptionKey.N_JOBS.value)
        % The pool and the cluster are asked only when the user does not give `n_jobs`. The toolbox
        % can be installed without a licence that can be checked out (none, every seat in use, or
        % the licence service cannot be reached); the problems are then solved sequentially.
        [n_workers, pool_error, pool_is_open] = getNumberOfPoolWorkers();
        if n_workers > 1 && ~pool_is_open
            % The workers of an open pool have their memory already.
            [n_processors, memory] = usableResources();
            [profile_options.(ProfileOptionKey.N_JOBS.value), n_jobs_reason] = getConservativeDefaultNJobs(n_workers, n_processors, memory);
        else
            profile_options.(ProfileOptionKey.N_JOBS.value) = getConservativeDefaultNJobs(n_workers);
        end
        is_silent = isfield(profile_options, ProfileOptionKey.SILENT.value) && isequal(profile_options.(ProfileOptionKey.SILENT.value), true);
        if ~isempty(pool_error) && ~is_silent
            printOptiProfilerMessage('WARNING', sprintf('The Parallel Computing Toolbox cannot be used; the problems are solved sequentially (`n_jobs` is set to 1). Error message: %s', shortenMessageForLog(pool_error.message)));
        end
    end
    if ~isfield(profile_options, ProfileOptionKey.SEED.value)
        profile_options.(ProfileOptionKey.SEED.value) = 0;
    end
    if ~isfield(profile_options, ProfileOptionKey.BENCHMARK_ID.value)
        profile_options.(ProfileOptionKey.BENCHMARK_ID.value) = 'out';
    end
    if ~isfield(profile_options, ProfileOptionKey.SOLVER_NAMES.value)
        profile_options.(ProfileOptionKey.SOLVER_NAMES.value) = cellfun(@(s) func2str(s), solvers, 'UniformOutput', false);
    end
    if ~isfield(profile_options, ProfileOptionKey.SOLVER_ISRAND.value)
        profile_options.(ProfileOptionKey.SOLVER_ISRAND.value) = false(1, numel(solvers));
    end
    if ~isfield(profile_options, ProfileOptionKey.FEATURE_STAMP.value)
        [profile_options.(ProfileOptionKey.FEATURE_STAMP.value), full_feature_stamp] = getDefaultFeatureStamp(feature);
    else
        full_feature_stamp = profile_options.(ProfileOptionKey.FEATURE_STAMP.value);
    end
    if ~isfield(profile_options, ProfileOptionKey.ERRORBAR_TYPE.value)
        profile_options.(ProfileOptionKey.ERRORBAR_TYPE.value) = 'minmax';
    end
    if ~isfield(profile_options, ProfileOptionKey.HIST_AGGREGATION.value)
        profile_options.(ProfileOptionKey.HIST_AGGREGATION.value) = 'min';
    end
    if ~isfield(profile_options, ProfileOptionKey.SAVEPATH.value)
        profile_options.(ProfileOptionKey.SAVEPATH.value) = pwd;
    end
    if ~isfield(profile_options, ProfileOptionKey.MAX_TOL_ORDER.value)
        profile_options.(ProfileOptionKey.MAX_TOL_ORDER.value) = 10;
    end
    if ~isfield(profile_options, ProfileOptionKey.MAX_EVAL_FACTOR.value)
        profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value) = 500;
    end
    if ~isfield(profile_options, ProfileOptionKey.MERIT_FUN.value)
        profile_options.(ProfileOptionKey.MERIT_FUN.value) = @defaultMerit;
    end
    if ~isfield(profile_options, ProfileOptionKey.PROJECT_X0.value)
        profile_options.(ProfileOptionKey.PROJECT_X0.value) = false;
    end
    if ~isfield(profile_options, ProfileOptionKey.RUN_PLAIN.value)
        profile_options.(ProfileOptionKey.RUN_PLAIN.value) = false;
    end
    if ~isfield(profile_options, ProfileOptionKey.SCORE_ONLY.value)
        profile_options.(ProfileOptionKey.SCORE_ONLY.value) = false;
    end
    % Remember whether the user explicitly chose a history-plot mode; the
    % conflict resolution below must not override an explicit choice.
    user_provided_draw_hist_plots = isfield(profile_options, ProfileOptionKey.DRAW_HIST_PLOTS.value);
    if ~user_provided_draw_hist_plots
        profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = 'parallel';
    end
    if ~isfield(profile_options, ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value)
        profile_options.(ProfileOptionKey.SUMMARIZE_PERFORMANCE_PROFILES.value) = true;
    end
    if ~isfield(profile_options, ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value)
        profile_options.(ProfileOptionKey.SUMMARIZE_DATA_PROFILES.value) = true;
    end
    if ~isfield(profile_options, ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value)
        profile_options.(ProfileOptionKey.SUMMARIZE_LOG_RATIO_PROFILES.value) = false;
    end
    if ~isfield(profile_options, ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value)
        profile_options.(ProfileOptionKey.SUMMARIZE_OUTPUT_BASED_PROFILES.value) = true;
    end
    if ~isfield(profile_options, ProfileOptionKey.SILENT.value)
        profile_options.(ProfileOptionKey.SILENT.value) = false;
    end
    if ~isfield(profile_options, ProfileOptionKey.SOLVER_VERBOSE.value)
        profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) = 1;
    end
    if ~isfield(profile_options, ProfileOptionKey.SEMILOGX.value)
        profile_options.(ProfileOptionKey.SEMILOGX.value) = true;
    end
    if ~isfield(profile_options, ProfileOptionKey.NORMALIZED_SCORES.value)
        profile_options.(ProfileOptionKey.NORMALIZED_SCORES.value) = true;
    end
    if ~isfield(profile_options, ProfileOptionKey.SCORE_WEIGHT_FUN.value)
        profile_options.(ProfileOptionKey.SCORE_WEIGHT_FUN.value) = @(x) 1;
    end
    if ~isfield(profile_options, ProfileOptionKey.SCORE_FUN.value)
        profile_options.(ProfileOptionKey.SCORE_FUN.value) = @(x) mean(x(:, :, 1, 1), 2);
    end
    if ~isfield(profile_options, ProfileOptionKey.LOAD.value)
        profile_options.(ProfileOptionKey.LOAD.value) = '';
    end
    if ~isfield(profile_options, ProfileOptionKey.LINE_COLORS.value)
        profile_options.(ProfileOptionKey.LINE_COLORS.value) =...
        [0,      0.4470, 0.7410;...
         0.8500, 0.3250, 0.0980;...
         0.9290, 0.6940, 0.1250;...
         0.4940, 0.1840, 0.5560;...
         0.4660, 0.6740, 0.1880;...
         0.3010, 0.7450, 0.9330;...
         0.6350, 0.0780, 0.1840];
    end
    if ~isfield(profile_options, ProfileOptionKey.LINE_STYLES.value)
        profile_options.(ProfileOptionKey.LINE_STYLES.value) = {'-', '-.', '--', ':'};
    end
    if ~isfield(profile_options, ProfileOptionKey.LINE_WIDTHS.value)
        profile_options.(ProfileOptionKey.LINE_WIDTHS.value) = 1.5;
    end
    if ~isfield(profile_options, ProfileOptionKey.BAR_COLORS.value)
        % We will use the first two colors in the line color order as the bar colors.
        % If the line color order only has one color, we will use the same color for both bars.
        if iscell(profile_options.(ProfileOptionKey.LINE_COLORS.value))
            profile_options.(ProfileOptionKey.BAR_COLORS.value) = profile_options.(ProfileOptionKey.LINE_COLORS.value)(1:min(2, length(profile_options.(ProfileOptionKey.LINE_COLORS.value))));
        else
            profile_options.(ProfileOptionKey.BAR_COLORS.value) = profile_options.(ProfileOptionKey.LINE_COLORS.value)(1:min(2, size(profile_options.(ProfileOptionKey.LINE_COLORS.value), 1)), :);
        end
    end
    if ~isfield(profile_options, ProfileOptionKey.XLABEL_PERFORMANCE_PROFILE.value)
        profile_options.(ProfileOptionKey.XLABEL_PERFORMANCE_PROFILE.value) = 'Performance ratio';
    end
    if ~isfield(profile_options, ProfileOptionKey.YLABEL_PERFORMANCE_PROFILE.value)
        profile_options.(ProfileOptionKey.YLABEL_PERFORMANCE_PROFILE.value) = 'Performance profiles ($\\mathrm{tol} = %s$)';
    end
    if ~isfield(profile_options, ProfileOptionKey.XLABEL_DATA_PROFILE.value)
        profile_options.(ProfileOptionKey.XLABEL_DATA_PROFILE.value) = 'Number of simplex gradients';
    end
    if ~isfield(profile_options, ProfileOptionKey.YLABEL_DATA_PROFILE.value)
        profile_options.(ProfileOptionKey.YLABEL_DATA_PROFILE.value) = 'Data profiles ($\\mathrm{tol} = %s$)';
    end
    if ~isfield(profile_options, ProfileOptionKey.XLABEL_LOG_RATIO_PROFILE.value)
        profile_options.(ProfileOptionKey.XLABEL_LOG_RATIO_PROFILE.value) = 'Problem';
    end
    if ~isfield(profile_options, ProfileOptionKey.YLABEL_LOG_RATIO_PROFILE.value)
        profile_options.(ProfileOptionKey.YLABEL_LOG_RATIO_PROFILE.value) = 'Log-ratio profiles ($\\mathrm{tol} = %s$)';
    end


    % Resolve potential conflicts in the options. The precedence for the
    % history-plot mode is: 'score_only' is the strongest setting and yields an
    % effective 'none'; otherwise an explicit user choice is honored exactly;
    % when the option is omitted, loading defaults to 'sequential' while fresh
    % runs keep the 'parallel' default.
    if profile_options.(ProfileOptionKey.SCORE_ONLY.value)
        if user_provided_draw_hist_plots && ~strcmp(profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value), 'none')
            warning("MATLAB:getDefaultProfileOptions:draw_hist_plotsIgnoredWithScoreOnly", 'Since the option "score_only" is true, the requested "draw_hist_plots" mode "%s" is ignored and no history plots will be drawn.', profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value));
        elseif ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', 'Since the option "score_only" is true, we will not draw any history plots of the problems (the option "draw_hist_plots" is set to "none").');
        end
        profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = 'none';
    elseif ~user_provided_draw_hist_plots && ~isempty(profile_options.(ProfileOptionKey.LOAD.value))
        if ~profile_options.(ProfileOptionKey.SILENT.value)
            printOptiProfilerMessage('INFO', 'Since the option "load" is provided, we will draw history plots of the problems after loading the results (the option "draw_hist_plots" is set to "sequential").');
        end
        profile_options.(ProfileOptionKey.DRAW_HIST_PLOTS.value) = 'sequential';
    end

    if profile_options.(ProfileOptionKey.SILENT.value)
        profile_options.(ProfileOptionKey.SOLVER_VERBOSE.value) = 0;
    end
end

function [feature_stamp, full_feature_stamp] = getDefaultFeatureStamp(feature)
    % Each stamp reads one canonical stage, not the deprecated single-stage
    % Feature.options projection. Atomic formatting stays byte-for-byte
    % compatible; compositions retain application order, including repeats.
    stages = feature.stages;
    if isempty(stages)
        feature_stamp = 'plain';
        full_feature_stamp = feature_stamp;
        return;
    end
    stamps = cell(1, numel(stages));
    for i = 1:numel(stages)
        stamps{i} = getDefaultStageStamp(stages{i});
    end
    feature_stamp = strjoin(stamps, '__');
    full_feature_stamp = feature_stamp;
    if numel(stages) > 1 && length(feature_stamp) > 64
        % Bound generated path components without changing atomic legacy names.
        % CRC-32/ISO-HDLC is only a compact display-label checksum: collisions
        % are possible, so full_feature_stamp is retained and the existing
        % unique directory allocator still owns experiment identity. This is
        % deliberately unrelated to oracle seeds and needs no JVM or tools.
        suffix = optiprofiler_internal.featureLabelChecksum(full_feature_stamp);
        feature_stamp = [feature_stamp(1:55), '_', suffix];
    end
end

function feature_stamp = getDefaultStageStamp(stage)
    % Generate a feature stamp to represent the feature with its options.

    switch stage.name
        case FeatureName.PERTURBED_X0.value
            % feature_name + perturbation_level + (distribution if it is gaussian or spherical)
            feature_stamp = sprintf('%s_%g', stage.name, stage.options.(FeatureOptionKey.PERTURBATION_LEVEL.value));
            if ischarstr(stage.options.(FeatureOptionKey.DISTRIBUTION.value)) && ismember(stage.options.(FeatureOptionKey.DISTRIBUTION.value), {'gaussian', 'spherical'})
                feature_stamp = sprintf('%s_%s', feature_stamp, stage.options.(FeatureOptionKey.DISTRIBUTION.value));
            end
        case FeatureName.NOISY.value
            % feature_name + noise_level + noise_type + (distribution if it is gaussian or uniform)
            feature_stamp = sprintf('%s_%g_%s', stage.name, stage.options.(FeatureOptionKey.NOISE_LEVEL.value), stage.options.(FeatureOptionKey.NOISE_TYPE.value));
            if strcmp(stage.options.(FeatureOptionKey.NOISE_MODE.value), 'deterministic')
                feature_stamp = sprintf('%s_deterministic', feature_stamp);
                if ischarstr(stage.options.(FeatureOptionKey.NOISE_MAP.value)) && strcmp(stage.options.(FeatureOptionKey.NOISE_MAP.value), 'chebyshev')
                    feature_stamp = sprintf('%s_%s', feature_stamp, stage.options.(FeatureOptionKey.NOISE_MAP.value));
                end
            elseif ischarstr(stage.options.(FeatureOptionKey.DISTRIBUTION.value)) && ismember(stage.options.(FeatureOptionKey.DISTRIBUTION.value), {'gaussian', 'uniform'})
                feature_stamp = sprintf('%s_%s', feature_stamp, stage.options.(FeatureOptionKey.DISTRIBUTION.value));
            end
        case FeatureName.TRUNCATED.value
            % feature_name + significant_digits + (perturbed_trailing_digits if it is true)
            feature_stamp = sprintf('%s_%d', stage.name, stage.options.(FeatureOptionKey.SIGNIFICANT_DIGITS.value));
            if stage.options.(FeatureOptionKey.PERTURBED_TRAILING_DIGITS.value)
                feature_stamp = sprintf('%s_perturbed_trailing_digits', feature_stamp);
            end
        case FeatureName.LINEARLY_TRANSFORMED.value
            % feature_name + (rotated if it is true) + (condition_factor if it is not 0)
            feature_stamp = stage.name;
            if stage.options.(FeatureOptionKey.ROTATED.value)
                feature_stamp = sprintf('%s_rotated', feature_stamp);
            end
            if stage.options.(FeatureOptionKey.CONDITION_FACTOR.value) ~= 0
                feature_stamp = sprintf('%s_%g', feature_stamp, stage.options.(FeatureOptionKey.CONDITION_FACTOR.value));
            end
        case FeatureName.RANDOM_NAN.value
            % feature_name + nan_rate
            feature_stamp = sprintf('%s_%g', stage.name, stage.options.(FeatureOptionKey.NAN_RATE.value));
        case FeatureName.UNRELAXABLE_CONSTRAINTS.value
            % feature_name + (bounds if it is true) + (linear if it is true) + (nonlinear if it is true)
            feature_stamp = stage.name;
            if stage.options.(FeatureOptionKey.UNRELAXABLE_BOUNDS.value)
                feature_stamp = sprintf('%s_bounds', feature_stamp);
            end
            if stage.options.(FeatureOptionKey.UNRELAXABLE_LINEAR_CONSTRAINTS.value)
                feature_stamp = sprintf('%s_linear', feature_stamp);
            end
            if stage.options.(FeatureOptionKey.UNRELAXABLE_NONLINEAR_CONSTRAINTS.value)
                feature_stamp = sprintf('%s_nonlinear', feature_stamp);
            end
        case FeatureName.QUANTIZED.value
            % feature_name + mesh_size + (ground_truth if is_true it is true)
            feature_stamp = sprintf('%s_%g', stage.name, stage.options.(FeatureOptionKey.MESH_SIZE.value));
            if stage.options.(FeatureOptionKey.GROUND_TRUTH.value)
                feature_stamp = sprintf('%s_ground_truth', feature_stamp);
            end
        otherwise
            feature_stamp = stage.name;
    end
end
