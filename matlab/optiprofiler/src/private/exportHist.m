function [status, presentation] = exportHist(problem_name, problem_type, problem_dim, solver_names, solvers_success, fun_history, maxcv_history, fun_inits, maxcv_inits, n_eval, profile_options, path_hist_plots)
    status = 'not_applicable';
    presentation = {};
    if profile_options.(ProfileOptionKey.SCORE_ONLY.value) || all(~solvers_success(:))
        return;
    end

    try
        merit_fun = profile_options.(ProfileOptionKey.MERIT_FUN.value);
        try
            merit_history = meritFunCompute(merit_fun, fun_history, maxcv_history, maxcv_inits, 'single');
            merit_inits = meritFunCompute(merit_fun, fun_inits, maxcv_inits, maxcv_inits);
        catch
            error("MATLAB:solveOneProblem:merit_fun_error", "Error occurred while calculating the merit values. Please check the merit function.");
        end
        if nargout > 1
            % The original plotting path evaluates custom merit independently
            % of scoring. Observe THESE values: calling merit again, or using
            % scoring's values, would be wrong for a stateful callback.
            retained = struct('problem_type',problem_type,'problem_dim',problem_dim, ...
                'fun_history',fun_history,'maxcv_history',maxcv_history,'merit_history',merit_history, ...
                'fun_inits',fun_inits,'maxcv_inits',maxcv_inits,'merit_inits',merit_inits,'n_eval',n_eval);
            try
                presentation = prepareEvalReportHistory(retained,profile_options);
            catch cause
                presentation = {struct('preparation_error',cause.identifier)};
            end
        end

        warning_state = warning;
        warning('off');
        warning_cleanup = onCleanup(@() warning(warning_state));
        if strcmp(problem_type, 'u')
            n_cols = 1;
        else
            n_cols = 3;
        end
        [~, default_width, default_height] = profileFigurePosition();
        summary_profile_width = default_width + summaryLegendExtraWidth(numel(solver_names), default_width, solver_names);

        if isfield(profile_options, 'history_file_names') && isKey(profile_options.history_file_names, char(problem_name))
            % Another problem of the library would have the same file name.
            pdf_hist_file_name = profile_options.history_file_names(char(problem_name));
        else
            pdf_hist_file_name = optiprofiler_internal.historyPdfFileName(problem_name);
        end
        pdf_summary = fullfile(path_hist_plots, pdf_hist_file_name);
        processed_solver_names = namesForFigure(solver_names);

        raw_path = fullfile(path_hist_plots, 'raw');
        cummin_path = fullfile(path_hist_plots, 'cummin');
        if ~exist(raw_path, 'dir')
            mkdir(raw_path);
        end
        if ~exist(cummin_path, 'dir')
            mkdir(cummin_path);
        end

        histories = {fun_history}; inits = {fun_inits}; labels = {'Objective'};
        if ~strcmp(problem_type, 'u')
            histories = {fun_history, maxcv_history, merit_history};
            inits = {fun_inits, maxcv_inits, merit_inits};
            labels = {'Objective', 'Maximum constraint violation', 'Merit'};
        end
        files={pdf_summary,fullfile(raw_path,pdf_hist_file_name),fullfile(cummin_path,pdf_hist_file_name)};
        modes={'combined','raw','cummin'};
        native_graphics=hasNativeGraphics();
        used_fallback=false;
        for i=1:numel(modes)
            if native_graphics
                try
                    exportHistoryFigure(files{i}, modes{i}, problem_name, problem_type, problem_dim, processed_solver_names, ...
                        fun_history, maxcv_history, merit_history, fun_inits, maxcv_inits, merit_inits, n_eval, ...
                        profile_options, n_cols, default_width, default_height, summary_profile_width);
                    continue;
                catch cause
                    % A working figure probe does not guarantee that a later
                    % renderer or PDF exporter works. Only this native block
                    % falls back; merit-computation failures remain failures.
                    printOptiProfilerMessage('WARNING', sprintf('History rendering failed; using SVG fallback: %s',cause.message));
                end
            end
            used_fallback=true;
            if i == 1 && isfield(profile_options,'plot_options') && ~isempty(fieldnames(profile_options.plot_options))
                printOptiProfilerMessage('WARNING', ...
                    'Portable SVG histories use their own style; native plot_options were not applied.');
            end
            exportPortableHistory(strrep(files{i},'.pdf','.svg'),modes{i},problem_name,problem_dim, ...
                solver_names,histories,inits,n_eval,labels,profile_options);
        end
        clear warning_cleanup;
        if used_fallback
            status = 'partial';
        else
            status = 'completed';
        end
    catch Exception
        status = 'failed';
        % A failed fallback is still a missing artifact. Silent mode suppresses
        % progress, not this actionable failure (including merit diagnostics).
        printOptiProfilerMessage('WARNING', sprintf('An error occurred while plotting the history plots of the problem %s: %s', problem_name, shortenMessageForLog(Exception.message)));
    end
end

function exportHistoryFigure(pdf_file, mode, problem_name, problem_type, problem_dim, solver_names, ...
    fun_history, maxcv_history, merit_history, fun_inits, maxcv_inits, merit_inits, n_eval, ...
    profile_options, n_cols, default_width, default_height, summary_profile_width)

    switch mode
        case 'combined'
            is_cum_rows = [false, true];
        case 'raw'
            is_cum_rows = false;
        case 'cummin'
            is_cum_rows = true;
        otherwise
            error("MATLAB:exportHist:unknownMode", "Unknown history plot mode: %s.", mode);
    end

    n_rows = numel(is_cum_rows);
    fig_summary = figure('Units', 'pixels', 'Position', profileFigurePosition(n_cols * summary_profile_width, n_rows * default_height), 'visible', 'off');
    % The export watchdog may already have deleted the figure.
    fig_cleanup = onCleanup(@() closeIfValid(fig_summary));
    T_summary = tiledlayout(fig_summary, n_rows, 1, 'Padding', 'compact', 'TileSpacing', 'compact');
    F_title = escapeLatexText(profile_options.(ProfileOptionKey.FEATURE_STAMP.value));
    P_title = escapeLatexText(problem_name);
    T_title = ['Solving ', latexQuoteText(P_title), ' with ', latexQuoteText(F_title), ' feature'];
    interpreter = 'latex';
    if needsPlainText(problem_name)
        interpreter = 'none';
        T_title = ['Solving "', char(problem_name), '" with "', char(profile_options.(ProfileOptionKey.FEATURE_STAMP.value)), '" feature'];
    end
    title_fontsize = min(10, 1.2 * default_width / max(length(T_title), 1));
    title_obj = title(T_summary, T_title, 'Interpreter', interpreter, 'FontSize', title_fontsize);
    set(title_obj, 'Interpreter', interpreter);

    t_summary = gobjects(n_rows, 1);
    axs_summary = gobjects(n_rows * n_cols, 1);
    i_axs = 0;
    for i = 1:n_rows
        t_summary(i) = tiledlayout(T_summary, 1, n_cols, 'Padding', 'compact', 'TileSpacing', 'compact');
        t_summary(i).Layout.Tile = i;
        for j = 1:n_cols
            i_axs = i_axs + 1;
            axs_summary(i_axs) = nexttile(t_summary(i));
        end
    end
    for i = 1:n_rows
        row_start = (i - 1) * n_cols + 1;
        if strcmp(problem_type, 'u')
            cell_axs_summary = {axs_summary(row_start)};
        else
            cell_axs_summary = {axs_summary(row_start), axs_summary(row_start + 1), axs_summary(row_start + 2)};
        end
        show_xlabel = i == n_rows;
        drawHist(fun_history, maxcv_history, merit_history, fun_inits, maxcv_inits, merit_inits, solver_names, cell_axs_summary, is_cum_rows(i), problem_type, problem_dim, n_eval, profile_options, default_height, show_xlabel);
    end

    % Figure callbacks may change TMPDIR after the initial capability query.
    % Re-check at export so the caller can use its existing SVG fallback.
    assert(hasNativeGraphics(), 'OptiProfiler:NativeGraphicsUnavailable', ...
        'Native export is not safe in the current graphics environment.');
    applyPlotOptions(fig_summary,profile_options);
    exportGraphicsBounded(fig_summary, pdf_file, 'ContentType', 'vector');
    clear fig_cleanup;
end

function closeIfValid(fig)
    if isgraphics(fig)
        close(fig);
    end
end
