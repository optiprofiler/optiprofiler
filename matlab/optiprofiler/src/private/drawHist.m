function drawHist(fun_histories, maxcv_histories, merit_histories, fun_inits, maxcv_inits, merit_inits, solver_names, cell_axs_summary, is_cum, ptype, problem_n, n_eval, profile_options, default_height, show_xlabel)
%DRAWHIST draws the history plots of the function values, the maximum constraint violation, and the merit function values.

    if nargin < 15
        show_xlabel = true;
    end

    % Keep display protection, but leave its diagnostics in report metadata
    % rather than placing text over history curves and solver legends.
    fun_histories = processHistYaxes(fun_histories, fun_inits);
    maxcv_histories = processHistYaxes(maxcv_histories, maxcv_inits);
    merit_histories = processHistYaxes(merit_histories, merit_inits);
    
    % Define the shift of the y-axis. Shift the y-axis if there is value that is too close to zero.
    y_shift_fun = computeHistoryYShift(fun_histories, profile_options);

    % First, draw the histories of function values.
    drawFunMaxcvMeritHist(cell_axs_summary{1}, fun_histories, solver_names, is_cum, problem_n, y_shift_fun, n_eval, profile_options, show_xlabel);
    [~, formatted_fun_shift] = formatFloatScientificLatex(y_shift_fun, 3);

    % All the labels of a page have one font size, the one with which the longest label that the
    % page can have is not longer than a panel is high. (A size for each label, counted from its
    % text with the LaTeX markup of the shift, drew the labels of the middle panels much smaller.)
    if strcmp(ptype, 'u')
        longest_label = 'Cumulative minimum of function values';
    else
        longest_label = 'Cumulative minimum of maximum constraint violations';
    end
    label_fontsize = min(10, 1.5 * default_height / length(longest_label));

    if is_cum
        setHistYLabel(cell_axs_summary{1}, 'Cumulative minimum of function values', y_shift_fun, formatted_fun_shift, label_fontsize);
    else
        setHistYLabel(cell_axs_summary{1}, 'Function values', y_shift_fun, formatted_fun_shift, label_fontsize);
    end

    % If the problem is unconstrained, do not draw the histories of maximum constraint violations and merit function values.
    if strcmp(ptype, 'u')
        return;
    end

    % Do the same for the maximum constraint violations and the merit function values.
    y_shift_maxcv = computeHistoryYShift(maxcv_histories, profile_options);
    y_shift_merit = computeHistoryYShift(merit_histories, profile_options);

    % Second, draw the histories of maximum constraint violations and merit function values.
    drawFunMaxcvMeritHist(cell_axs_summary{2}, maxcv_histories, solver_names, is_cum, problem_n, y_shift_maxcv, n_eval, profile_options, show_xlabel);
    [~, formatted_maxcv_shift] = formatFloatScientificLatex(y_shift_maxcv, 3);
    drawFunMaxcvMeritHist(cell_axs_summary{3}, merit_histories, solver_names, is_cum, problem_n, y_shift_merit, n_eval, profile_options, show_xlabel);
    [~, formatted_merit_shift] = formatFloatScientificLatex(y_shift_merit, 3);

    if is_cum
        setHistYLabel(cell_axs_summary{2}, 'Cumulative minimum of maximum constraint violations', y_shift_maxcv, formatted_maxcv_shift, label_fontsize);
        setHistYLabel(cell_axs_summary{3}, 'Cumulative minimum of merit function values', y_shift_merit, formatted_merit_shift, label_fontsize);
    else
        setHistYLabel(cell_axs_summary{2}, 'Maximum constraint violations', y_shift_maxcv, formatted_maxcv_shift, label_fontsize);
        setHistYLabel(cell_axs_summary{3}, 'Merit function values', y_shift_merit, formatted_merit_shift, label_fontsize);
    end

end

function setHistYLabel(ax, base_label, y_shift, formatted_shift, label_fontsize)
%SETHISTYLABEL labels the y-axis; the note about a shift of the values is a second line of the label.

    if y_shift > 0
        label = {base_label, ['shifted up by $', formatted_shift, '$']};
    else
        label = base_label;
    end
    ylabel(ax, label, 'Interpreter', 'latex', 'FontSize', label_fontsize);
end
