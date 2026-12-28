function drawFunMaxcvMeritHist(ax, y, solver_names, is_cum, problem_n, y_shift, n_eval, profile_options, show_xlabel)
%DRAWFUNMAXCVMERITHIST draws figures of histories of function values, maximum constraint violation, or merit function values.

    if nargin < 9
        show_xlabel = true;
    end

    line_colors = profile_options.(ProfileOptionKey.LINE_COLORS.value);
    line_styles = profile_options.(ProfileOptionKey.LINE_STYLES.value);
    line_widths = profile_options.(ProfileOptionKey.LINE_WIDTHS.value);

    [x_indices, y_values_m, y_values_l, y_values_u, n_runs] = ...
        prepareHistoryPlotData(y, is_cum, y_shift, n_eval, profile_options);
    n_solvers = size(y, 1);

    xl_lim = 1 / (problem_n + 1);
    xr_lim = 1 / (problem_n + 1);
    is_log_scale = false;

    hold(ax, 'on');
    for i_solver = 1:n_solvers
        % Truncate the histories according to the function evaluations of each solver.
        i_x = x_indices{i_solver};
        i_y_mean = y_values_m{i_solver};
        i_y_lower = y_values_l{i_solver};
        i_y_upper = y_values_u{i_solver};
        i_eval = length(i_x);
        if i_eval == 0
            continue;
        end
        x = i_x / (problem_n + 1);
        xr_lim = max(xr_lim, x(end));

        color = line_colors(mod(i_solver - 1, size(line_colors, 1)) + 1, :);
        line_style = line_styles{mod(i_solver - 1, size(line_styles, 2)) + 1};
        line_width = line_widths(mod(i_solver - 1, length(line_widths)) + 1);

        if n_runs > 1 && i_eval > 1
            fill(ax, [x, fliplr(x)], [i_y_lower, fliplr(i_y_upper)], color, 'FaceAlpha', 0.2, 'EdgeAlpha', 0, 'HandleVisibility', 'off');
        end
        if i_eval == 1
            plot(ax, x, i_y_mean, 'o', 'Color', color, 'DisplayName', solver_names{i_solver});
        elseif i_eval > 1
            plot(ax, x, i_y_mean, line_style, 'Color', color, 'LineWidth', line_width, 'DisplayName', solver_names{i_solver});
        end
        if any(i_y_mean) && any(diff(i_y_mean))
            is_log_scale = true;
        end
    end

    % When the function values are not all zero and there is at least some change in the function values, use log scale for the y-axis.
    if is_log_scale
        set(ax, 'YScale', 'log', 'TickLabelInterpreter', 'latex');
        shown = [y_values_m{:}, y_values_l{:}, y_values_u{:}];
        positive = shown(shown > 0);
        if ~isempty(positive)
            log_low = log10(min(positive));
            log_high = log10(max(positive));
            means = [y_values_m{:}];
            means = means(means > 0);
            if ~isempty(means)
                % The panel shows the curves; an error band may leave it below. When the values are
                % shifted, the lowest edge of the band is mapped to about machine epsilon: an axis
                % that reached it had 16 decades, with all the curves in the uppermost ones.
                log_low = max(log_low, log10(min(means)) - 1);
            end
            margin = max(0.05 * (log_high - log_low), 0.05);
            % Explicit representable limits avoid overflow/underflow in
            % automatic logarithmic margins. No floor is applied to data.
            smallest = realmin * eps;
            low = max(smallest, 10 ^ max(log10(smallest), log_low - margin));
            high = 10 ^ min(102, log_high + margin);
            set(ax, 'YLim', [low, high]);
            first = ceil(log10(low));
            last = floor(log10(high));
            if log_low < -250 || log_high - log_low > 200
                step = max(1, ceil((last - first) / 8));
                set(ax, 'YTick', 10 .^ (first:step:last), 'YMinorTick', 'off');
            elseif last - first >= 2
                % Left to itself, MATLAB labels as few as one or two decades of such an axis (every
                % tenth decade of a history that falls from 1e3 to 1e-16), which is too few to read
                % a value from it. The decades to label are chosen here: all of them up to seven,
                % otherwise every second, third, ... so that about six are labelled. These are
                % the decades whose exponent is a multiple of the step, so that 10^0 is one of
                % them whenever it lies on the axis.
                step = max(1, ceil((last - first) / 6));
                set(ax, 'YTick', 10 .^ (step * ceil(first / step):step:last));
                if step > 1
                    set(ax, 'YMinorTick', 'off');
                end
            else
                % At most two decades lie on such an axis, and MATLAB labels nothing else (one
                % label, 10^0, on an axis from 0.1 to 6). The values 1, 2 and 5 of each decade are
                % labelled instead when at least three of them lie on the axis; a narrower axis
                % keeps the ticks of MATLAB, which are then not decades.
                [ticks, tick_labels] = oneTwoFiveTicks(low, high);
                if numel(ticks) >= 3
                    set(ax, 'YTick', ticks, 'YTickLabel', tick_labels);
                end
            end
        end
    end

    box(ax, 'on');
    hold(ax, 'off');
    if abs(xl_lim - xr_lim) < eps
        % A single evaluation lies in the middle of the axis. (An axis of the width eps had labels like
        % 0.499999999999995.)
        xl_lim = 0.5 / (problem_n + 1);
        xr_lim = 1.5 / (problem_n + 1);
    end
    set(ax, 'FontSize', 9);
    set(ax, 'XLim', [xl_lim, xr_lim]);
    if show_xlabel
        x_label = xlabel(ax, profile_options.(ProfileOptionKey.XLABEL_DATA_PROFILE.value), 'Interpreter', 'latex', 'FontSize', 10);
        set(x_label, 'Units', 'normalized', 'Position', [0.5, -0.10, 0], 'VerticalAlignment', 'top');
    else
        xlabel(ax, '');
    end
    placeSolverLegend(ax, n_solvers, 'northeast');

end

function [ticks, labels] = oneTwoFiveTicks(low, high)
    % The values 1, 2 and 5 times a power of ten between two positive limits, in increasing
    % order, and their labels in LaTeX: plain numbers when all of them are between 0.001 and
    % 10000, otherwise a multiple of a power of ten.
    decades = floor(log10(low)):ceil(log10(high));
    mantissas = repmat([1; 2; 5], 1, numel(decades));
    exponents = repmat(decades, 3, 1);
    values = mantissas .* 10 .^ exponents;
    on_axis = values >= low & values <= high;
    ticks = reshape(values(on_axis), 1, []);
    mantissas = mantissas(on_axis);
    exponents = exponents(on_axis);
    plain = all(ticks >= 1e-3 & ticks <= 1e4);
    labels = cell(1, numel(ticks));
    for i = 1:numel(ticks)
        if plain
            labels{i} = sprintf('$%g$', ticks(i));
        elseif mantissas(i) == 1
            labels{i} = sprintf('$10^{%d}$', exponents(i));
        else
            labels{i} = sprintf('$%d \\times 10^{%d}$', mantissas(i), exponents(i));
        end
    end
end
