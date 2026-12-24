function drawLogRatioProfiles(ax, x, y, ratio_max, n_solvers_equal, solver_names, profile_options)
%DRAWLOGRATIOPROFILES draws log-ratio profiles.

    n_problems = length(x);
    if ~isfinite(ratio_max) || ratio_max <= 0
        ratio_max = 1;
    end
    n_below = sum(y < 0) - n_solvers_equal;
    n_above = sum(y > 0) - n_solvers_equal;

    hold(ax, 'on');
    % Draw the log-ratio profiles.
    if n_solvers_equal > 0
        bar(ax, x(1:n_solvers_equal), y(1:n_solvers_equal), 'FaceColor', profile_options.(ProfileOptionKey.BAR_COLORS.value)(1, :), 'LineWidth', 1.5, 'LineStyle', 'None', 'FaceAlpha', 0.5);
        bar(ax, x(end - n_solvers_equal + 1:end), y(end - n_solvers_equal + 1:end), 'FaceColor', profile_options.(ProfileOptionKey.BAR_COLORS.value)(mod(1, size(profile_options.(ProfileOptionKey.BAR_COLORS.value), 1)) + 1, :), 'LineWidth', 1.5, 'LineStyle', 'None', 'FaceAlpha', 0.5);
    end
    if n_below > 0
        bar(ax, x(n_solvers_equal + 1:n_solvers_equal + n_below), y(n_solvers_equal + 1:n_solvers_equal + n_below), 'FaceColor', profile_options.(ProfileOptionKey.BAR_COLORS.value)(1, :), 'LineWidth', 1.5, 'LineStyle', 'None');
    end
    if n_above > 0
        bar(ax, x(end - n_solvers_equal - n_above + 1:end - n_solvers_equal), y(end - n_solvers_equal - n_above + 1:end - n_solvers_equal), 'FaceColor', profile_options.(ProfileOptionKey.BAR_COLORS.value)(mod(1, size(profile_options.(ProfileOptionKey.BAR_COLORS.value), 1)) + 1, :), 'LineWidth', 1.5, 'LineStyle', 'None');
    end
    % The names of the two solvers mark the two halves of the panel: a bar that goes down is a
    % problem on which the first solver needs less work, a bar that goes up one on which the
    % second does. The bars are sorted, so the longest ones that go down are on the left and the
    % longest ones that go up are on the right; the name of the first solver is therefore written
    % in the lower right corner and that of the second in the upper left corner, where it covers
    % the fewest bars. A white background keeps a name readable when bars do reach its corner, and
    % a long name is written smaller. The names come escaped for LaTeX (see drawProfiles), as in the
    % legends of the other profiles, and are written with the same interpreter and font.
    interpreter = 'latex';
    if needsPlainText(solver_names), interpreter = 'none'; end
    label_1 = text(ax, 0.97, 0.04, solver_names{1}, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'FontSize', 24, 'BackgroundColor', 'w', 'Margin', 1, 'Interpreter', interpreter);
    label_2 = text(ax, 0.03, 0.96, solver_names{2}, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', 24, 'BackgroundColor', 'w', 'Margin', 1, 'Interpreter', interpreter);
    fitLabelToPanel(ax, label_1);
    fitLabelToPanel(ax, label_2);
    xticks(ax, []);
    xlim(ax, [0.5, n_problems + 0.5]);
    yyaxis(ax, 'right');
    set(ax, 'YTickLabel', []);
    yyaxis(ax, 'left');
    ylim(ax, [-1.1 * ratio_max, 1.1 * ratio_max]);
    linkprop([ax.XAxis; ax.YAxis],'color');
    linkprop([ax.YAxis(1), ax.YAxis(2)],{'Limits','TickValues'});
    box(ax,'on');
    hold(ax, 'off');
end

function fitLabelToPanel(ax, label)
%FITLABELTOPANEL writes a solver name that would be wider than its panel in a smaller font.
%   The width of a text is not known before the figure is rendered, so it is estimated as 0.6
%   times the font size for each character that the name shows. The size is reduced from 24
%   points so that the name takes at most nine tenths of the width of the panel, down to 6
%   points (a PDF file of MATLAB does not show smaller LaTeX text as the figure holds it). A
%   name that does not fit at 6 points is shown as its beginning and its end around three dots.

    try
        position = getpixelposition(ax);
        panel_width = position(3) * 72 / get(groot, 'ScreenPixelsPerInch');
    catch
        return;
    end
    lines = cellstr(get(label, 'String'));
    name = lines{1};
    [~, n_characters] = shortenNameForFigure(name);
    font_size = min(24, max(6, 0.9 * panel_width / (0.6 * max(n_characters, 1))));
    room = floor(0.9 * panel_width / (0.6 * font_size) + 1e-9);
    if n_characters > room
        set(label, 'String', shortenNameForFigure(name, room));
    end
    set(label, 'FontSize', font_size);
end
