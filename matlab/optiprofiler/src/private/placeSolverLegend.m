function placeSolverLegend(ax, n_solvers, default_location)
%PLACESOLVERLEGEND places the solver legend without hiding plotted curves.

    compact_threshold = 10;
    min_rows_per_column = 10;

    if n_solvers > compact_threshold
        n_cols = max(1, floor(n_solvers / min_rows_per_column));
        try
            lgd = legend(ax, 'Location', 'eastoutside', 'NumColumns', n_cols, 'Interpreter', 'latex');
        catch
            lgd = legend(ax, 'Location', 'eastoutside', 'Interpreter', 'latex');
        end
        if n_solvers <= 20
            lgd.FontSize = 8;
        elseif n_solvers <= 30
            lgd.FontSize = 7;
        else
            lgd.FontSize = 6;
        end
    else
        lgd = legend(ax, 'Location', chooseLegendLocation(ax, default_location), 'Interpreter', 'latex');
        fitLegendToPanel(ax, lgd);
    end
    if needsPlainText(get(lgd, 'String'))
        set(lgd, 'Interpreter', 'none');
    end
end


function fitLegendToPanel(ax, lgd)
%FITLEGENDTOPANEL writes the names of a legend inside a panel in the size of the tick labels, long names smaller.
%   MATLAB writes a legend at nine tenths of the font size of its axes, which made the names of
%   the solvers the smallest text of a page; they get the size of the tick labels. The width of
%   a text is not known before the figure is rendered, so it is estimated as 0.6 times the font
%   size for each character that a name shows (as for the names of a log-ratio profile), and 40
%   points are counted for the sample of the line and the frame. As in the Python package, a
%   legend that would take more than 65 % of the width of the panel is written smaller, down to
%   7 points, and at 7 points it may take the width of the panel. Names that are still too long
%   are written at 6 points at the least: a PDF file of MATLAB does not show LaTeX text of less
%   than about 4 points as the figure holds it (the frame of the legend then leaves the page).
%   A name that does not fit at 6 points is shown as its beginning and its end around three
%   dots. A font size given through plot_options is applied later and replaces this one.

    max_share = 0.65;
    comfortable_size = 7;
    smallest_size = 6;
    sample_width = 40;
    character_width = 0.6;
    try
        font_size = get(ax, 'FontSize');
        position = getpixelposition(ax);
        panel_width = position(3) * 72 / get(groot, 'ScreenPixelsPerInch');
        names = reshape(cellstr(get(lgd, 'String')), 1, []);
        [~, n_characters] = cellfun(@shortenNameForFigure, names, 'UniformOutput', false);
        longest = max([1, n_characters{:}]);
        if sample_width + character_width * longest * font_size > max_share * panel_width
            font_size = max((max_share * panel_width - sample_width) / (character_width * longest), min(font_size, comfortable_size));
            text_width = 0.96 * panel_width - sample_width;
            if character_width * longest * font_size > text_width
                font_size = max(text_width / (character_width * longest), min(font_size, smallest_size));
                room = floor(text_width / (character_width * font_size) + 1e-9);
                if longest > room
                    set(lgd, 'String', cellfun(@(name) shortenNameForFigure(name, room), names, 'UniformOutput', false));
                end
            end
        end
        set(lgd, 'FontSize', font_size);
    catch
        % A panel without any curve has no legend to size; the figure is drawn as before.
    end
end


function location = chooseLegendLocation(ax, default_location)
    targets = struct(...
        'northeast', [0.85, 0.85], ...
        'northwest', [0.15, 0.85], ...
        'southeast', [0.85, 0.15], ...
        'southwest', [0.15, 0.15]);
    locations = fieldnames(targets);

    x_all = [];
    y_all = [];
    children = findobj(ax, 'Type', 'Line');
    for i_child = 1:numel(children)
        x_norm = normalizeAxisValues(children(i_child).XData, ax.XLim, ax.XScale);
        y_norm = normalizeAxisValues(children(i_child).YData, ax.YLim, ax.YScale);
        n = min(numel(x_norm), numel(y_norm));
        if n > 0
            x_all = [x_all, x_norm(1:n)]; %#ok<AGROW>
            y_all = [y_all, y_norm(1:n)]; %#ok<AGROW>
        end
    end

    if isempty(x_all)
        location = default_location;
        return;
    end

    best_score = Inf;
    location = default_location;
    for i_loc = 1:numel(locations)
        loc = locations{i_loc};
        target = targets.(loc);
        distance2 = (x_all - target(1)).^2 + (y_all - target(2)).^2;
        score = sum(exp(-distance2 / 0.06));
        if score < best_score || (abs(score - best_score) < eps && strcmp(loc, default_location))
            best_score = score;
            location = loc;
        end
    end
end


function normalized = normalizeAxisValues(values, limits, axis_scale)
    values = double(values);
    limits = double(limits);
    finite_mask = isfinite(values);
    if strcmp(axis_scale, 'log')
        finite_mask = finite_mask & values > 0 & all(limits > 0);
        if ~any(finite_mask)
            normalized = [];
            return;
        end
        values = log10(values(finite_mask));
        limits = log10(limits);
    else
        values = values(finite_mask);
    end
    span = limits(2) - limits(1);
    if ~isfinite(span) || abs(span) < eps
        normalized = [];
        return;
    end
    normalized = (values - limits(1)) / span;
    normalized = min(max(normalized(isfinite(normalized)), 0), 1);
    normalized = normalized(:)';
end
