function shown = namesForFigure(names)
%NAMESFORFIGURE The names of the solvers as they are given to the legends: escaped for LaTeX, or unchanged (see needsPlainText).
    shown = names;
    if ~needsPlainText(names)
        shown = cellfun(@escapeLatexText, names, 'UniformOutput', false);
    end
end
