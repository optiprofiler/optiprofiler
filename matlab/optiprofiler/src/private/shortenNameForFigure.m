function [shown, n_shown] = shortenNameForFigure(name, max_characters)
%SHORTENNAMEFORFIGURE returns the name of a solver as a figure can show it, and the number of characters that it shows.
%   A name is counted and cut by the characters that it shows: a name escaped for LaTeX (see
%   escapeLatexText) writes some characters as several ('\_' for an underscore).
%
%   [shown, n_shown] = shortenNameForFigure(name) returns the name itself.
%   [shown, n_shown] = shortenNameForFigure(name, max_characters) returns a name that shows more
%   than max_characters characters as its beginning and its end around three dots, max_characters
%   characters in all. The files of an experiment keep the whole name.

    shown = char(name);
    shown = reshape(shown, 1, []);
    units = regexp(shown, '\\textbackslash\{\}|\\[\^~]\{\}|\\[_#%&$\{\}]|.', 'match');
    n_shown = numel(units);
    if nargin < 2 || n_shown <= max_characters
        return;
    end
    n_kept = max(max_characters - 3, 2);
    n_first = ceil(n_kept / 2);
    n_last = n_kept - n_first;
    shown = [strjoin(units(1:n_first), ''), '...', strjoin(units(n_shown - n_last + 1:n_shown), '')];
    n_shown = n_kept + 3;
end
