function plain = needsPlainText(texts)
%NEEDSPLAINTEXT Whether one of the texts has letters that MATLAB's LaTeX interpreter cannot draw.
%   It draws no letter outside ASCII, such as a Greek or a Chinese one: a solver with such a name
%   had an empty entry in the legends, without a warning. The names of a figure are then
%   written as they are, without an interpreter.
    texts = cellstr(texts);
    plain = any(cellfun(@(text) any(double(char(text)) > 126), texts(:)));
end
