function file_names = distinctHistoryFileNames(problem_names)
%DISTINCTHISTORYFILENAMES The history plots whose file name needs a checksum.
% A map from problem name to file name. Two problems of a library can be left
% with the same file name ('P.1' and 'P1', or two Chinese names), and one would
% overwrite the plots of the other. Names that differ in the case of a letter
% only are the same file on Windows and macOS. The same rule as in Python.
    file_names = containers.Map('KeyType', 'char', 'ValueType', 'char');
    problem_names = unique(cellfun(@char, reshape(problem_names, 1, []), 'UniformOutput', false), 'stable');
    if isempty(problem_names), return; end
    plain = lower(cellfun(@(name) optiprofiler_internal.historyPdfFileName(name), problem_names, 'UniformOutput', false));
    for i = 1:numel(problem_names)
        if sum(strcmp(plain, plain{i})) > 1
            file_names(problem_names{i}) = optiprofiler_internal.historyPdfFileName(problem_names{i}, true);
        end
    end
end
