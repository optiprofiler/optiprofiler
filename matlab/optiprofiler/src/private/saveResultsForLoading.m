function saveResultsForLoading(file, results_plibs, limit)
%SAVERESULTSFORLOADING Save the results of an experiment, and make sure that they are in the file.
%   The default format of a MAT-file cannot hold a variable of 2 GB. MATLAB then writes the file
%   without the variable and only gives a warning. Such results are saved in version 7.3, smaller ones as
%   before. LIMIT is 2 GB unless a test gives another one.

    if nargin < 3, limit = 2^31; end
    information = whos('results_plibs');
    if information.bytes < limit
        % The warning about a variable that is too large is replaced by the check below.
        warning_state = warning('off', 'MATLAB:save:sizeTooBigForMATFile');
        restore = onCleanup(@() warning(warning_state));
        save(file, 'results_plibs');
        if ~isempty(whos('-file', file, 'results_plibs')), return; end
    end
    save(file, 'results_plibs', '-v7.3');
    if isempty(whos('-file', file, 'results_plibs'))
        error('OptiProfiler:SavedResultsMissing', 'The saved file does not contain the results.');
    end
end
