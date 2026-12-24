function message = unselectedNamesMessage(names, n_given, source)
%UNSELECTEDNAMESMESSAGE The warning about names of the option problem_names that select no problem.
%   The same text as Python's unselected_names_message.
    if nargin < 3, source = 'any selected problem library offers with'; end
    shown = strjoin(names(1:min(10, numel(names))), ', ');
    if numel(names) > 10, shown = sprintf('%s and %d more', shown, numel(names) - 10); end
    verb = 'are';
    if isscalar(names), verb = 'is'; end
    message = sprintf(['%d of the %d names given by the option problem_names %s not among the problems that %s the other ' ...
        'options of this call: %s. Check the spelling; ptype, mindim, maxdim and the options about the numbers of ' ...
        'constraints apply to named problems too.'], numel(names), n_given, verb, source, shown);
end
