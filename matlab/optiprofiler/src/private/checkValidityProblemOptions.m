function problem_options = checkValidityProblemOptions(problem_options, profile_options)
%CHECKVALIDITYCUTESTOPTIONS Check the validity of the options in cuteset_options

    % Validate problem_options.plibs through the explicit MATLAB registry.
    if isfield(problem_options, ProblemOptionKey.PLIBS.value)
        [problem_options.(ProblemOptionKey.PLIBS.value), valid] = nameList(problem_options.(ProblemOptionKey.PLIBS.value));
        if ~valid || isempty(problem_options.(ProblemOptionKey.PLIBS.value))
            error("MATLAB:checkValidityProblemOptions:plibsNotValid", ...
                "The option `plibs` should be a nonempty cell array of strings or chars, or a string array.");
        end
        problem_options.(ProblemOptionKey.PLIBS.value) = lower(problem_options.(ProblemOptionKey.PLIBS.value));
        % A library listed twice would be solved twice, and its problems counted twice.
        plibs = problem_options.(ProblemOptionKey.PLIBS.value);
        [~, first] = unique(plibs, 'stable');
        repeated = unique(plibs(setdiff(1:numel(plibs), first)), 'stable');
        if ~isempty(repeated)
            error("MATLAB:checkValidityProblemOptions:plibsNotUnique", ...
                "The option `plibs` must list each problem library once, but the following libraries are given more than once: %s.", strjoin(reshape(repeated, 1, []), ', '));
        end

        % Saved results can be labeled by any known library on every OS;
        % live resolution also checks the library's declared platforms.
        is_loading = isfield(profile_options, ProfileOptionKey.LOAD.value) && ...
            ~isempty(profile_options.(ProfileOptionKey.LOAD.value));

        for i_plib = 1:numel(problem_options.(ProblemOptionKey.PLIBS.value))
            plib = problem_options.(ProblemOptionKey.PLIBS.value){i_plib};
            try
                if is_loading
                    if ~isKnownProblemLibrary(plib)
                        error("MATLAB:resolveProblemLibrary:notRegistered", ...
                            "Problem library '%s' is not registered.", plib);
                    end
                else
                    resolveProblemLibrary(plib);
                end
            catch ME
                error("MATLAB:checkValidityProblemOptions:plibsNotValid", ...
                    "Problem library '%s' is unavailable or invalid: %s", ...
                    plib, ME.message);
            end
        end
    end


    % Judge whether problem_options.ptype is among all possible problem types.
    if isfield(problem_options, ProblemOptionKey.PTYPE.value)
        if ~ischarstr(problem_options.(ProblemOptionKey.PTYPE.value))
            error("MATLAB:checkValidityProblemOptions:ptypeNotcharstr", "The option `ptype` should be a char or a string.");
        else
            % Convert to lower case CHAR.
            problem_options.(ProblemOptionKey.PTYPE.value) = lower(char(problem_options.(ProblemOptionKey.PTYPE.value)));
            % No type selects no problem.
            if isempty(problem_options.(ProblemOptionKey.PTYPE.value))
                error("MATLAB:checkValidityProblemOptions:ptypeEmpty", "The option `ptype` cannot be empty; it holds one or more of the letters 'u', 'b', 'l', 'n'.");
            end
            % Check whether the problem type belongs to four types ('u', 'b', 'l', 'n') and their combinations.
            if ~all(ismember(problem_options.(ProblemOptionKey.PTYPE.value), 'ubln'))
                error("MATLAB:checkValidityProblemOptions:ptypeNotubln", "The option `ptype` should be a string containing only 'u', 'b', 'l', 'n'.");
            end
        end
    end


    % The bounds of the selection are compared with each other and with the sizes of the problems
    % as doubles, whatever numeric class the user chose for them (int8(2), single(2), ...): MATLAB
    % does not compare an int8 with a single. The checks below then see the same numbers.
    bounds = {ProblemOptionKey.MINDIM.value, ProblemOptionKey.MAXDIM.value, ProblemOptionKey.MINB.value, ProblemOptionKey.MAXB.value, ...
        ProblemOptionKey.MINLCON.value, ProblemOptionKey.MAXLCON.value, ProblemOptionKey.MINNLCON.value, ProblemOptionKey.MAXNLCON.value, ...
        ProblemOptionKey.MINCON.value, ProblemOptionKey.MAXCON.value};
    for i_bound = 1:numel(bounds)
        if isfield(problem_options, bounds{i_bound}) && isnumeric(problem_options.(bounds{i_bound})) && isreal(problem_options.(bounds{i_bound}))
            problem_options.(bounds{i_bound}) = double(problem_options.(bounds{i_bound}));
        end
    end


    % Judge whether problem_options.mindim is a finite integer greater or equal to 1.
    if isfield(problem_options, ProblemOptionKey.MINDIM.value)
        if ~isintegerscalar(problem_options.(ProblemOptionKey.MINDIM.value)) || problem_options.(ProblemOptionKey.MINDIM.value) < 1
            error("MATLAB:checkValidityProblemOptions:mindimNotValid", "The option of `mindim` should be a integer greater or equal to 1.");
        end
    end
    % Judge whether problem_options.maxdim is an integer greater or equal to 1, or equal to positive Inf.
    if isfield(problem_options, ProblemOptionKey.MAXDIM.value)
        value = problem_options.(ProblemOptionKey.MAXDIM.value);
        if ~(isintegerscalar(value) && value >= 1) && ~(isrealscalar(value) && isinf(value) && value > 0)
            error("MATLAB:checkValidityProblemOptions:maxdimNotValid", "The option `maxdim` should be a integer greater or equal to 1, or equal to Inf.");
        end
    end
    % Judge whether problem_options.mindim is smaller or equal to problem_options.maxdim.
    if isfield(problem_options, ProblemOptionKey.MINDIM.value) && isfield(problem_options, ProblemOptionKey.MAXDIM.value)
        if problem_options.(ProblemOptionKey.MINDIM.value) > problem_options.(ProblemOptionKey.MAXDIM.value)
            error("MATLAB:checkValidityProblemOptions:maxdimSmallerThanmindim", "The option `mindim` should be smaller or equal to `maxdim`.");
        end
    end


    % Judge whether problem_options.minb is a finite integer greater or equal to 0.
    if isfield(problem_options, ProblemOptionKey.MINB.value)
        if ~isintegerscalar(problem_options.(ProblemOptionKey.MINB.value)) || problem_options.(ProblemOptionKey.MINB.value) < 0
            error("MATLAB:checkValidityProblemOptions:minbNotValid", "The option `minb` should be a integer greater or equal to 0.");
        end
    end
    % Judge whether problem_options.maxb is an integer greater or equal to 0, or equal to positive Inf.
    if isfield(problem_options, ProblemOptionKey.MAXB.value)
        value = problem_options.(ProblemOptionKey.MAXB.value);
        if ~(isintegerscalar(value) && value >= 0) && ~(isrealscalar(value) && isinf(value) && value > 0)
            error("MATLAB:checkValidityProblemOptions:maxbNotValid", "The option `maxb` should be a integer greater or equal to 0, or equal to Inf.");
        end
    end
    % Judge whether problem_options.minb is smaller or equal to problem_options.maxb.
    if isfield(problem_options, ProblemOptionKey.MINB.value) && isfield(problem_options, ProblemOptionKey.MAXB.value)
        if problem_options.(ProblemOptionKey.MINB.value) > problem_options.(ProblemOptionKey.MAXB.value)
            error("MATLAB:checkValidityProblemOptions:maxbSmallerThanminb", "The option `minb` should be smaller or equal to `maxb`.");
        end
    end


    % Judge whether problem_options.minlcon is a finite integer greater or equal to 0.
    if isfield(problem_options, ProblemOptionKey.MINLCON.value)
        if ~isintegerscalar(problem_options.(ProblemOptionKey.MINLCON.value)) || problem_options.(ProblemOptionKey.MINLCON.value) < 0
            error("MATLAB:checkValidityProblemOptions:minlconNotValid", "The option `minlcon` should be a integer greater or equal to 0.");
        end
    end
    % Judge whether problem_options.maxlcon is an integer greater or equal to 0, or equal to positive Inf.
    if isfield(problem_options, ProblemOptionKey.MAXLCON.value)
        value = problem_options.(ProblemOptionKey.MAXLCON.value);
        if ~(isintegerscalar(value) && value >= 0) && ~(isrealscalar(value) && isinf(value) && value > 0)
            error("MATLAB:checkValidityProblemOptions:maxlconNotValid", "The option `maxlcon` should be a integer greater or equal to 0, or equal to Inf.");
        end
    end
    % Judge whether problem_options.minlcon is smaller or equal to problem_options.maxlcon.
    if isfield(problem_options, ProblemOptionKey.MINLCON.value) && isfield(problem_options, ProblemOptionKey.MAXLCON.value)
        if problem_options.(ProblemOptionKey.MINLCON.value) > problem_options.(ProblemOptionKey.MAXLCON.value)
            error("MATLAB:checkValidityProblemOptions:maxlconSmallerThanminlcon", "The option `minlcon` should be smaller or equal to `maxlcon`.");
        end
    end


    % Judge whether problem_options.minnlcon is a finite integer greater or equal to 0.
    if isfield(problem_options, ProblemOptionKey.MINNLCON.value)
        if ~isintegerscalar(problem_options.(ProblemOptionKey.MINNLCON.value)) || problem_options.(ProblemOptionKey.MINNLCON.value) < 0
            error("MATLAB:checkValidityProblemOptions:minnlconNotValid", "The option `minnlcon` should be a integer greater or equal to 0.");
        end
    end
    % Judge whether problem_options.maxnlcon is an integer greater or equal to 0, or equal to positive Inf.
    if isfield(problem_options, ProblemOptionKey.MAXNLCON.value)
        value = problem_options.(ProblemOptionKey.MAXNLCON.value);
        if ~(isintegerscalar(value) && value >= 0) && ~(isrealscalar(value) && isinf(value) && value > 0)
            error("MATLAB:checkValidityProblemOptions:maxnlconNotValid", "The option `maxnlcon` should be a integer greater or equal to 0, or equal to Inf.");
        end
    end
    % Judge whether problem_options.minnlcon is smaller or equal to problem_options.maxnlcon.
    if isfield(problem_options, ProblemOptionKey.MINNLCON.value) && isfield(problem_options, ProblemOptionKey.MAXNLCON.value)
        if problem_options.(ProblemOptionKey.MINNLCON.value) > problem_options.(ProblemOptionKey.MAXNLCON.value)
            error("MATLAB:checkValidityProblemOptions:maxnlconSmallerThanminnlcon", "The option `minnlcon` should be smaller or equal to `maxnlcon`.");
        end
    end


    % Judge whether problem_options.mincon is a finite integer greater or equal to 0.
    if isfield(problem_options, ProblemOptionKey.MINCON.value)
        if ~isintegerscalar(problem_options.(ProblemOptionKey.MINCON.value)) || problem_options.(ProblemOptionKey.MINCON.value) < 0
            error("MATLAB:checkValidityProblemOptions:minconNotValid", "The option `mincon` should be a integer greater or equal to 0.");
        end
    end
    % Judge whether problem_options.maxcon is an integer greater or equal to 0, or equal to positive Inf.
    if isfield(problem_options, ProblemOptionKey.MAXCON.value)
        value = problem_options.(ProblemOptionKey.MAXCON.value);
        if ~(isintegerscalar(value) && value >= 0) && ~(isrealscalar(value) && isinf(value) && value > 0)
            error("MATLAB:checkValidityProblemOptions:maxconNotValid", "The option `maxcon` should be a integer greater or equal to 0, or equal to Inf.");
        end
    end
    % Judge whether problem_options.mincon is smaller or equal to problem_options.maxcon.
    if isfield(problem_options, ProblemOptionKey.MINCON.value) && isfield(problem_options, ProblemOptionKey.MAXCON.value)
        if problem_options.(ProblemOptionKey.MINCON.value) > problem_options.(ProblemOptionKey.MAXCON.value)
            error("MATLAB:checkValidityProblemOptions:maxconSmallerThanmincon", "The option `mincon` should be smaller or equal to `maxcon`.");
        end
    end


    % Judge whether problem_options.excludelist is a cell array of strings or chars, or a string array.
    if isfield(problem_options, ProblemOptionKey.EXCLUDELIST.value)
        [problem_options.(ProblemOptionKey.EXCLUDELIST.value), valid] = nameList(problem_options.(ProblemOptionKey.EXCLUDELIST.value));
        if ~valid
            error("MATLAB:checkValidityProblemOptions:excludelistNotCellOfcharstr", "The option `excludelist` should be a cell array of strings or chars, or a string array.");
        end
    end


    % Judge whether problem_options.problem_names is a cell array of strings or chars, or a string array.
    if isfield(problem_options, ProblemOptionKey.PROBLEM_NAMES.value)
        [problem_options.(ProblemOptionKey.PROBLEM_NAMES.value), valid] = nameList(problem_options.(ProblemOptionKey.PROBLEM_NAMES.value));
        if ~valid
            error("MATLAB:checkValidityProblemOptions:problem_namesNotCellOfcharstr", "The option `problem_names` should be a cell array of strings or chars, or a string array.");
        end
    end
end


function [names, valid] = nameList(names)
    % A row cell of char names from a char row, a string array or a cell of
    % char rows and string scalars, as a row or a column. A string array is a
    % list of names, not one name; a multi-row char matrix is not a name, and
    % a 2-D array is not a list, as a nested list is not in Python.
    if ischar(names)
        names = {names};
    end
    valid = (iscell(names) || isstring(names)) && (isempty(names) || isvector(names));
    if ~valid
        return
    end
    if isstring(names)
        names = num2cell(names(:)');
    end
    valid = all(cellfun(@isScalarText, names(:)));
    if valid && ~isempty(names)
        names = cellfun(@char, reshape(names, 1, []), 'UniformOutput', false);
    end
end
