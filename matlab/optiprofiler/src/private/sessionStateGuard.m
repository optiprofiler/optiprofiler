function [guard, early_log] = sessionStateGuard()
%SESSIONSTATEGUARD Restores the session state that benchmark changes.
%   [GUARD, EARLY_LOG] = SESSIONSTATEGUARD() records the caller's diary state, the root
%   defaults that benchmark sets and the MATLAB path. When GUARD is destroyed
%   (the caller returns or raises), it closes the experiment diary and
%   restores the caller's diary, restores those root defaults (removing a
%   default the caller had not set), removes the problem-library roots and the
%   folders under a library root that were added to the path in between, and
%   restores the order of the caller's entries, which adding a root that is
%   already on the path changes. Other path entries added in between, for
%   example by a solver, are kept. The guard MUST remain a local variable of
%   the caller.
%
%   What benchmark prints before the folder of the experiment exists (the
%   checks of the options with their warnings, the information about a loaded
%   experiment) belongs to the log file of the experiment as well. The guard
%   therefore starts a temporary diary, EARLY_LOG, which startExperimentLog
%   moves to the top of the log file. The guard removes the temporary file and
%   appends its content to the caller's diary if that one was on, so that the
%   caller's diary receives these messages as before.

    state.diary = get(0, 'Diary');
    state.diary_file = get(0, 'DiaryFile');
    state.early_log = [tempname, '.txt'];
    try
        diary(state.early_log);
    catch
        % Without the temporary diary the log file starts where it used to.
        state.early_log = '';
    end
    early_log = state.early_log;
    defaults = get(groot, 'default');
    state.default_names = {'defaultAxesFontSize', 'defaultAxesFontName'};
    state.default_set = isfield(defaults, state.default_names);
    state.default_values = cell(size(state.default_names));
    for k = find(state.default_set)
        state.default_values{k} = defaults.(state.default_names{k});
    end
    state.path = strsplit(path, pathsep);
    guard = onCleanup(@() restore(state));
end


function restore(state)
    % Never propagate errors out of cleanup.
    try
        if ~strcmp(get(0, 'Diary'), state.diary) || ~strcmp(get(0, 'DiaryFile'), state.diary_file)
            diary('off');
            set(0, 'DiaryFile', state.diary_file);
        end
    catch
    end
    try
        if ~isempty(state.early_log) && exist(state.early_log, 'file') == 2
            if strcmp(state.diary, 'on')
                early_text = fileread(state.early_log);
                fid = fopen(state.diary_file, 'a');
                if fid >= 0
                    fwrite(fid, early_text);
                    fclose(fid);
                end
            end
            delete(state.early_log);
        end
    catch
    end
    try
        if strcmp(state.diary, 'on') && ~strcmp(get(0, 'Diary'), 'on')
            diary('on');
        end
    catch
    end
    for k = 1:numel(state.default_names)
        try
            if state.default_set(k)
                set(groot, state.default_names{k}, state.default_values{k});
            else
                set(groot, state.default_names{k}, 'remove');
            end
        catch
        end
    end
    try
        current = strsplit(path, pathsep);
        added = ~ismember(current, state.path);
        if any(added)
            kept = current(~added | ~libraryFolder(current));
        else
            kept = current;
        end
        % Solvers' entries keep their places; the caller's entries fill theirs.
        kept(ismember(kept, state.path)) = state.path(ismember(state.path, kept));
        if ~isequal(kept, current)
            path(strjoin(kept, pathsep));
        end
    catch
    end
end


function inside = libraryFolder(folders)
    % Whether each folder is a problem-library root or lies under one.
    inside = false(size(folders));
    try
        definitions = getProblemLibraryDefinitions();
    catch
        return
    end
    roots = {definitions.root};
    roots = roots(~cellfun(@isempty, roots));
    for k = 1:numel(roots)
        inside = inside | strcmp(folders, roots{k}) | startsWith(folders, [roots{k}, filesep]);
    end
end
