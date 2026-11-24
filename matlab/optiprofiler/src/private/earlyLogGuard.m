function [guard, early_log] = earlyLogGuard()
%EARLYLOGGUARD Records what benchmark prints before the log file of the experiment exists.
%   The guard starts a temporary diary, whose name is the second output and which
%   startExperimentLog moves to the top of the log file of the experiment. When the guard is destroyed
%   (the caller returns or raises), the temporary file is removed. If no log file was opened in
%   between (a run with score_only, an error, a load that selects nothing), the diary state of
%   the caller is restored. A diary of the caller that was on receives the early messages, as it
%   did before they were recorded. The guard MUST remain a local variable of the caller.

    state.diary = get(0, 'Diary');
    state.diary_file = get(0, 'DiaryFile');
    early_log = [tempname, '.txt'];
    try
        diary(early_log);
    catch
        % Without the temporary diary the log file starts where it used to.
        early_log = '';
    end
    state.early_log = early_log;
    guard = onCleanup(@() restore(state));
end


function restore(state)
    % Never propagate errors out of cleanup.
    if isempty(state.early_log)
        return;
    end
    try
        still_early = strcmp(get(0, 'DiaryFile'), state.early_log);
        if still_early
            diary('off');
            set(0, 'DiaryFile', state.diary_file);
        end
        if exist(state.early_log, 'file') == 2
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
        if still_early && strcmp(state.diary, 'on')
            diary('on');
        end
    catch
    end
end
