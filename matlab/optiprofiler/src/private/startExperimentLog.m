function startExperimentLog(log_file, early_log)
%STARTEXPERIMENTLOG Start the diary of an experiment with what was printed before it.
%   The temporary diary EARLY_LOG that sessionStateGuard started is closed, its content is written
%   at the top of LOG_FILE, and the diary continues there. The log file then records everything
%   that the command window showed since benchmark was called, not only what followed the
%   creation of the folder of the experiment.

    try
        if ~isempty(early_log) && strcmp(get(0, 'Diary'), 'on') && strcmp(get(0, 'DiaryFile'), early_log)
            diary('off');
            early_text = fileread(early_log);
            if ~isempty(early_text)
                fid = fopen(log_file, 'a');
                if fid >= 0
                    cleanup = onCleanup(@() fclose(fid));
                    fwrite(fid, early_text);
                    clear cleanup;
                end
            end
        end
    catch
        % The command window has shown the messages; a failure to copy them must not stop the
        % experiment.
    end
    diary(log_file);
end
