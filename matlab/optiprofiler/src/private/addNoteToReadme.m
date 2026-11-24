function addNoteToReadme(path_readme, heading, note)
%ADDNOTETOREADME Add a remark below the table of the README file.
%   The table lists files and folders only. A remark follows it under the heading "# Notes"; rows
%   added later are written above that heading by addToReadme.

    try
        content = '';
        if exist(path_readme, 'file') == 2
            content = fileread(path_readme);
        end
        fid = fopen(path_readme, 'a');
        if ~contains(content, sprintf('\n# Notes\n'))
            fprintf(fid, '\n# Notes\n');
        end
        fprintf(fid, '\n%s: %s\n', heading, note);
        fclose(fid);
    catch
    end
end
