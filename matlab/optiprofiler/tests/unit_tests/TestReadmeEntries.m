classdef TestReadmeEntries < matlab.unittest.TestCase
%TESTREADMEENTRIES The README files list the files and folders that exist beside them.
%   Mirrors Python's test_readme_entries.py.
    properties
        OldCwd
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            if isfolder(testCase.WorkDir), rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = half(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
        function names = listed(readme)
            % The names in the first column of a README table. A name that is longer than its column
            % stands alone on a line, whole, and its type and description follow on the next line.
            rows = strsplit(fileread(readme), newline);
            header = find(startsWith(rows, 'File/Folder Name'), 1);
            type_column = strfind(rows{header}, 'Type');
            description_column = strfind(rows{header}, 'Description');
            names = {};
            % The table ends where the notes begin.
            last = find(strcmp(rows, '# Notes'), 1) - 1;
            if isempty(last), last = numel(rows); end
            for i = header + 2:last
                row = rows{i};
                row(end + 1:description_column) = ' ';
                name = strtrim(row(1:type_column - 1));
                kind = strtrim(row(type_column:description_column - 1));
                if ismember(kind, {'File', 'Folder'})
                    if isempty(name)
                        name = strtrim(rows{i - 1});
                    end
                    names{end + 1} = name; %#ok<AGROW>
                end
            end
            names = sort(names);
        end
        function names = existing(folder)
            entries = dir(folder);
            names = sort(setdiff({entries.name}, {'.', '..', 'README.txt'}));
        end
    end
    methods (Test)
        function notesFollowTheTable(testCase)
            % The quantized feature and a load each add a remark to the README of the experiment. The
            % remark goes below the table, under "# Notes", and every row of the table names its type.
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, 'silent', true);
            options.draw_hist_plots = 'none';
            options.feature_name = 'quantized';
            options.savepath = fullfile(testCase.WorkDir, 'first');
            benchmark({@TestReadmeEntries.stay, @TestReadmeEntries.half}, options);
            cd(options.savepath);
            benchmark(struct('load', 'latest', 'benchmark_id', 'out', 'n_jobs', 1, 'max_tol_order', 1, ...
                'draw_hist_plots', 'none', 'silent', true, 'savepath', fullfile(testCase.WorkDir, 'second')));
            cd(testCase.WorkDir);
            roots = {fullfile(testCase.WorkDir, 'first', 'out'), fullfile(testCase.WorkDir, 'second', 'out')};
            remarks = {'Quantized truth', 'Saved truth channels'};
            for i = 1:numel(roots)
                saved = dir(roots{i});
                saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
                testCase.assertNumElements(saved, 1);
                experiment = fullfile(saved.folder, saved.name);
                rows = strsplit(fileread(fullfile(experiment, 'README.txt')), newline);
                header = find(startsWith(rows, 'File/Folder Name'), 1);
                notes = find(strcmp(rows, '# Notes'), 1);
                testCase.assertNotEmpty(notes);
                type_column = strfind(rows{header}, 'Type');
                description_column = strfind(rows{header}, 'Description');
                for j = header + 2:notes - 1
                    row = rows{j};
                    if isempty(strtrim(row)), continue; end
                    testCase.verifyEmpty(strfind(row, remarks{i}), row);
                    % A name that is longer than its column stands alone on a line; the row below it
                    % has no name and gives its type.
                    below = rows{j + 1};
                    below(end + 1:description_column) = ' ';
                    if numel(row) > type_column - 3 && isempty(strtrim(below(1:type_column - 1))) ...
                            && ismember(strtrim(below(type_column:description_column - 1)), {'File', 'Folder'})
                        testCase.verifyFalse(any(isspace(row)), row);
                        continue;
                    end
                    row(end + 1:description_column) = ' ';
                    testCase.verifyTrue(ismember(strtrim(row(type_column:description_column - 1)), {'File', 'Folder', ''}), row);
                end
                testCase.verifyTrue(any(contains(rows(notes:end), remarks{i})));
                testCase.verifyEqual(TestReadmeEntries.listed(fullfile(experiment, 'README.txt')), TestReadmeEntries.existing(experiment));
            end
        end
        function readmeFilesListWhatExists(testCase)
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, 'silent', true);
            modes = {'none', 'sequential'};
            for i = 1:numel(modes)
                options.draw_hist_plots = modes{i};
                options.savepath = fullfile(testCase.WorkDir, modes{i});
                benchmark({@TestReadmeEntries.stay, @TestReadmeEntries.half}, options);
                saved = dir(fullfile(options.savepath, 'out'));
                saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
                testCase.assertNumElements(saved, 1);
                experiment = fullfile(saved.folder, saved.name);
                folders = {experiment, fullfile(experiment, 'test_log')};
                for j = 1:numel(folders)
                    testCase.verifyEqual(TestReadmeEntries.listed(fullfile(folders{j}, 'README.txt')), ...
                        TestReadmeEntries.existing(folders{j}), sprintf('%s (draw_hist_plots = %s)', folders{j}, modes{i}));
                end
                % A folder for history plots exists exactly when history plots are drawn.
                testCase.verifyEqual(isfolder(fullfile(experiment, 'history_plots')), strcmp(modes{i}, 'sequential'));
                if strcmp(modes{i}, 'sequential')
                    testCase.verifyTrue(isfile(fullfile(experiment, 'history_plots', 's2mpj_history_plots_summary.pdf')));
                    testCase.verifySubstring(regexprep(fileread(fullfile(experiment, 'README.txt')), '\s+', ' '), ...
                        'LIBRARY_history_plots_summary.pdf in this folder');
                end
            end
        end
    end
end
