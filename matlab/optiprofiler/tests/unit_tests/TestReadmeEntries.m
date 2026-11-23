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
            if exist(testCase.WorkDir, 'dir'), rmdir(testCase.WorkDir, 's'); end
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
            % The names in the first column of a README table; a name that fills its column continues below.
            rows = strsplit(fileread(readme), newline);
            header = find(startsWith(rows, 'File/Folder Name'), 1);
            type_column = strfind(rows{header}, 'Type');
            description_column = strfind(rows{header}, 'Description');
            names = {};
            for i = header + 2:numel(rows)
                row = rows{i};
                row(end + 1:description_column) = ' ';
                name = strtrim(row(1:type_column - 1));
                kind = strtrim(row(type_column:description_column - 1));
                if ismember(kind, {'File', 'Folder'})
                    names{end + 1} = name; %#ok<AGROW>
                elseif ~isempty(name) && isempty(kind) && ~isempty(names)
                    names{end} = [names{end}, name];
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
        function noSummaryIsListedOrAnnouncedWhenNoneIsWritten(testCase)
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'summarize_performance_profiles', false, 'summarize_data_profiles', false, ...
                'summarize_log_ratio_profiles', false, 'savepath', fullfile(testCase.WorkDir, 'bare'));
            solvers = {@TestReadmeEntries.stay, @TestReadmeEntries.half};
            printed = evalc('benchmark(solvers, options);');
            saved = dir(fullfile(options.savepath, 'out'));
            saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
            testCase.assertNumElements(saved, 1);
            experiment = fullfile(saved.folder, saved.name);
            testCase.verifyEmpty(dir(fullfile(experiment, 'summary_*.pdf')));
            testCase.verifyEqual(TestReadmeEntries.listed(fullfile(experiment, 'README.txt')), TestReadmeEntries.existing(experiment));
            testCase.verifyEmpty(strfind(printed, 'Summary PDF of the profiles is saved as'));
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
                testCase.verifyEqual(exist(fullfile(experiment, 'history_plots'), 'dir') == 7, strcmp(modes{i}, 'sequential'));
                if strcmp(modes{i}, 'sequential')
                    testCase.verifyTrue(isfile(fullfile(experiment, 'history_plots', 's2mpj_history_plots_summary.pdf')));
                    testCase.verifySubstring(regexprep(fileread(fullfile(experiment, 'README.txt')), '\s+', ' '), ...
                        'LIBRARY_history_plots_summary.pdf in this folder');
                end
            end
        end
    end
end
