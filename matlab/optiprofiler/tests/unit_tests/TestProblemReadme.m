classdef TestProblemReadme < matlab.unittest.TestCase
%TESTPROBLEMREADME The README of a run on one problem lists what exists beside it.
%   Mirrors Python's test_problem_readme.py.
    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = halve(fun, x0, varargin)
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
    end
    methods (Test)
        function theHistoryPlotsAreListed(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            root = tempname;
            mkdir(root);
            cleanup = onCleanup(@() rmdir(root, 's'));
            for mode = {'parallel', 'none'}
                options = struct('n_jobs', 1, 'silent', true, 'max_eval_factor', 3, 'savepath', root, 'draw_hist_plots', mode{1}, 'benchmark_id', mode{1});
                options.problem = Problem(struct('fun', @(x) sum(x.^2), 'x0', [1; 2], 'name', 'MYP'));
                benchmark({@TestProblemReadme.stay, @TestProblemReadme.halve}, options);
                experiment = dir(fullfile(root, mode{1}));
                experiment = experiment([experiment.isdir] & ~ismember({experiment.name}, {'.', '..'}));
                folder = fullfile(experiment.folder, experiment.name);
                present = dir(folder);
                present = setdiff({present.name}, {'.', '..', 'README.txt'});
                testCase.verifyEqual(sort(TestProblemReadme.listed(fullfile(folder, 'README.txt'))), sort(present), mode{1});
            end
        end
    end
end
