classdef TestUnselectedNames < matlab.unittest.TestCase
%TESTUNSELECTEDNAMES Names of the option problem_names that select no problem are named in a warning.
%   Mirrors Python's test_unselected_names.py.
    properties
        OldCwd
        OldPath
        OldRegistry
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.OldRegistry = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY');
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', fullfile(testCase.WorkDir, 'registry.mat'));
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
            testCase.library('first', '{''A'', ''B''}');
            testCase.library('second', '{''C'', ''LARGE''}');
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', testCase.OldRegistry);
            if isfolder(testCase.WorkDir), rmdir(testCase.WorkDir, 's'); end
        end
    end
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
        function text = plain(text)
            % The printed text without the information lines and the line breaks.
            lines = splitlines(text);
            text = strjoin(strsplit(strjoin(lines(~startsWith(lines, '[INFO')), ' ')), ' ');
        end
    end
    methods (Access = private)
        function library(testCase, name, names)
            root = fullfile(testCase.WorkDir, 'libraries', name);
            mkdir(root);
            code = {sprintf(['function names = %s_select(options)\nnames = %s;\nsizes = 2 + 7 * strcmp(names, ''LARGE'');\n' ...
                'names = names(sizes >= options.mindim & sizes <= options.maxdim);\nend\n'], name, names), ...
                sprintf(['function problem = %s_load(name)\n' ...
                'problem = Problem(struct(''name'', name, ''fun'', @(x) sum(x.^2), ''x0'', ones(2 + 7 * strcmp(name, ''LARGE''), 1)));\nend\n'], name)};
            files = {'_select.m', '_load.m'};
            for k = 1:2
                fid = fopen(fullfile(root, [name, files{k}]), 'w');
                fprintf(fid, '%s', code{k});
                fclose(fid);
            end
            registerProblemLibrary(struct('name', name, 'root', root, 'select_function', [name, '_select'], 'load_function', [name, '_load']));
        end
        function text = printed(~, names, varargin)
            options = struct('plibs', {{'first', 'second'}}, 'problem_names', {names}, 'n_jobs', 1, 'max_eval_factor', 3, ...
                'max_tol_order', 1, 'draw_hist_plots', 'none', 'mindim', 1, 'maxdim', 2);
            for k = 1:2:numel(varargin), options.(varargin{k}) = varargin{k + 1}; end %#ok<NASGU>
            text = evalc('benchmark({@TestUnselectedNames.stay, @TestUnselectedNames.halve}, options);');
        end
    end
    methods (Test)
        function namesThatSelectNothingAreNamed(testCase)
            for silent = [false, true]
                text = TestUnselectedNames.plain(testCase.printed({'A', 'C', 'Bee', 'LARGE'}, 'silent', silent, 'score_only', true));
                testCase.verifyEqual(count(text, 'option problem_names'), 1);
                testCase.verifySubstring(text, '2 of the 4 names given by the option problem_names are not among');
                testCase.verifySubstring(text, 'call: Bee, LARGE.');
            end
        end
        function noWarningWhenEveryNameSelectsAProblem(testCase)
            testCase.verifyFalse(contains(testCase.printed({'A', 'C'}, 'score_only', true), 'option problem_names'));
            testCase.verifyFalse(contains(testCase.printed({'A', 'LARGE'}, 'maxdim', 9, 'score_only', true), 'option problem_names'));
            testCase.verifyFalse(contains(testCase.printed({'A', 'B'}, 'excludelist', {'B'}, 'score_only', true), 'option problem_names'));
        end
        function aLoadNamesThemToo(testCase)
            testCase.printed({'A', 'B', 'C'}, 'silent', true);
            options = struct('load', 'latest', 'problem_names', {{'A', 'Bee'}}, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'n_jobs', 1, 'silent', true); %#ok<NASGU>
            text = TestUnselectedNames.plain(evalc('benchmark(options);'));
            testCase.verifySubstring(text, '1 of the 2 names given by the option problem_names is not among the problems that the loaded experiment has');
        end
    end
end
