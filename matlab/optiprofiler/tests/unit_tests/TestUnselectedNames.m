classdef TestUnselectedNames < matlab.unittest.TestCase
%TESTUNSELECTEDNAMES Names of the option problem_names that select no problem are named in a warning.
%   Mirrors Python's test_unselected_names.py.
    properties
        OldCwd
        OldPath
        Library
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'), fileparts(mfilename('fullpath')));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cd(fixture.Folder);
            % The second library is S2MPJ, with ROSENBR of dimension 2 and HATFLDD of dimension 3.
            testCase.Library = TemporaryLibrary({'A', 'B'}, 'problem = Problem(struct(''name'', name, ''fun'', @(x) sum(x.^2), ''x0'', ones(2, 1)));');
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            delete(testCase.Library);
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
        function text = printed(testCase, names, varargin)
            options = struct('plibs', {{testCase.Library.Name, 's2mpj'}}, 'problem_names', {names}, 'n_jobs', 1, 'max_eval_factor', 3, ...
                'max_tol_order', 1, 'draw_hist_plots', 'none', 'mindim', 1, 'maxdim', 2);
            for k = 1:2:numel(varargin), options.(varargin{k}) = varargin{k + 1}; end %#ok<NASGU>
            text = evalc('benchmark({@TestUnselectedNames.stay, @TestUnselectedNames.halve}, options);');
        end
    end
    methods (Test)
        function namesThatSelectNothingAreNamed(testCase)
            for silent = [false, true]
                text = TestUnselectedNames.plain(testCase.printed({'A', 'ROSENBR', 'Bee', 'HATFLDD'}, 'silent', silent, 'score_only', true));
                testCase.verifyEqual(count(text, 'option problem_names'), 1);
                testCase.verifySubstring(text, '2 of the 4 names given by the option problem_names are not among');
                testCase.verifySubstring(text, 'call: Bee, HATFLDD.');
            end
        end
        function noWarningWhenEveryNameSelectsAProblem(testCase)
            testCase.verifyFalse(contains(testCase.printed({'A', 'ROSENBR'}, 'score_only', true), 'option problem_names'));
            testCase.verifyFalse(contains(testCase.printed({'A', 'HATFLDD'}, 'maxdim', 3, 'score_only', true), 'option problem_names'));
            testCase.verifyFalse(contains(testCase.printed({'A', 'B'}, 'excludelist', {'B'}, 'score_only', true), 'option problem_names'));
        end
        function aLoadNamesThemToo(testCase)
            testCase.printed({'A', 'B', 'ROSENBR'}, 'silent', true);
            options = struct('load', 'latest', 'problem_names', {{'A', 'Bee'}}, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'n_jobs', 1, 'silent', true); %#ok<NASGU>
            text = TestUnselectedNames.plain(evalc('benchmark(options);'));
            testCase.verifySubstring(text, '1 of the 2 names given by the option problem_names is not among the problems that the loaded experiment has');
        end
    end
end
