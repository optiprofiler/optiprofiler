classdef TestLoadPlainBaseline < matlab.unittest.TestCase
%TESTLOADPLAINBASELINE A load that filters the problems keeps the results of the plain feature for every problem that it keeps.
%   Mirrors Python's test_load_plain_baseline.py.
    properties
        OldCwd
        OldPath
        Library
    end
    methods (TestMethodSetup)
        function makeTheExperiment(testCase)
            % The rotation turns the bounds into linear constraints: the experiment records the type 'l', and
            % the results of the plain feature the type 'b'.
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'), fileparts(mfilename('fullpath')));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cd(fixture.Folder);
            testCase.Library = TemporaryLibrary({'B1', 'B2', 'B3'}, ['k = str2double(name(2:end)); ' ...
                'problem = Problem(struct(''name'', name, ''fun'', @(x) 100 * (x(2) - x(1)^2)^2 + (k - x(1))^2, ''x0'', [-1.2; k], ' ...
                '''xl'', [-2; -2], ''xu'', [4; 16]));']);
            name = testCase.Library.Name;
            options = struct('plibs', {{name}}, 'ptype', 'b', 'feature_name', 'linearly_transformed', 'condition_factor', 30, 'n_runs', 2, ...
                'run_plain', true, 'max_eval_factor', 30, 'n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'silent', true, ...
                'solver_names', {{'long', 'short'}});
            benchmark({@(varargin) TestLoadPlainBaseline.search(1, 0.5, varargin{:}), @(varargin) TestLoadPlainBaseline.search(0.3, 0.7, varargin{:})}, options);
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
        function x = search(step, factor, fun, x0, varargin)
            x = x0;
            f = fun(x);
            for k = 1:12
                moved = false;
                for d = step * [1, -1, 0, 0; 0, 0, 1, -1]
                    value = fun(x + d);
                    if value < f
                        x = x + d;
                        f = value;
                        moved = true;
                        break;
                    end
                end
                if ~moved, step = factor * step; end
            end
        end
        function profile_scores = scores(varargin)
            options = struct('load', 'latest', 'benchmark_id', 'out', 'max_tol_order', 3, 'score_only', true, 'silent', true, 'normalized_scores', false);
            for k = 1:2:numel(varargin), options.(varargin{k}) = varargin{k + 1}; end
            [~, profile_scores] = benchmark(options);
        end
    end
    methods (Test)
        function aFilterThatKeepsEveryProblemChangesNothing(testCase)
            expected = TestLoadPlainBaseline.scores('run_plain', true);
            % The baseline matters here.
            testCase.verifyNotEqual(expected, TestLoadPlainBaseline.scores('run_plain', false));
            testCase.verifyEqual(TestLoadPlainBaseline.scores('run_plain', true, 'ptype', 'l'), expected);
            testCase.verifyEqual(TestLoadPlainBaseline.scores('run_plain', true, 'maxb', 0), expected);
            testCase.verifyEqual(TestLoadPlainBaseline.scores('run_plain', true, 'minlcon', 1), expected);
            testCase.verifyEqual(TestLoadPlainBaseline.scores('run_plain', true, 'problem_names', {'B1', 'B2', 'B3'}), expected);
        end
        function theBaselineFollowsTheProblems(testCase)
            expected = TestLoadPlainBaseline.scores('run_plain', true, 'problem_names', {'B2'});
            testCase.verifyEqual(TestLoadPlainBaseline.scores('run_plain', true, 'ptype', 'l', 'excludelist', {'B1', 'B3'}), expected);
        end
    end
end
