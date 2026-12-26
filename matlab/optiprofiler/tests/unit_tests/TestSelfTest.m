classdef TestSelfTest < matlab.unittest.TestCase
    % testOptiProfiler, which `setup` recommends, leaves the folder and the session of the user as they are.

    methods (Test)
        function resultsInTheDefaultFolderAreKept(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
            mkdir(fullfile('out', 'my_experiment'));
            fid = fopen(fullfile('out', 'my_experiment', 'data.txt'), 'w');
            fprintf(fid, 'results');
            fclose(fid);
            warning_state = warning;
            restore = onCleanup(@() warning(warning_state));
            warning('off', 'TestSelfTest:switchedOff');

            printed = evalc('testOptiProfiler()');

            testCase.verifySubstring(printed, 'passed all tests');
            testCase.verifyEqual(fileread(fullfile('out', 'my_experiment', 'data.txt')), 'results');
            entries = dir('out');
            testCase.verifyEqual(setdiff({entries.name}, {'.', '..'}), {'my_experiment'});
            state = warning('query', 'TestSelfTest:switchedOff');
            testCase.verifyEqual(state.state, 'off');
        end
        function aBenchmarkRestoresTheWarnings(testCase)
            % A run and a load, with history plots, leave the warnings of the session as they are.
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
            warning_state = warning;
            restore = onCleanup(@() warning(warning_state));
            warning('off', 'TestSelfTest:switchedOff');
            options = struct('problem_names', {{'ROSENBR'}}, 'n_jobs', 1, 'max_eval_factor', 2, 'max_tol_order', 1, 'silent', true);
            benchmark({@TestSelfTest.stay, @TestSelfTest.halve}, options);
            state = warning('query', 'TestSelfTest:switchedOff');
            testCase.verifyEqual(state.state, 'off');
            benchmark(struct('load', 'latest', 'benchmark_id', 'out', 'max_tol_order', 1, 'draw_hist_plots', 'sequential', 'silent', true));
            state = warning('query', 'TestSelfTest:switchedOff');
            testCase.verifyEqual(state.state, 'off');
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
    end
end
