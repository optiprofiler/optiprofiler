classdef TestHistoryMemory < matlab.unittest.TestCase
%TESTHISTORYMEMORY A run whose histories cannot fit in memory is refused before any solver runs.
%   The same cases as in the Python test of the memory of the histories.
    properties
        OldCwd
        OldPath
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            if isfolder(testCase.WorkDir), rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = stay(fun, x0, varargin)
            setappdata(0, 'TestHistoryMemoryCalls', getappdata(0, 'TestHistoryMemoryCalls') + 1);
            fun(x0);
            x = x0;
        end
        function scores = runCase(varargin)
            setappdata(0, 'TestHistoryMemoryCalls', 0);
            options = struct('problem', Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P')), ...
                'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, 'score_only', true, 'silent', true);
            for i = 1:2:numel(varargin)
                options.(varargin{i}) = varargin{i + 1};
            end
            scores = benchmark({@TestHistoryMemory.stay, @TestHistoryMemory.stay}, options);
        end
    end
    methods (Test)
        function historiesThatCannotFitAreRefusedBeforeSolving(testCase)
            % 2e15 evaluations of two solvers: histories far larger than any memory.
            try
                TestHistoryMemory.runCase('max_eval_factor', 1e15);
                testCase.verifyFail('The run was not refused.');
            catch refused
                testCase.verifyEqual(refused.identifier, 'MATLAB:solveOneProblem:HistoriesDoNotFitInMemory');
                testCase.verifySubstring(refused.message, 'do not fit in memory');
                testCase.verifySubstring(refused.message, '`max_eval_factor` = 1e+15');
                testCase.verifySubstring(refused.message, 'the problem P (dimension 2)');
                testCase.verifySubstring(refused.message, 'Reduce the option `max_eval_factor` or `n_runs`');
            end
            testCase.verifyEqual(getappdata(0, 'TestHistoryMemoryCalls'), 0);
            testCase.verifyError(@() TestHistoryMemory.runCase('n_runs', 2 ^ 70), 'MATLAB:solveOneProblem:HistoriesDoNotFitInMemory');
            testCase.verifyEqual(getappdata(0, 'TestHistoryMemoryCalls'), 0);
            testCase.verifyError(@() TestHistoryMemory.runCase('max_eval_factor', 1e300), 'MATLAB:solveOneProblem:HistoriesDoNotFitInMemory');
            % An ordinary run is not concerned.
            testCase.verifyNumElements(TestHistoryMemory.runCase(), 2);
            testCase.verifyEqual(getappdata(0, 'TestHistoryMemoryCalls'), 2);
        end
        function memoryOfTheMachineIsKnownOrNaN(testCase)
            cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            bytes = getPhysicalMemory();
            testCase.verifyTrue(isscalar(bytes) && (isnan(bytes) || bytes > 2 ^ 20));
            % Where it is not known, what no array can hold is refused all the same, and ordinary sizes pass.
            problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P'));
            options = struct('max_eval_factor', 500);
            checkHistoryMemory(problem, 'P', 2, 5, 1000, options);
            testCase.verifyError(@() checkHistoryMemory(problem, 'P', 2, 2 ^ 70, 4, options), 'MATLAB:solveOneProblem:HistoriesDoNotFitInMemory');
        end
    end
end
