classdef TestSolverNamesUnique < matlab.unittest.TestCase
%TESTSOLVERNAMESUNIQUE The option solver_names gives each solver a different name.
%   Mirrors Python's test_solver_names_unique.py.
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
            fun(x0);
            x = x0;
        end
        function x = zero(fun, x0, varargin)
            x = zeros(size(x0));
            fun(x);
        end
    end
    methods (Test)
        function repeatedSolverNamesAreRejected(testCase)
            solvers = {@TestSolverNamesUnique.stay, @TestSolverNamesUnique.zero};
            options = struct('problem', Problem(struct('fun', @(x) sum(x.^2), 'x0', [2; 1], 'name', 'P')), 'n_jobs', 1, ...
                'max_tol_order', 1, 'max_eval_factor', 2, 'score_only', true, 'silent', true, 'savepath', testCase.WorkDir);
            options.solver_names = {'same', 'same'};
            testCase.verifyError(@() benchmark(solvers, options), 'MATLAB:checkValidityProfileOptions:solver_namesNotUnique');
            options.solver_names = {'a', 'b', 'a', 'c', 'b'};
            try
                benchmark([solvers, solvers, solvers(1)], options);
                testCase.verifyFail('Repeated names were accepted.');
            catch cause
                testCase.verifyEqual(cause.identifier, 'MATLAB:checkValidityProfileOptions:solver_namesNotUnique');
                testCase.verifySubstring(cause.message, 'given more than once: a, b.');
            end
            entries = dir(testCase.WorkDir);
            testCase.verifyEmpty(setdiff({entries.name}, {'.', '..'}));
            % Different names are accepted as before, also when they differ in case only.
            options.solver_names = {'same', 'Same'};
            scores = benchmark(solvers, options);
            testCase.verifyNumElements(scores, 2);
        end
    end
end
