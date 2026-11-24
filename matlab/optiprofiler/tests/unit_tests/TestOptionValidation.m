classdef TestOptionValidation < matlab.unittest.TestCase
%TESTOPTIONVALIDATION A budget factor that is not finite and a score vector of the wrong size are refused.
%   max_eval_factor = Inf or NaN ended in MATLAB's own "NaN and Inf not allowed", and a score_fun
%   that returned five values for two solvers had them returned as the scores.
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
            if exist(testCase.WorkDir, 'dir') == 7, rmdir(testCase.WorkDir, 's'); end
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
        function options = baseOptions()
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'score_only', true, 'silent', true);
        end
    end
    methods (Test)
        function budgetFactorThatIsNotFiniteIsRejected(testCase)
            solvers = {@TestOptionValidation.stay, @TestOptionValidation.half};
            values = {Inf, NaN, -Inf};
            for i = 1:numel(values)
                options = TestOptionValidation.baseOptions();
                options.max_eval_factor = values{i};
                testCase.verifyError(@() benchmark(solvers, options), 'MATLAB:checkValidityProfileOptions:max_eval_factorNotValid');
            end
        end
        function scoreVectorOfTheWrongSizeIsRejected(testCase)
            solvers = {@TestOptionValidation.stay, @TestOptionValidation.half};
            options = TestOptionValidation.baseOptions();
            options.score_fun = @(profile_scores) ones(5, 1);
            testCase.verifyError(@() benchmark(solvers, options), 'MATLAB:benchmark:score_funOutputWrongSize');
            options.score_fun = @(profile_scores) ones(2, 2);
            testCase.verifyError(@() benchmark(solvers, options), 'MATLAB:benchmark:score_funOutputWrongSize');
            options.score_fun = @(profile_scores) {1, 2};
            testCase.verifyError(@() benchmark(solvers, options), 'MATLAB:benchmark:score_funOutputNotReal');
            % One score per solver is accepted, as a column or as a row.
            options.score_fun = @(profile_scores) [0.25; 0.75];
            testCase.verifyEqual(benchmark(solvers, options), [0.25; 0.75]);
            options.score_fun = @(profile_scores) [0.25, 0.75];
            testCase.verifyEqual(benchmark(solvers, options), [0.25, 0.75]);
        end
    end
end
