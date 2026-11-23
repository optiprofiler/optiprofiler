classdef TestWeightedScore < matlab.unittest.TestCase
%TESTWEIGHTEDSCORE The score of a profile is the integral of the profile times score_weight_fun.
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
        function value = weighted(curve)
            % The integral of the step function `curve` times 1 / (1 + t), in closed form.
            value = sum(curve(2, 1:end-1) .* (log(1 + curve(1, 2:end)) - log(1 + curve(1, 1:end-1))));
        end
    end
    methods (Test)
        function scoreIsTheWeightedIntegralOfTheProfile(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            options = struct('problem_names', {{'ROSENBR', 'BEALE', 'CLIFF'}}, 'n_jobs', 1, 'max_tol_order', 2, 'score_only', true, ...
                'silent', true, 'normalized_scores', false, 'score_weight_fun', @(t) 1 ./ (1 + t));
            [~, profile_scores, curves] = benchmark({@TestWeightedScore.stay, @TestWeightedScore.half}, options);
            kinds = {'perf', 'data'};
            compared = 0;
            for i_tol = 1:numel(curves)
                for k = 1:numel(kinds)
                    solver_curves = curves{i_tol}.hist.(kinds{k});
                    for i_solver = 1:size(solver_curves, 1)
                        curve = solver_curves{i_solver, end};
                        if isempty(curve)
                            continue;
                        end
                        testCase.verifyEqual(profile_scores(i_solver, i_tol, 1, k), TestWeightedScore.weighted(curve), 'RelTol', 1e-9, 'AbsTol', 1e-12);
                        compared = compared + 1;
                    end
                end
            end
            testCase.verifyGreaterThan(compared, 0);
            % A constant weight keeps the arithmetic of the plain integral.
            options.score_weight_fun = @(t) 3;
            [~, tripled] = benchmark({@TestWeightedScore.stay, @TestWeightedScore.half}, options);
            options = rmfield(options, 'score_weight_fun');
            [~, plain] = benchmark({@TestWeightedScore.stay, @TestWeightedScore.half}, options);
            testCase.verifyEqual(tripled(:, :, :, 1:2), 3 * plain(:, :, :, 1:2), 'RelTol', 1e-14);
        end
        function weightIsRefinedUntilTheStatedError(testCase)
            % 2 + cos(40 t) needs more than the first sixteen panels on a long interval: the rule is
            % refined until its estimated relative error is below 1e-10.
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            options = struct('problem_names', {{'ROSENBR', 'BEALE', 'CLIFF'}}, 'n_jobs', 1, 'max_tol_order', 2, 'score_only', true, ...
                'silent', true, 'normalized_scores', false, 'score_weight_fun', @(t) 2 + cos(40 * t));
            [~, profile_scores, curves] = benchmark({@TestWeightedScore.stay, @TestWeightedScore.half}, options);
            exact = @(curve) sum(curve(2, 1:end-1) .* (2 * diff(curve(1, :)) + (sin(40 * curve(1, 2:end)) - sin(40 * curve(1, 1:end-1))) / 40));
            kinds = {'perf', 'data'};
            longest = 0;
            for i_tol = 1:numel(curves)
                for k = 1:numel(kinds)
                    solver_curves = curves{i_tol}.hist.(kinds{k});
                    for i_solver = 1:size(solver_curves, 1)
                        curve = solver_curves{i_solver, end};
                        if isempty(curve)
                            continue;
                        end
                        testCase.verifyEqual(profile_scores(i_solver, i_tol, 1, k), exact(curve), 'RelTol', 1e-9, 'AbsTol', 1e-12);
                        longest = max(longest, max(diff(curve(1, :))));
                    end
                end
            end
            % The case has an interval on which sixteen panels are not enough.
            testCase.verifyGreaterThan(longest, 0.5);
        end
        function negativeWeightIsRejected(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            options = struct('problem_names', {{'ROSENBR', 'BEALE', 'CLIFF'}}, 'n_jobs', 1, 'max_tol_order', 2, 'score_only', true, ...
                'silent', true, 'normalized_scores', false);
            % The second weight is negative on a part of the plotted range only (beyond 0.25).
            weights = {@(t) -1, @(t) 0.25 - t};
            for i = 1:numel(weights)
                options.score_weight_fun = weights{i};
                testCase.verifyError(@() benchmark({@TestWeightedScore.stay, @TestWeightedScore.half}, options), ...
                    'MATLAB:benchmark:score_weight_funNegative');
            end
        end
    end
end
