classdef TestWeightedScore < matlab.unittest.TestCase
%TESTWEIGHTEDSCORE The score of a profile is the integral of the profile times score_weight_fun.
%   The same curves and values as in the Python tests of scoring.integrate.
    properties (Access = private)
        CurrentDirectory
        Integrate
    end
    methods (TestMethodSetup)
        function takePrivateFunction(testCase)
            testCase.CurrentDirectory = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.Integrate = @integrate;
            cd(testCase.CurrentDirectory);
        end
    end
    methods (Test)
        function weightIsIntegratedOverEachInterval(testCase)
            % The profile is 0.5 on [0, 1) and 1 on [1, 3): with the weight 1 / (1 + t) its weighted
            % integral is 0.5 * log(2) + log(4) - log(2).
            curve = [0, 1, 3; 0.5, 1, 1];
            options = struct('score_weight_fun', @(t) 1 ./ (1 + t));
            expected = 0.5 * log(2) + log(4) - log(2);
            kinds = {'perf', 'data'};
            for i = 1:numel(kinds)
                testCase.verifyEqual(testCase.Integrate(curve, kinds{i}, options), expected, 'RelTol', 1e-10);
            end
            % The value of the weight at the left end of each interval alone gives 0.5 + 1.
            testCase.verifyGreaterThan(abs(testCase.Integrate(curve, 'perf', options) - 1.5), 0.3);
        end
        function weightThatVanishesInsideAnInterval(testCase)
            % Only ratios below 2 count. The profile is 1 on [1.5, 5): the weighted integral is 0.5,
            % not the length 3.5 of the interval.
            options = struct('score_weight_fun', @(t) double(t < 2));
            % The jump lies inside one of the finest panels: the error is at most their length, 3.5 / 4096.
            testCase.verifyEqual(testCase.Integrate([1.5, 5; 1, 1], 'perf', options), 0.5, 'AbsTol', 3.5 / 4096);
        end
        function weightIsRefinedUntilTheStatedError(testCase)
            % 2 + cos(40 t) on [0, 4] needs more than the first sixteen panels: its integral is 8 + sin(160) / 40.
            options = struct('score_weight_fun', @(t) 2 + cos(40 * t));
            testCase.verifyEqual(testCase.Integrate([0, 4; 1, 1], 'perf', options), 8 + sin(160) / 40, 'RelTol', 1e-9);
        end
        function negativeWeightIsRejected(testCase)
            curve = [0, 1, 3; 0.5, 1, 1];
            weights = {@(t) -1, @(t) 1 - t, @(t) cos(t)};
            for i = 1:numel(weights)
                testCase.verifyError(@() testCase.Integrate(curve, 'perf', struct('score_weight_fun', weights{i})), ...
                    'MATLAB:integrate:score_weight_funNegative');
            end
        end
        function weightThatIsNotFiniteIsRejected(testCase)
            % NaN and infinity are not weights: a profile integrated against them has no score.
            curve = [0, 1, 3; 0.5, 1, 1];
            weights = {@(t) NaN, @(t) 1 ./ t, @(t) t ./ (t - 1), @(t) Inf * ones(size(t))};
            for i = 1:numel(weights)
                testCase.verifyError(@() testCase.Integrate(curve, 'perf', struct('score_weight_fun', weights{i})), ...
                    'MATLAB:integrate:score_weight_funNotFinite');
            end
            % The value at an end that is itself infinite is not used: here the weight is NaN there only.
            weight = @(t) 1 ./ (1 + t) + 0 * (t - t);
            testCase.verifyTrue(isnan(weight(Inf)));
            testCase.verifyEqual(testCase.Integrate([0, 1, Inf, Inf; 0.5, 1, 1, 1], 'perf', struct('score_weight_fun', weight)), 0.5 * log(2), 'RelTol', 1e-10);
        end
        function constantWeightKeepsTheArithmeticOfTheUnweightedIntegral(testCase)
            x = cumsum(0.1 + mod((1:50) * 0.37, 1));
            y = sort(mod((1:50) * 0.61, 1));
            plain = sum(diff(x) .* y(1:end-1));
            testCase.verifyEqual(testCase.Integrate([x; y], 'perf', struct('score_weight_fun', @(t) 1)), plain);
            testCase.verifyEqual(testCase.Integrate([x; y], 'perf', struct('score_weight_fun', @(t) 3)), sum(diff(x) .* y(1:end-1) .* 3));
            testCase.verifyEqual(testCase.Integrate([x; y], 'perf', struct('score_weight_fun', @(t) 3 * ones(size(t)))), sum(diff(x) .* y(1:end-1) .* 3));
        end
    end
end
