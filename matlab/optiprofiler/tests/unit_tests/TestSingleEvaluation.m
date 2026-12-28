classdef TestSingleEvaluation < matlab.unittest.TestCase
%TESTSINGLEEVALUATION An evaluation asked by a solver costs one call of the function.
%   Mirrors Python's test_single_evaluation.py and test_single_evaluation_composed.py.
    properties
        Calls
        Fresh = false
    end
    properties (TestParameter)
        feature = {'plain', 'perturbed_x0', 'noisy', 'truncated', 'permuted', 'linearly_transformed', 'random_nan', ...
            'nonquantifiable_constraints', 'unrelaxable_constraints', 'quantized', 'permuted+noisy', 'linearly_transformed+truncated', ...
            'noisy+random_nan', 'noisy+nonquantifiable_constraints', 'perturbed_x0+permuted+noisy+truncated'}
    end
    methods (TestMethodSetup)
        function setupCase(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            testCase.Calls = struct('fun', 0, 'cub', 0, 'ceq', 0);
            testCase.Fresh = false;
        end
    end
    methods
        function value = counted(testCase, channel, x)
            testCase.Calls.(channel) = testCase.Calls.(channel) + 1;
            switch channel
                case 'fun', value = x' * x + 1e-3 * testCase.Fresh * testCase.Calls.fun;
                case 'cub', value = [x(1) - 1; x(2) - 2];
                otherwise, value = x(1) * x(2) - 0.3;
            end
        end
        function problem = problem(testCase)
            problem = Problem(struct('fun', @(x) testCase.counted('fun', x), 'cub', @(x) testCase.counted('cub', x), ...
                'ceq', @(x) testCase.counted('ceq', x), 'x0', [0.7; 1.9]));
        end
    end
    methods (Test)
        function oneCallForOneEvaluation(testCase, feature)
            featured = FeaturedProblem(testCase.problem(), Feature(feature), 100, 3);
            x = featured.x0;
            for channel = {'fun', 'cub', 'ceq'}
                testCase.Calls = struct('fun', 0, 'cub', 0, 'ceq', 0);
                for k = 0:9
                    featured.(channel{1})(x + 0.1 * k);
                end
                testCase.verifyEqual(testCase.Calls.(channel{1}), 10, channel{1});
            end
        end
        function theHistoryRecordsTheValueThatTheSolverSaw(testCase)
            % The objective gives another value at each call.
            testCase.Fresh = true;
            for feature = {'plain', 'permuted', 'permuted+perturbed_x0'} %#ok<FXSET>
                featured = FeaturedProblem(testCase.problem(), Feature(feature{1}), 100, 3);
                seen = arrayfun(@(k) featured.fun(featured.x0 + 0.1 * k), 0:9);
                testCase.verifyEqual(featured.fun_hist, seen, feature{1});
                % A value is used for one query only: the same point asked again is evaluated again.
                testCase.verifyNotEqual(featured.fun(featured.x0), featured.fun(featured.x0), feature{1});
            end
        end
        function aMeshWithoutGroundTruthReadsThePointAndItsImage(testCase)
            stage = struct('name', 'quantized', 'options', struct('mesh_size', 0.5, 'ground_truth', false));
            for feature = {{stage}, {struct('name', 'permuted'), stage}} %#ok<FXSET>
                featured = FeaturedProblem(testCase.problem(), Feature(feature{1}), 100, 3);
                testCase.Calls.fun = 0;
                featured.fun([0.9; 0.9]);
                testCase.verifyEqual(testCase.Calls.fun, 2);
                testCase.verifyEqual(featured.fun_hist, 1.62, 'AbsTol', 1e-12);
            end
        end
        function theHistoryKeepsTheConstraintsThatTheFeatureChanged(testCase)
            for feature = {'nonquantifiable_constraints', 'noisy+nonquantifiable_constraints'} %#ok<FXSET>
                featured = FeaturedProblem(testCase.problem(), Feature(feature{1}), 100, 3);
                testCase.verifyEqual(featured.cub([3; 1]), [1; 0], feature{1});
                testCase.verifyEqual(featured.cub_hist, [2; -1], feature{1});
            end
        end
    end
end
