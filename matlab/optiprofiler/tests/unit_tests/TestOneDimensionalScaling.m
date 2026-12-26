classdef TestOneDimensionalScaling < matlab.unittest.TestCase
    % The scaling of the linearly_transformed feature on a problem of one variable, the same in
    % MATLAB and Python (test_one_dimensional_scaling.py).

    properties (Constant)
        % condition_factor and the factor of the variable, 2^sqrt(condition_factor / 8).
        Factors = [0, 1; 2, 1.4142135623730951; 8, 2; 50, 5.656854249492381; 72, 8]
    end
    methods (Test)
        function theVariableIsMultipliedByTheLargestFactor(testCase)
            p = Problem(struct('fun', @(x) (x(1) - 1)^2, 'x0', 3, 'xl', -1, 'xu', 5, 'aub', 2, 'bub', 7));
            for row = testCase.Factors'
                factor = row(2);
                f = Feature('linearly_transformed', struct('rotated', false, 'condition_factor', row(1)));
                featured = FeaturedProblem(p, f, 10, 0);
                testCase.verifyEqual([featured.x0, featured.xl, featured.xu], [3, -1, 5] / factor, 'RelTol', 1e-15);
                testCase.verifyEqual(featured.aub, 2 * factor, 'RelTol', 1e-15);
                testCase.verifyEqual(featured.fun(4), (4 * factor - 1)^2, 'RelTol', 1e-14);
            end
        end

        function theRotationOfOneVariableIsARandomSign(testCase)
            f = Feature('linearly_transformed', struct('condition_factor', 8));
            p = Problem(struct('fun', @(x) x(1)^2, 'x0', 3));
            starts = arrayfun(@(seed) FeaturedProblem(p, f, 10, seed).x0, 0:9);
            testCase.verifyEqual(unique(round(starts, 12)), [-1.5, 1.5]);
        end

        function moreVariablesAreScaledAsBefore(testCase)
            p = Problem(struct('fun', @(x) x' * x, 'x0', ones(3, 1)));
            featured = FeaturedProblem(p, Feature('linearly_transformed', struct('rotated', false, 'condition_factor', 2)), 10, 0);
            testCase.verifyEqual(1 ./ featured.x0, 2.^(sqrt(3) / 2 * [-1; 0; 1]), 'RelTol', 1e-14);
        end
    end
end
