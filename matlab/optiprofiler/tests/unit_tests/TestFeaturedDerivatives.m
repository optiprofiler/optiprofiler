classdef TestFeaturedDerivatives < matlab.unittest.TestCase
%TESTFEATUREDDERIVATIVES The derivative methods of a featured problem follow the variables the solver works in.
%   Mirrors Python's test_featured_derivatives.py.
    properties (Constant)
        Dense = [2, 0, 1; 1, 1, 0; 0, 0, 1]
        Shift = [0.5; -0.5; 1]
        Point = [0.2; -0.3; 0.4]
    end
    methods (TestMethodSetup)
        function addSource(testCase)
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src')));
        end
    end
    methods (Static)
        function problem = smoothProblem(with_derivatives)
            s = struct('fun', @(x) sum(x.^4) + x(1) * x(2) + sin(x(3)), 'x0', [0.3; -0.4; 0.5], 'xl', -2 * ones(3, 1), 'xu', 2 * ones(3, 1), ...
                'cub', @(x) [x(1)^2 + x(2) * x(3) - 1; exp(x(1)) - x(3)], 'ceq', @(x) x(1) * x(2) * x(3) - 0.5);
            if with_derivatives
                s.grad = @(x) 4 * x.^3 + [x(2); x(1); cos(x(3))];
                s.hess = @(x) diag(12 * x.^2) + [0, 1, 0; 1, 0, 0; 0, 0, -sin(x(3))];
                s.jcub = @(x) [2 * x(1), x(3), x(2); exp(x(1)), 0, -1];
                s.hcub = @(x) {[2, 0, 0; 0, 0, 1; 0, 1, 0], [exp(x(1)), 0, 0; 0, 0, 0; 0, 0, 0]};
                s.jceq = @(x) [x(2) * x(3), x(1) * x(3), x(1) * x(2)];
                s.hceq = @(x) {[0, x(3), x(2); x(3), 0, x(1); x(2), x(1), 0]};
            end
            problem = Problem(s);
        end
        function [A, b, inverse] = denseWithShift(varargin)
            A = TestFeaturedDerivatives.Dense;
            b = TestFeaturedDerivatives.Shift;
            inverse = inv(A);
        end
        function feature = variableChange(name)
            switch name
                case 'custom'
                    feature = Feature('custom', struct('mod_affine', @TestFeaturedDerivatives.denseWithShift));
                case 'linearly_transformed'
                    feature = Feature('linearly_transformed', struct('rotated', true, 'condition_factor', 4));
                otherwise
                    feature = Feature(name);
            end
        end
        function J = centralDifferences(fun, y)
            % One row per output, one column per variable.
            h = 1e-5;
            J = [];
            for k = 1:numel(y)
                e = zeros(size(y));
                e(k) = h;
                upper = fun(y + e);
                lower = fun(y - e);
                J(:, k) = (upper(:) - lower(:)) / (2 * h); %#ok<AGROW>
            end
        end
    end
    methods (Test)
        function everyDerivativeFollowsTheChainRule(testCase)
            names = {'custom', 'linearly_transformed', 'permuted'};
            y = testCase.Point;
            for i = 1:numel(names)
                problem = TestFeaturedDerivatives.smoothProblem(true);
                % The first seed for which the change of variables is not the identity.
                for seed = 5:25
                    featured = FeaturedProblem(problem, TestFeaturedDerivatives.variableChange(names{i}), 10000, seed);
                    [A, b] = featured.feature.modifier_affine(featured.seed, problem);
                    if ~isequal(A, eye(3)), break; end
                end
                testCase.assertFalse(isequal(A, eye(3)), names{i});
                x = A * y + b;
                % Exactly the chain rule of x = A * y + b ...
                testCase.verifyEqual(featured.grad(y), A' * problem.grad(x), 'AbsTol', 1e-12, names{i});
                testCase.verifyEqual(featured.hess(y), A' * problem.hess(x) * A, 'AbsTol', 1e-12, names{i});
                testCase.verifyEqual(featured.jcub(y), problem.jcub(x) * A, 'AbsTol', 1e-12, names{i});
                testCase.verifyEqual(featured.jceq(y), problem.jceq(x) * A, 'AbsTol', 1e-12, names{i});
                returned = [featured.hcub(y), featured.hceq(y)];
                original = [problem.hcub(x), problem.hceq(x)];
                testCase.assertNumElements(returned, 3);
                for k = 1:3
                    testCase.verifyEqual(returned{k}, A' * original{k} * A, 'AbsTol', 1e-12, names{i});
                end
                % ... which is what the functions the solver evaluates vary by.
                testCase.verifyEqual(featured.grad(y)', TestFeaturedDerivatives.centralDifferences(@(z) featured.fun(z), y), 'AbsTol', 1e-6, 'RelTol', 1e-6, names{i});
                testCase.verifyEqual(featured.hess(y), TestFeaturedDerivatives.centralDifferences(@(z) featured.grad(z), y), 'AbsTol', 1e-5, 'RelTol', 1e-6, names{i});
                testCase.verifyEqual(featured.jcub(y), TestFeaturedDerivatives.centralDifferences(@(z) featured.cub(z), y), 'AbsTol', 1e-6, 'RelTol', 1e-6, names{i});
                testCase.verifyEqual(featured.jceq(y), TestFeaturedDerivatives.centralDifferences(@(z) featured.ceq(z), y), 'AbsTol', 1e-6, 'RelTol', 1e-6, names{i});
            end
        end
        function absentDerivativesStayAbsentAndPointsAreChecked(testCase)
            y = testCase.Point;
            bare = TestFeaturedDerivatives.smoothProblem(false);
            featured = FeaturedProblem(bare, TestFeaturedDerivatives.variableChange('custom'), 10, 5);
            testCase.verifyEmpty(featured.grad(y));
            testCase.verifyEmpty(featured.hess(y));
            testCase.verifyEmpty(featured.jcub(y));
            testCase.verifyEmpty(featured.jceq(y));
            testCase.verifyEmpty(featured.hcub(y));
            testCase.verifyEmpty(featured.hceq(y));
            % A point of the wrong size gets the error of Problem.
            testCase.verifyError(@() featured.grad([0.1; 0.2]), 'MATLAB:Problem:WrongSizeInputForGRAD');
        end
        function otherFeaturesKeepTheDerivativesOfTheProblem(testCase)
            % These features change values or the initial point, never the variables: the derivative
            % methods describe the original problem, as before.
            names = {'plain', 'noisy', 'truncated', 'perturbed_x0', 'random_nan', 'quantized'};
            y = testCase.Point;
            problem = TestFeaturedDerivatives.smoothProblem(true);
            for i = 1:numel(names)
                featured = FeaturedProblem(problem, Feature(names{i}), 10, 5);
                testCase.verifyEqual(featured.grad(y), problem.grad(y), names{i});
                testCase.verifyEqual(featured.hess(y), problem.hess(y), names{i});
                testCase.verifyEqual(featured.jcub(y), problem.jcub(y), names{i});
                testCase.verifyEqual(featured.jceq(y), problem.jceq(y), names{i});
                testCase.verifyEqual(featured.hcub(y), problem.hcub(y), names{i});
                testCase.verifyEqual(featured.hceq(y), problem.hceq(y), names{i});
            end
        end
    end
end
