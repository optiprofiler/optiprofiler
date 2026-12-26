classdef TestQuantizedConstraintBudget < matlab.unittest.TestCase
%TESTQUANTIZEDCONSTRAINTBUDGET Pins a known issue, so that this branch keeps the results of the paper.
%   With the feature 'quantized', ground_truth true and nonlinear constraints, the violations in the
%   history are read through the functions of the solver and use up its budget of constraint
%   evaluations. Python 1.3.7 and 2.x read them apart from this budget, so their histories differ.
    methods (Test)
        function theHistoryUsesTheBudgetOfTheSolver(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            problem = Problem(struct('fun', @(x) x(1), 'x0', 0, 'cub', @(x) x(1) - 1));
            feature = Feature('quantized', struct('mesh_size', 1, 'ground_truth', true));
            % Within the budget the violation belongs to the point of the evaluation.
            featured = FeaturedProblem(problem, feature, 3, 0);
            featured.fun(5);
            testCase.verifyEqual(featured.maxcv_hist, 4);
            % After three evaluations of the constraint, the budget, it is that of the last of them.
            featured = FeaturedProblem(problem, feature, 3, 0);
            for x = 1:3, featured.cub(x); end
            featured.fun(5);
            testCase.verifyEqual(featured.maxcv_hist, 2);
            % After six, two times the budget, there is none.
            featured = FeaturedProblem(problem, feature, 3, 0);
            for x = 1:6, featured.cub(x); end
            featured.fun(5);
            testCase.verifyEqual(featured.maxcv_hist, NaN);
            % The feature with ground_truth false is not affected.
            featured = FeaturedProblem(problem, Feature('quantized', struct('mesh_size', 1, 'ground_truth', false)), 3, 0);
            for x = 1:6, featured.cub(x); end
            featured.fun(5);
            testCase.verifyEqual(featured.maxcv_hist, 4);
        end
    end
end
