classdef TestOutputWithoutEvaluation < matlab.unittest.TestCase
%TESTOUTPUTWITHOUTEVALUATION An output obtained without any evaluation counts as one evaluation in output-based profiles.
%   Mirrors Python's test_output_without_evaluation.py.
    methods (Static)
        function x = noEvaluation(~, x0, varargin)
            x = x0;
        end
        function x = oneEvaluation(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
    end
    methods (Test)
        function outputWithoutEvaluationHasOneUnitOfWork(testCase)
            % No solver improves on the initial point, so both outputs pass every tolerance. The first solver
            % reaches its output with no evaluation at all: with zero work the performance ratios were 0/0 and 1/0.
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 2, 'score_only', true, 'silent', true);
            [~, profile_scores, curves] = benchmark({@TestOutputWithoutEvaluation.noEvaluation, @TestOutputWithoutEvaluation.oneEvaluation}, options);
            testCase.verifyTrue(all(isfinite(profile_scores(:))));
            kinds = {'perf', 'data'};
            for i_tol = 1:numel(curves)
                for k = 1:numel(kinds)
                    solver_curves = curves{i_tol}.out.(kinds{k});
                    for j = 1:numel(solver_curves)
                        curve = solver_curves{j};
                        testCase.verifyTrue(all(isfinite(curve(:))));
                        testCase.verifyGreaterThanOrEqual(diff(curve(1, :)), 0);
                        % Both solvers solve both problems with the same work.
                        testCase.verifyEqual(curve(2, end), 1);
                    end
                end
                performance = curves{i_tol}.out.perf;
                for j = 1:numel(performance)
                    % Every performance ratio is one: the curve steps at zero on the logarithmic axis,
                    % which then ends at 1.1.
                    testCase.verifyLessThan(abs(performance{j}(1, 1:end - 1)), 1e-12);
                    testCase.verifyEqual(performance{j}(1, end), 1.1, 'AbsTol', 1e-12);
                end
            end
            % Equal work: the two output-based performance and data profiles coincide.
            testCase.verifyEqual(squeeze(profile_scores(1, :, 2, 1:2)), squeeze(profile_scores(2, :, 2, 1:2)));
        end
    end
end
