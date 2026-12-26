classdef TestTieProfiles < matlab.unittest.TestCase
%TESTTIEPROFILES Profiles of solvers that tie on every problem they both solve have a scale of 1.
%   When no ratio of the work of two solvers differs from 1, no ratio sets the scale of the
%   log-ratio profile or of the logarithmic axis of the performance profile. The scale is then 1,
%   not machine epsilon. The same cases and values as in the Python tests of the tie profiles.
    properties (Access = private)
        CurrentDirectory
        LogRatioAxes
        ExtendedAxes
    end
    methods (TestMethodSetup)
        function takePrivateFunctions(testCase)
            testCase.CurrentDirectory = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.LogRatioAxes = @getLogRatioProfileAxes;
            testCase.ExtendedAxes = @getExtendedPerformancesDataProfileAxes;
            cd(testCase.CurrentDirectory);
        end
    end
    methods (Static)
        function curves = emptyCurves()
            curves = struct('perf', {cell(2, 2)}, 'data', {cell(2, 2)}, 'log_ratio', {cell(1, 2)});
        end
        function area = integral(curve)
            % The score of a step function with the weight 1.
            area = sum(diff(curve(1, :)) .* curve(2, 1:end - 1));
        end
        function x = halve(fun, x0, varargin)
            for k = 0:29
                x = x0 / 2^k;
                fun(x);
            end
        end
        function x = also(fun, x0, varargin)
            x = TestTieProfiles.halve(fun, x0);
        end
    end
    methods (Test)
        function logRatioOfTiesHasTheScaleOne(testCase)
            % Two problems on which the solvers need the same work, and one that the first solver
            % alone solves: its bar goes down to -1.1, not to -1.1 times machine epsilon.
            work = [5, 5; 7, 7; 3, NaN];
            [x, y, ratio_max, n_fail, curves] = testCase.LogRatioAxes(work, TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max, 1);
            testCase.verifyEqual(n_fail, 0);
            testCase.verifyEqual(x', 1:3);
            testCase.verifyEqual(y', [-1.1, 0, 0]);
            testCase.verifyEqual(curves.log_ratio{1}, [1; -1.1]);
            testCase.verifyEqual(size(curves.log_ratio{2}), [2, 0]);
        end
        function logRatioWithoutCommonProblemHasTheScaleOne(testCase)
            work = [3, NaN; NaN, 4; NaN, NaN];
            [~, y, ratio_max, n_fail] = testCase.LogRatioAxes(work, TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max, 1);
            testCase.verifyEqual(n_fail, 1);
            testCase.verifyEqual(y', [-1.1, -1.1, 1.1, 1.1]);
        end
        function logRatioThatDiffersKeepsItsOwnScale(testCase)
            work = [4, 16; 6, 6; 3, NaN];
            [~, y, ratio_max] = testCase.LogRatioAxes(work, TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max, 2);
            testCase.verifyEqual(y', [-2.2, -2, 0]);
        end
        function performanceAxisOfTiesSpansOneUnit(testCase)
            work = [5, 5; 7, 7; 3, NaN];
            dimensions = [2; 3; 2];
            [x_perf, y_perf, ratio_max_perf] = testCase.ExtendedAxes(work, dimensions, struct('semilogx', true), TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max_perf, 1);
            % The axis starts at log2(1) = 0 and ends at 1.1; the problem that the second solver
            % does not solve lies at the end.
            testCase.verifyEqual(x_perf(:, 1)', [0, 0, 0, 0, 1.1]);
            testCase.verifyEqual(x_perf(:, 2)', [0, 0, 0, 1.1, 1.1]);
            testCase.verifyEqual(y_perf(end, :), [1, 2 / 3], 'AbsTol', 1e-15);
            % Without the logarithm the ratios themselves set the scale, as before.
            [x_perf, ~, ratio_max_perf] = testCase.ExtendedAxes(work, dimensions, struct('semilogx', false), TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max_perf, 1);
            testCase.verifyEqual(x_perf(:, 2)', [1, 1, 1, 1.1, 1.1]);
        end
        function performanceAxisThatDiffersKeepsItsOwnScale(testCase)
            work = [4, 16; 6, 6; 3, NaN];
            [~, ~, ratio_max_perf] = testCase.ExtendedAxes(work, [2; 3; 2], struct('semilogx', true), TestTieProfiles.emptyCurves());
            testCase.verifyEqual(ratio_max_perf, 2);
        end
        function scoresOfTiesAreTheSharesOfSolvedProblems(testCase)
            % The scores are integrals over the axis, so they take its scale; their ratio, which
            % is what the normalized scores are, does not depend on it.
            work = [5, 5; 7, 7; 3, NaN];
            [~, ~, ~, ~, ~, ~, curves] = testCase.ExtendedAxes(work, [2; 3; 2], struct('semilogx', true), TestTieProfiles.emptyCurves());
            first = TestTieProfiles.integral(curves.perf{1, 2});
            second = TestTieProfiles.integral(curves.perf{2, 2});
            testCase.verifyEqual(first, 1.1, 'RelTol', 1e-15);
            testCase.verifyEqual(second / first, 2 / 3, 'RelTol', 1e-15);
        end
        function equalSolversShareTheScaleOne(testCase)
            % Both solve every problem with the same work, so that both curves of the performance profile
            % are 1 from the ratio 1 to the end of the axis, log2(ratio) = 1.1.
            [~, profile_scores] = benchmark({@TestTieProfiles.halve, @TestTieProfiles.also}, struct('plibs', {{'custom'}}, ...
                'ptype', 'u', 'maxdim', 2, 'max_tol_order', 1, 'n_jobs', 1, 'normalized_scores', false, 'score_only', true, 'silent', true));
            testCase.verifyEqual(profile_scores(:, 1, 1, 1), [1.1; 1.1], 'RelTol', 1e-12);
        end
    end
end
