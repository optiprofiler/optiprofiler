classdef TestQuantizedTies < matlab.unittest.TestCase
%TESTQUANTIZEDTIES The quantized feature snaps a point half way between two mesh points away from zero.
%   The same points and values as in Python's test_quantized_ties.py: the two languages agree.
    methods (Static)
        function value = snapped(point, options)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            problem = Problem(struct('fun', @(x) x(1), 'x0', 0, 'name', 'first'));
            featured = FeaturedProblem(problem, Feature('quantized', options), 100, 0);
            value = featured.fun(point);
        end
    end
    methods (Test)
        function absoluteMeshTiesGoAwayFromZero(testCase)
            points = [0.125, 0.375, 0.625, 0.875, -0.125, -0.375, -0.625, -0.875, 0.1, 0.13, -0.37, 0, 0.25, 0.25 * 0.49999999999999994];
            expected = [0.25, 0.5, 0.75, 1, -0.25, -0.5, -0.75, -1, 0, 0.25, -0.25, 0, 0.25, 0];
            for i = 1:numel(points)
                testCase.verifyEqual(TestQuantizedTies.snapped(points(i), struct('mesh_size', 0.25)), expected(i), sprintf('point %g', points(i)));
            end
        end
        function relativeMeshTiesGoAwayFromZero(testCase)
            points = [0.75, -0.75, 0.25, 2.5, 3.5];
            expected = [1, -1, 0.5, 2.5, 3.5];
            for i = 1:numel(points)
                testCase.verifyEqual(TestQuantizedTies.snapped(points(i), struct('mesh_size', 0.5, 'mesh_type', 'relative')), expected(i), sprintf('point %g', points(i)));
            end
        end
    end
end
