classdef TestComplexObjective < matlab.unittest.TestCase
%TESTCOMPLEXOBJECTIVE An objective value that is not a real number is recorded as NaN.
%   MATLAB returns a complex number for the square root or a fractional power of a negative
%   number. Such a value was stored in the histories and entered the profiles.

    methods (TestClassSetup)
        function addSource(~)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
        end
    end

    methods (Static)
        function f = root(x)
            f = sqrt(x(1)) + x(2) ^ 2;
        end
    end

    methods (Test)

        function complexValueGivesNaN(testCase)
            p = Problem(struct('fun', @TestComplexObjective.root, 'x0', [1; 1]));
            testCase.verifyEqual(p.fun([4; 1]), 3);
            value = p.fun([-4; 1]);
            testCase.verifyTrue(isreal(value));
            testCase.verifyTrue(isnan(value));
        end

        function historyStaysReal(testCase)
            p = Problem(struct('fun', @TestComplexObjective.root, 'x0', [1; 1]));
            fp = FeaturedProblem(p, Feature('plain'), 10, 0);
            fp.fun([-4; 1]);
            fp.fun([4; 1]);
            testCase.verifyTrue(isreal(fp.fun_hist));
            testCase.verifyTrue(isnan(fp.fun_hist(1)));
            testCase.verifyEqual(fp.fun_hist(2), 3);
        end

    end

end
