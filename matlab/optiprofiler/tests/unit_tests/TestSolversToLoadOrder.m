classdef TestSolversToLoadOrder < matlab.unittest.TestCase
%TESTSOLVERSTOLOADORDER A load takes the solvers in the order of solvers_to_load, as Python does.
%   The saved experiment is synthesized (see TestLoadReplot.makeExperiment), so no solver runs.

    properties (Access = private)
        CurrentDirectory
        WorkDir
    end

    methods (TestMethodSetup)
        function setupWorkDir(testCase)
            testCase.CurrentDirectory = pwd;
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            cd(testCase.WorkDir);
        end
    end

    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.CurrentDirectory);
            if exist(testCase.WorkDir, 'dir')
                try
                    rmdir(testCase.WorkDir, 's');
                catch
                end
            end
        end
    end

    methods (Static)
        function scores = loaded(varargin)
            options = struct('load', 'latest', 'benchmark_id', 'bench', 'max_tol_order', 2, 'score_only', true, 'silent', true);
            for i = 1:2:numel(varargin)
                options.(varargin{i}) = varargin{i + 1};
            end
            scores = benchmark(options);
        end
    end

    methods (Test)
        function solversAreLoadedInTheOrderGiven(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            all_scores = TestSolversToLoadOrder.loaded('normalized_scores', false);
            first_and_third = TestSolversToLoadOrder.loaded('solvers_to_load', [1, 3], 'normalized_scores', false);
            third_and_first = TestSolversToLoadOrder.loaded('solvers_to_load', [3, 1], 'normalized_scores', false);
            % The request [3, 1] puts the third solver first: its scores come first.
            testCase.verifyEqual(third_and_first(:), flipud(first_and_third(:)));
            testCase.assertNotEqual(first_and_third(1), first_and_third(2), 'The test needs two solvers with different scores.');
            testCase.verifySize(all_scores(:), [3, 1]);
        end

        function repeatedIndexIsRejected(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            testCase.verifyError(@() TestSolversToLoadOrder.loaded('solvers_to_load', [1, 1, 2]), ...
                'MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid');
        end
    end
end
