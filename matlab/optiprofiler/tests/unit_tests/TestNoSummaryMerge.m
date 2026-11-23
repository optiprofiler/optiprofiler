classdef TestNoSummaryMerge < matlab.unittest.TestCase
%TESTNOSUMMARYMERGE With every summarize option off no summary exists, and none is merged.
%   Merging was attempted all the same; its failure was reported with a warning, a file
%   pdf_merge_failure.txt and a page summary.html saying that the PDF aggregation failed.
    properties
        OldCwd
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            if exist(testCase.WorkDir, 'dir'), rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = half(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
        function [printed, experiment] = runOnce(savepath, summarize)
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'silent', true, 'draw_hist_plots', 'none', 'savepath', savepath, 'summarize_performance_profiles', summarize, ...
                'summarize_data_profiles', summarize, 'summarize_log_ratio_profiles', false);
            solvers = {@TestNoSummaryMerge.stay, @TestNoSummaryMerge.half};
            printed = evalc('benchmark(solvers, options);');
            saved = dir(fullfile(savepath, 'out'));
            saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
            experiment = fullfile(saved(end).folder, saved(end).name);
        end
    end
    methods (Test)
        function nothingIsMergedWithoutSummaries(testCase)
            [printed, experiment] = TestNoSummaryMerge.runOnce(fullfile(testCase.WorkDir, 'bare'), false);
            testCase.verifyEmpty(strfind(printed, 'Could not merge'));
            testCase.verifyEmpty(dir(fullfile(experiment, 'summary_*.pdf')));
            testCase.verifyEqual(exist(fullfile(experiment, 'test_log', 'pdf_merge_failure.txt'), 'file'), 0);
            testCase.verifyEqual(exist(fullfile(experiment, 'summary.html'), 'file'), 0);
            testCase.verifyEqual(exist(fullfile(testCase.WorkDir, 'bare', 'out', 'summary.pdf'), 'file'), 0);
        end
        function summariesAreMergedWhenTheyExist(testCase)
            [printed, experiment] = TestNoSummaryMerge.runOnce(fullfile(testCase.WorkDir, 'full'), true);
            testCase.verifyEmpty(strfind(printed, 'Could not merge'));
            testCase.verifyNumElements(dir(fullfile(experiment, 'summary_*.pdf')), 1);
            testCase.verifyEqual(exist(fullfile(testCase.WorkDir, 'full', 'out', 'summary.pdf'), 'file'), 2);
        end
    end
end
