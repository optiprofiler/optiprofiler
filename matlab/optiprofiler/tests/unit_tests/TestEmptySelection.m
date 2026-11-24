classdef TestEmptySelection < matlab.unittest.TestCase
%TESTEMPTYSELECTION A selection without any problem gives a warning and leaves no experiment folder.
%   Mirrors Python's test_empty_selection.py.
    properties
        OldCwd
        OldPath
        WorkDir
    end
    properties (TestParameter)
        silent = {true, false}
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            if exist(testCase.WorkDir, 'dir') == 7, rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = zero(fun, x0, varargin)
            x = zeros(size(x0));
            fun(x);
        end
        function names = entries(folder)
            listing = dir(folder);
            names = sort(setdiff({listing.name}, {'.', '..'}));
        end
    end
    methods (Static)
        function [solvers, options] = library(silent)
            % ROSENBR and BEALE of S2MPJ have two variables: no problem is left between 50 and 60.
            solvers = {@TestEmptySelection.stay, @TestEmptySelection.zero};
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'silent', silent);
        end
    end
    methods (Test)
        function runWithoutProblemsWarnsAndKeepsNoFolder(testCase, silent)
            [solvers, options] = TestEmptySelection.library(silent);
            out = fullfile(testCase.WorkDir, 'results');
            options.savepath = out;
            empty = options;
            empty.mindim = 50;
            empty.maxdim = 60;
            [scores, profile_scores, curves] = testCase.verifyWarning(@() benchmark(solvers, empty), 'MATLAB:benchmark:NoProblemSelected');
            testCase.verifyEqual(scores, [0; 0]);
            testCase.verifyEmpty(profile_scores);
            testCase.verifyEmpty(curves);
            % Neither the folder of the experiment nor the folder of the benchmark, which this call created, is left.
            testCase.verifyFalse(exist(fullfile(out, 'out'), 'dir') == 7);

            % A folder of the benchmark that holds an earlier experiment stays as it was.
            benchmark(solvers, options);
            before = TestEmptySelection.entries(fullfile(out, 'out'));
            testCase.assertNotEmpty(before);
            testCase.verifyWarning(@() benchmark(solvers, empty), 'MATLAB:benchmark:NoProblemSelected');
            testCase.verifyEqual(TestEmptySelection.entries(fullfile(out, 'out')), before);
        end
        function loadWithoutProblemsWarnsAndWritesNothing(testCase, silent)
            [solvers, options] = TestEmptySelection.library(true);
            options.savepath = testCase.WorkDir;
            options.benchmark_id = 'saved';
            benchmark(solvers, options);
            load_options = struct('load', 'latest', 'benchmark_id', 'saved', 'mindim', 50, 'maxdim', 60, 'silent', silent, ...
                'n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'savepath', fullfile(testCase.WorkDir, 'loaded'));
            [scores, profile_scores, curves] = testCase.verifyWarning(@() benchmark(load_options), 'MATLAB:loadResults:NoProblemSelected');
            testCase.verifyEmpty(scores);
            testCase.verifyEmpty(profile_scores);
            testCase.verifyEmpty(curves);
            % The checks of the options may create `savepath`; nothing is written into it.
            if exist(load_options.savepath, 'dir') == 7
                testCase.verifyEmpty(TestEmptySelection.entries(load_options.savepath));
            end
        end
        function scoreOnlyRunWithoutProblemsWarns(testCase)
            [solvers, options] = TestEmptySelection.library(true);
            options.savepath = fullfile(testCase.WorkDir, 'results');
            options.score_only = true;
            options.mindim = 50;
            options.maxdim = 60;
            scores = testCase.verifyWarning(@() benchmark(solvers, options), 'MATLAB:benchmark:NoProblemSelected');
            testCase.verifyEqual(scores, [0; 0]);
            if exist(options.savepath, 'dir') == 7
                testCase.verifyEmpty(TestEmptySelection.entries(options.savepath));
            end
        end
    end
end
