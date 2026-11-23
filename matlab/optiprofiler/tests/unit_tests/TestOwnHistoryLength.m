classdef TestOwnHistoryLength < matlab.unittest.TestCase
%TESTOWNHISTORYLENGTH A history plot drawn after solving uses the padded length of its own problem.
%   Drawn while a problem is solved, a history has ceil(max_eval_factor * n) columns. Drawn afterwards or
%   on load, it comes from an array padded to the budget of the largest problem of the library; with
%   that length the same data gave a coarser figure.

    properties (Access = private)
        CurrentDirectory
        OldPath
        WorkDir
        Length
        Load
    end

    methods (TestMethodSetup)
        function setupFunction(testCase)
            testCase.CurrentDirectory = pwd;
            testCase.OldPath = path;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.Length = @ownHistoryLength;
            testCase.Load = @loadResults;
            cd(testCase.CurrentDirectory);
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
        end
    end

    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.CurrentDirectory);
            path(testCase.OldPath);
            if exist(testCase.WorkDir, 'dir') == 7, rmdir(testCase.WorkDir, 's'); end
        end
    end

    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = halve(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
    end

    methods (Test)

        function smallProblemKeepsItsOwnBudget(testCase)
            % A library with a 2-variable and a 6-variable problem and max_eval_factor = 250: one array of
            % 1500 columns holds both; the 2-variable problem owns the first 500.
            testCase.verifyEqual(testCase.Length(1500, 250, 2, [100; 1]), 500);
            testCase.verifyEqual(testCase.Length(1500, 250, 6, [300; 1]), 1500);
        end

        function fractionalBudgetIsRoundedUp(testCase)
            testCase.verifyEqual(testCase.Length(100, 2.5, 3, [4; 4]), 8);
        end

        function evaluationsAreNeverCut(testCase)
            % A factor smaller than the one of the run (an older archive, a rounded factor) must not hide evaluations.
            testCase.verifyEqual(testCase.Length(1500, 10, 2, [100, 70; 1, 1]), 100);
        end

        function loadUsesTheFactorOfTheSavedRun(testCase)
            % The budget is 500 evaluations for ROSENBR (2 variables) and 1000 for ALLINITU (4): one array of
            % 1000 columns holds both. The saved data record the factor, and a load reads it there instead
            % of using the factor of its own call (the default, 500).
            options = struct('problem_names', {{'ROSENBR', 'ALLINITU'}}, 'maxdim', 4, 'max_eval_factor', 250, 'n_jobs', 1, ...
                'max_tol_order', 1, 'draw_hist_plots', 'none', 'silent', true, 'savepath', testCase.WorkDir);
            benchmark({@TestOwnHistoryLength.stay, @TestOwnHistoryLength.halve}, options);
            cd(testCase.WorkDir);
            load_options = struct('load', 'latest', 'benchmark_id', 'out', 'silent', true);
            loaded = testCase.Load(struct(), load_options);
            testCase.assertNumElements(loaded, 1);
            testCase.verifyEqual(loaded{1}.max_eval_factor, 250);
            testCase.verifyEqual(size(loaded{1}.fun_histories, 4), 1000);
            small = find(loaded{1}.problem_dims == 2, 1);
            testCase.verifyEqual(testCase.Length(1000, loaded{1}.max_eval_factor, 2, squeeze(loaded{1}.n_evals(small, :, :))), 500);

            % An experiment saved before the factor was recorded gives it through the length of its
            % histories and the largest dimension of the library, also when the load keeps ROSENBR only.
            archive = dir(fullfile(testCase.WorkDir, 'out', '*', 'test_log', 'data_for_loading.mat'));
            testCase.assertNumElements(archive, 1);
            archive = fullfile(archive.folder, archive.name);
            saved = load(archive);
            saved.results_plibs{1} = rmfield(saved.results_plibs{1}, 'max_eval_factor');
            save(archive, '-struct', 'saved', '-v7.3');
            loaded = testCase.Load(struct(), load_options);
            testCase.verifyEqual(loaded{1}.max_eval_factor, 250);
            loaded = testCase.Load(struct('maxdim', 2), load_options);
            testCase.verifyEqual(loaded{1}.problem_dims(:)', 2);
            testCase.verifyEqual(loaded{1}.max_eval_factor, 250);
        end

        function lengthStaysInsideTheArray(testCase)
            testCase.verifyEqual(testCase.Length(40, 500, 2, [40; 40]), 40);
            testCase.verifyEqual(testCase.Length(40, 500, 2, [0; 0]), 40);
            testCase.verifyEqual(testCase.Length(7, 0.1, 1, [0; 0]), 1);
        end

    end

end
