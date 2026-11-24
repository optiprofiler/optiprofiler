classdef TestLoadUnusedArguments < matlab.unittest.TestCase
%TESTLOADUNUSEDARGUMENTS A load names the options that it cannot apply.
%   Mirrors Python's test_load_unused_arguments.py.
    properties
        OldCwd
        OldPath
        WorkDir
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
    end
    methods (Access = private)
        function saveExperiment(testCase)
            benchmark({@TestLoadUnusedArguments.stay, @TestLoadUnusedArguments.zero}, struct( ...
                'problem_names', {{'ROSENBR', 'BEALE', 'CLIFF'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'silent', true, 'savepath', testCase.WorkDir, 'benchmark_id', 'saved'));
        end
        function options = loadOptions(testCase, name)
            options = struct('load', 'latest', 'benchmark_id', 'saved', 'savepath', fullfile(testCase.WorkDir, name), ...
                'max_tol_order', 1, 'n_jobs', 1, 'draw_hist_plots', 'none', 'silent', true);
        end
    end
    methods (Test)
        function loadWithoutUnusedOptionsIsQuiet(testCase)
            testCase.saveExperiment();
            scores = testCase.verifyWarningFree(@() benchmark(testCase.loadOptions('plain')));
            testCase.verifyEqual(benchmark(testCase.loadOptions('again')), scores);
        end
        function loadNamesTheOptionsItCannotApply(testCase)
            testCase.saveExperiment();
            scores = benchmark(testCase.loadOptions('reference'));
            options = testCase.loadOptions('unused');
            options.n_runs = 1;
            options.seed = 5;
            options.project_x0 = true;
            options.solver_isrand = [true, false];
            options.max_eval_factor = 9;
            options.solver_verbose = 0;
            lastwarn('');
            unused = testCase.verifyWarning(@() benchmark(options), 'MATLAB:benchmark:OptionsNotAppliedByLoad');
            testCase.verifyEqual(unused, scores);
            testCase.verifySubstring(lastwarn, 'are not applied: n_runs, seed, project_x0, solver_isrand, max_eval_factor, solver_verbose. The results');
            % The options of a feature belong to the runs too; `feature_name` alone labels a load.
            options = testCase.loadOptions('feature');
            options.feature_name = 'noisy';
            options.noise_level = 0.5;
            testCase.verifyEqual(testCase.verifyWarning(@() benchmark(options), 'MATLAB:benchmark:OptionsNotAppliedByLoad'), scores);
        end
        function loadSaysWhenThereIsNoPlainRunToUse(testCase)
            testCase.saveExperiment();
            scores = benchmark(testCase.loadOptions('reference'));
            options = testCase.loadOptions('plain_requested');
            options.run_plain = true;
            testCase.verifyEqual(testCase.verifyWarning(@() benchmark(options), 'MATLAB:benchmark:NoPlainRunInLoadedExperiment'), scores);
        end
        function reportOfALoadNamesItsSelection(testCase)
            % Options that select problems are applied by a load, and the report of the new experiment says so.
            testCase.saveExperiment();
            options = testCase.loadOptions('names');
            options.problem_names = {'ROSENBR', 'BEALE'};
            benchmark(options);
            report = dir(fullfile(testCase.WorkDir, 'names', '**', 'report.txt'));
            testCase.assertNumElements(report, 1);
            text = fileread(fullfile(report.folder, report.name));
            testCase.verifySubstring(text, sprintf('Problem names from user: ROSENBR, BEALE\n'));
            testCase.verifySubstring(text, sprintf('Exclude list from user:  This part is empty.\n'));
            options = testCase.loadOptions('excluded');
            options.excludelist = {'BEALE'};
            benchmark(options);
            report = dir(fullfile(testCase.WorkDir, 'excluded', '**', 'report.txt'));
            testCase.assertNumElements(report, 1);
            text = fileread(fullfile(report.folder, report.name));
            testCase.verifySubstring(text, sprintf('Problem names from user: ROSENBR, BEALE, CLIFF\n'));
            testCase.verifySubstring(text, sprintf('Exclude list from user:  BEALE\n'));
        end
    end
end
