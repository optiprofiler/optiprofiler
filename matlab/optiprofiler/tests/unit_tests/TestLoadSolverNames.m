classdef TestLoadSolverNames < matlab.unittest.TestCase
%TESTLOADSOLVERNAMES A load that renames the solvers uses the new names in the whole new experiment.
%   Mirrors Python's test_load_solver_names.py.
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
        function x = half(fun, x0, varargin)
            x = x0 / 2;
            fun(x);
        end
    end
    methods (Access = private)
        function saveExperiment(testCase)
            benchmark({@TestLoadSolverNames.stay, @TestLoadSolverNames.zero, @TestLoadSolverNames.half}, ...
                struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'solver_names', {{'stay', 'zero', 'half'}}, 'n_jobs', 1, 'max_tol_order', 1, ...
                'max_eval_factor', 2, 'draw_hist_plots', 'none', 'silent', true, 'savepath', testCase.WorkDir, 'benchmark_id', 'saved'));
        end
        function [scores, experiment, record] = loadExperiment(testCase, name, options)
            % The scores of a load, the folder of the new experiment and its saved record.
            options.load = 'latest';
            options.benchmark_id = 'saved';
            options.savepath = fullfile(testCase.WorkDir, name);
            options.max_tol_order = 1;
            options.n_jobs = 1;
            options.draw_hist_plots = 'none';
            options.silent = true;
            scores = benchmark(options);
            saved = dir(fullfile(options.savepath, 'saved'));
            saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
            testCase.assertNumElements(saved, 1);
            experiment = fullfile(saved.folder, saved.name);
            data = load(fullfile(experiment, 'test_log', 'data_for_loading.mat'));
            record = data.results_plibs{1};
        end
    end
    methods (Test)
        function renamingLoadUsesTheNewNamesEverywhere(testCase)
            testCase.saveExperiment();
            [scores, experiment, record] = testCase.loadExperiment('renamed', struct('solver_names', {{'first', 'second', 'third'}}));
            [~, folder] = fileparts(experiment);
            testCase.verifyTrue(startsWith(folder, 'first_second_third_'));
            text = fileread(fullfile(experiment, 'test_log', 'report.txt'));
            testCase.verifySubstring(text, sprintf('Solver names:            first, second, third\n'));
            testCase.verifySubstring(text, sprintf('Source solver names:     stay, zero, half\n'));
            testCase.verifyEmpty(strfind(strrep(text, sprintf('Source solver names:     stay, zero, half\n'), ''), 'stay'));
            testCase.verifyEqual(reshape(record.solver_names, 1, []), {'first', 'second', 'third'});
            testCase.verifyEqual(reshape(record.source_solver_names, 1, []), {'stay', 'zero', 'half'});

            % A load of the new experiment shows the new names, and keeps the names of the run through a
            % selection of solvers and a second renaming.
            cd(fullfile(testCase.WorkDir, 'renamed'));
            [again, experiment, record] = testCase.loadExperiment('again', struct());
            testCase.verifyEqual(again, scores);
            [~, folder] = fileparts(experiment);
            testCase.verifyTrue(startsWith(folder, 'first_second_third_'));
            testCase.verifyEqual(reshape(record.solver_names, 1, []), {'first', 'second', 'third'});
            [~, experiment, record] = testCase.loadExperiment('selected', struct('solvers_to_load', [3, 1], 'solver_names', {{'c', 'a'}}));
            [~, folder] = fileparts(experiment);
            testCase.verifyTrue(startsWith(folder, 'c_a_'));
            testCase.verifyEqual(reshape(record.solver_names, 1, []), {'c', 'a'});
            testCase.verifyEqual(reshape(record.source_solver_names, 1, []), {'half', 'stay'});
            testCase.verifySubstring(fileread(fullfile(experiment, 'test_log', 'report.txt')), sprintf('Source solver names:     half, stay\n'));
        end
        function loadWithoutNewNamesRecordsNoSourceNames(testCase)
            testCase.saveExperiment();
            [~, experiment, record] = testCase.loadExperiment('same', struct());
            text = fileread(fullfile(experiment, 'test_log', 'report.txt'));
            testCase.verifySubstring(text, sprintf('Solver names:            stay, zero, half\n'));
            testCase.verifyEmpty(strfind(text, 'Source solver names'));
            testCase.verifyFalse(isfield(record, 'source_solver_names'));
            % The names of the run given again are not a renaming either.
            [~, ~, record] = testCase.loadExperiment('given', struct('solver_names', {{'stay', 'zero', 'half'}}));
            testCase.verifyFalse(isfield(record, 'source_solver_names'));
        end
    end
end
