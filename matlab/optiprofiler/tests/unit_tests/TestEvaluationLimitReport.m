classdef TestEvaluationLimitReport < matlab.unittest.TestCase
%TESTEVALUATIONLIMITREPORT The report lists the runs stopped at two times the budget apart from the failures of a solver.
%   Mirrors Python's test_evaluation_limit_report.py.
    properties
        OldCwd
        OldPath
        WorkDir
    end
    properties (Constant)
        Abnormal = '## Solver runs that terminated abnormally'
        Stopped = '## Solver runs stopped by OptiProfiler at two times the maximum number of evaluations'
        Fallback = '## Solver runs using the initial point as output fallback'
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
        function x = never_stops(fun, x0, varargin)
            x = x0;
            while true
                x = 0.9 * x;
                fun(x);
            end
        end
        function x = breaks(fun, x0, varargin)
            fun(x0);
            x = x0;
            error('TestEvaluationLimitReport:broken', 'the solver broke down');
        end
        function x = handles_the_stop(fun, x0, varargin)
            x = x0;
            try
                while true
                    x = 0.9 * x;
                    fun(x);
                end
            catch
            end
        end
        function x = halves(fun, x0, varargin)
            x = x0 / 2;
            fun(x);
        end
        function [names, body] = section(experiment, title)
            % The solvers named in one section of the report, and the text of the section.
            text = fileread(fullfile(experiment, 'test_log', 'report.txt'));
            start = strfind(text, title);
            assert(isscalar(start), 'The report has no section "%s".', title);
            body = text(start:end);
            next = strfind(body(4:end), sprintf('\n## '));
            if ~isempty(next), body = body(1:next(1) + 3); end
            tokens = regexp(body, 'solver = (\S+)', 'tokens');
            names = unique(cellfun(@(t) t{1}, tokens, 'UniformOutput', false));
        end
        function experiment = experimentIn(folder)
            saved = dir(folder);
            saved = saved(~ismember({saved.name}, {'.', '..'}) & [saved.isdir]);
            assert(isscalar(saved));
            experiment = fullfile(saved.folder, saved.name);
        end
    end
    methods (Static)
        function options = library()
            % ROSENBR and BEALE of S2MPJ, two variables each.
            options = struct('n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'silent', true);
        end
    end
    methods (Test)
        function reportSeparatesStoppedRunsFromFailedSolvers(testCase)
            options = TestEvaluationLimitReport.library();
            run_options = options;
            run_options.problem_names = {'ROSENBR', 'BEALE'};
            run_options.max_eval_factor = 3;
            run_options.savepath = testCase.WorkDir;
            run_options.benchmark_id = 'saved';
            run_options.solver_names = {'never_stops', 'breaks', 'handles_the_stop', 'halves'};
            solver_scores = benchmark({@TestEvaluationLimitReport.never_stops, @TestEvaluationLimitReport.breaks, ...
                @TestEvaluationLimitReport.handles_the_stop, @TestEvaluationLimitReport.halves}, run_options);
            experiment = TestEvaluationLimitReport.experimentIn(fullfile(testCase.WorkDir, 'saved'));
            testCase.verifyEqual(TestEvaluationLimitReport.section(experiment, testCase.Abnormal), {'breaks'});
            [names, body] = TestEvaluationLimitReport.section(experiment, testCase.Stopped);
            testCase.verifyEqual(names, {'never_stops'});
            testCase.verifySubstring(body, 'ROSENBR');
            testCase.verifySubstring(body, 'BEALE');
            % Both kinds of run have no output; a solver that handles the stop and returns a point has one.
            testCase.verifyEqual(TestEvaluationLimitReport.section(experiment, testCase.Fallback), {'breaks', 'never_stops'});
            archive = fullfile(experiment, 'test_log', 'data_for_loading.mat');
            saved = load(archive);
            testCase.verifyEqual(saved.results_plibs{1}.solver_evaluation_limit_stops(:, :, 1), logical([1, 0, 0, 0; 1, 0, 0, 0]));
            testCase.verifyEqual(logical(saved.results_plibs{1}.solver_abnormal_terminations(:, :, 1)), logical([1, 1, 0, 0; 1, 1, 0, 0]));

            % A load reports the same, and the scores do not depend on the new record.
            load_options = options;
            load_options.load = 'latest';
            load_options.benchmark_id = 'saved';
            load_options.savepath = fullfile(testCase.WorkDir, 'loaded');
            testCase.verifyEqual(benchmark(load_options), solver_scores);
            reloaded = TestEvaluationLimitReport.experimentIn(fullfile(testCase.WorkDir, 'loaded', 'saved'));
            testCase.verifyEqual(TestEvaluationLimitReport.section(reloaded, testCase.Abnormal), {'breaks'});
            testCase.verifyEqual(TestEvaluationLimitReport.section(reloaded, testCase.Stopped), {'never_stops'});

            % An experiment saved before the stops were recorded apart lists them with the failures, and says so.
            saved.results_plibs{1} = rmfield(saved.results_plibs{1}, 'solver_evaluation_limit_stops');
            save(archive, '-struct', 'saved', '-v7.3');
            load_options.savepath = fullfile(testCase.WorkDir, 'older');
            testCase.verifyEqual(benchmark(load_options), solver_scores);
            reloaded = TestEvaluationLimitReport.experimentIn(fullfile(testCase.WorkDir, 'older', 'saved'));
            testCase.verifyEqual(TestEvaluationLimitReport.section(reloaded, testCase.Abnormal), {'breaks', 'never_stops'});
            [names, body] = TestEvaluationLimitReport.section(reloaded, testCase.Stopped);
            testCase.verifyEmpty(names);
            testCase.verifySubstring(body, 'The loaded experiment does not record these runs apart');
        end
        function reportHasAnEmptySectionWithoutStoppedRuns(testCase)
            options = TestEvaluationLimitReport.library();
            options.problem_names = {'ROSENBR', 'BEALE'};
            options.max_eval_factor = 3;
            options.savepath = testCase.WorkDir;
            options.benchmark_id = 'saved';
            options.solver_names = {'halves', 'breaks'};
            benchmark({@TestEvaluationLimitReport.halves, @TestEvaluationLimitReport.breaks}, options);
            experiment = TestEvaluationLimitReport.experimentIn(fullfile(testCase.WorkDir, 'saved'));
            testCase.verifyEqual(TestEvaluationLimitReport.section(experiment, testCase.Abnormal), {'breaks'});
            [names, body] = TestEvaluationLimitReport.section(experiment, testCase.Stopped);
            testCase.verifyEmpty(names);
            testCase.verifySubstring(body, 'This part is empty.');
        end
    end
end
