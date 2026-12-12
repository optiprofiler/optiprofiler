classdef TestEvaluationLimitReport < matlab.unittest.TestCase
%TESTEVALUATIONLIMITREPORT The report lists the runs stopped at two times the budget apart from the failures of a solver.
%   Mirrors Python's test_evaluation_limit_report.py.
    properties
        OldCwd
        OldPath
        OldRegistry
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
            testCase.OldRegistry = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY');
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', fullfile(testCase.WorkDir, 'registry.mat'));
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', testCase.OldRegistry);
            if isfolder(testCase.WorkDir), rmdir(testCase.WorkDir, 's'); end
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
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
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
    methods (Access = private)
        function options = library(testCase)
            root = fullfile(testCase.WorkDir, 'library');
            mkdir(root);
            TestEvaluationLimitReport.writeFile(fullfile(root, 'limit_library_select.m'), sprintf( ...
                'function names = limit_library_select(options)\n names = {''P'', ''Q''};\n end\n'));
            TestEvaluationLimitReport.writeFile(fullfile(root, 'limit_library_load.m'), sprintf([ ...
                'function problem = limit_library_load(name)\n' ...
                'x0 = [2; 1];\nif strcmp(name, ''Q''), x0 = [1; 3; 2]; end\n' ...
                's = struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name);\n' ...
                'problem = Problem(s);\n end\n']));
            registerProblemLibrary(struct('name', 'limit_library', 'root', root, ...
                'select_function', 'limit_library_select', 'load_function', 'limit_library_load'));
            options = struct('n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'silent', true);
        end
    end
    methods (Test)
        function reportSeparatesStoppedRunsFromFailedSolvers(testCase)
            options = testCase.library();
            run_options = options;
            run_options.plibs = {'limit_library'};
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
            testCase.verifySubstring(body, 'P');
            testCase.verifySubstring(body, 'Q');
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
            options = testCase.library();
            options.plibs = {'limit_library'};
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
        function runEndedAtTwiceTheBudgetIsNotAnnouncedAsAnError(testCase)
            % P has two variables and Q three: with max_eval_factor = 3 the budgets are 6 and 9 evaluations.
            options = testCase.library();
            options.plibs = {'limit_library'};
            options.max_eval_factor = 3;
            options.savepath = testCase.WorkDir;
            options.silent = false;
            options.score_only = true;
            options.solver_names = {'never_stops', 'breaks', 'handles_the_stop', 'halves'};
            solvers = {@TestEvaluationLimitReport.never_stops, @TestEvaluationLimitReport.breaks, ...
                @TestEvaluationLimitReport.handles_the_stop, @TestEvaluationLimitReport.halves};
            text = evalc('benchmark(solvers, options);');
            text = regexprep(text, '\s+', ' ');
            % Each such run is a line of information that says what happened ...
            testCase.verifySubstring(text, ['[INFO ] never_stops did not stop within the budget on P (run 1/1): OptiProfiler ended the run after 12 ', ...
                'evaluations, two times the budget of 6.']);
            testCase.verifySubstring(text, 'never_stops did not stop within the budget on Q (run 1/1): OptiProfiler ended the run after 18 evaluations');
            testCase.verifyEmpty(strfind(text, 'An error occurred while solving P with never_stops'));
            % ... and the library gets one warning that says what it means and what to do.
            testCase.verifyNumElements(strfind(text, 'solver runs on the problems of "limit_library" did not stop within the budget'), 1);
            testCase.verifySubstring(text, ['[WARNING] 2 of the 8 solver runs on the problems of "limit_library" did not stop within the budget of ', ...
                'max_eval_factor * n = 3 * n evaluations and were ended by OptiProfiler at two times the budget.']);
            testCase.verifySubstring(text, 'such a run has no output, so it never passes the output-based test');
            % A solver that fails by itself is still reported as an error, and a solver that handles the stop is not concerned.
            testCase.verifySubstring(text, 'An error occurred while solving P with breaks (run 1/1)');
            testCase.verifyEmpty(strfind(text, 'handles_the_stop did not stop'));
        end
    end
end
