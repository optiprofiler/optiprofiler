classdef TestLoadReplot < matlab.unittest.TestCase
%TESTLOADREPLOT Regression tests for the load/replot path of `benchmark`.
%   The tests synthesize a saved experiment directory (no solver execution and
%   no problem library required) and exercise the load path end to end.

    properties (Access = private)
        CurrentDirectory
        WorkDir
    end

    methods (TestMethodSetup)

        function setupWorkDir(testCase)
            testCase.CurrentDirectory = pwd;
            test_dir = fileparts(mfilename('fullpath'));
            source_dir = fullfile(test_dir, '..', '..', 'src');
            addpath(source_dir);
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

        function makeExperiment(work, benchmark_id, n_solvers, n_runs)
            %MAKEEXPERIMENT Synthesize a saved experiment that `benchmark` can load.
            %   The saved problem selection is deliberately non-default
            %   ('u', mindim 2, maxdim 3) so that stamp regressions are visible.
            time_stamp = '20200101_000000';
            n_problems = 2;
            n_evals_max = 8;
            fun_histories = zeros(n_problems, n_solvers, n_runs, n_evals_max);
            for i_problem = 1:n_problems
                for i_solver = 1:n_solvers
                    for i_run = 1:n_runs
                        start_value = 10 + i_problem + i_solver + 0.1 * i_run;
                        fun_histories(i_problem, i_solver, i_run, :) = linspace(start_value, 0.5 * i_solver, n_evals_max);
                    end
                end
            end
            maxcv_histories = zeros(size(fun_histories));

            results = struct();
            results.plib = 'synthetic';
            results.solver_names = arrayfun(@(k) sprintf('solver%d', k), 1:n_solvers, 'UniformOutput', false);
            results.ptype = 'u';
            results.mindim = 2;
            results.maxdim = 3;
            results.minb = 0;
            results.maxb = 10;
            results.minlcon = 0;
            results.maxlcon = 10;
            results.minnlcon = 0;
            results.maxnlcon = 10;
            results.mincon = 0;
            results.maxcon = 10;
            results.problem_names_options = {};
            results.excludelist = {};
            results.feature_stamp = 'plain';
            results.fun_histories = fun_histories;
            results.maxcv_histories = maxcv_histories;
            results.fun_outs = fun_histories(:, :, :, end);
            results.maxcv_outs = maxcv_histories(:, :, :, end);
            results.fun_inits = reshape(fun_histories(:, 1, :, 1), n_problems, n_runs);
            results.maxcv_inits = zeros(n_problems, n_runs);
            results.n_evals = repmat(n_evals_max, n_problems, n_solvers, n_runs);
            results.problem_names = {'SYNPROB1', 'SYNPROB2'};
            results.problem_types = {'u', 'u'};
            results.problem_dims = [2; 3];
            results.problem_mbs = zeros(n_problems, 1);
            results.problem_mlcons = zeros(n_problems, 1);
            results.problem_mnlcons = zeros(n_problems, 1);
            results.problem_mcons = zeros(n_problems, 1);
            results.computation_times = 0.01 * ones(n_problems, n_solvers, n_runs);
            results.solvers_successes = true(n_problems, n_solvers, n_runs);
            % With the default merit function and zero constraint violation the
            % merit values equal the objective values.
            results.merit_histories = fun_histories;
            results.merit_outs = results.fun_outs;
            results.merit_inits = results.fun_inits;

            results_plibs = {results};
            path_log = fullfile(work, benchmark_id, ['synthetic_plain_u_2_3_', time_stamp], 'test_log');
            mkdir(path_log);
            save(fullfile(path_log, 'data_for_loading.mat'), 'results_plibs');
            fid = fopen(fullfile(path_log, ['time_stamp_', time_stamp, '.txt']), 'w');
            fclose(fid);
        end

        function new_dirs = loadAndDiff(options)
            %LOADANDDIFF Run one load call and return the stamp dirs it created.
            bench_root = fullfile(pwd, options.benchmark_id);
            before = dir(bench_root);
            before_names = {before([before.isdir]).name};
            benchmark(options);
            after = dir(bench_root);
            after_names = {after([after.isdir]).name};
            new_dirs = setdiff(after_names, before_names);
        end

        function options = loadOptions(varargin)
            %LOADOPTIONS Common options for loading the synthetic experiment.
            options = struct('load', '20200101_000000', 'benchmark_id', 'bench', ...
                'max_tol_order', 1, 'silent', true);
            for i = 1:2:numel(varargin)
                options.(varargin{i}) = varargin{i + 1};
            end
        end

    end

    methods (Test)

        function loadSearchesTheWorkingDirectoryNotSavepath(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            here = pwd;
            elsewhere = fullfile(here, 'elsewhere');
            mkdir(elsewhere);
            cd(elsewhere);
            restore = onCleanup(@() cd(here)); %#ok<NASGU>
            options = TestLoadReplot.loadOptions('savepath', here);
            try
                benchmark(options);
                testCase.verifyFail('A load must not search savepath.');
            catch err
                testCase.verifyEqual(err.identifier, 'MATLAB:loadResults:NoTimeStamps');
                testCase.verifySubstring(err.message, 'savepath only sets where new results are written');
            end
        end

        function twoSolverLoadGeneratesLogRatio(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('summarize_log_ratio_profiles', true);
            scores = benchmark(options);
            testCase.verifyEqual(numel(scores), 2);
            pdfs = dir(fullfile(pwd, 'bench', '**', 'log-ratio_hist_*.pdf'));
            testCase.verifyNotEmpty(pdfs, 'The log-ratio profile PDFs are missing after a two-solver load.');
        end

        function threeSolverLoadWarnsAndSkipsLogRatio(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            options = TestLoadReplot.loadOptions('summarize_log_ratio_profiles', true);
            testCase.verifyWarning(@() benchmark(options), 'MATLAB:benchmark:summarize_log_ratio_profilesOnlyWhenTwoSolvers');
            pdfs = dir(fullfile(pwd, 'bench', '**', 'log-ratio_hist_*.pdf'));
            testCase.verifyEmpty(pdfs, 'Log-ratio profile PDFs were generated for a three-solver load.');
        end

        function selectTwoOfThreeGeneratesLogRatio(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            options = TestLoadReplot.loadOptions('summarize_log_ratio_profiles', true, 'solvers_to_load', [1, 3]);
            scores = benchmark(options);
            testCase.verifyEqual(numel(scores), 2);
            pdfs = dir(fullfile(pwd, 'bench', '**', 'log-ratio_hist_*.pdf'));
            testCase.verifyNotEmpty(pdfs, 'The log-ratio profile PDFs are missing after selecting two of three solvers.');
        end

        function loadWithoutOptionsKeepsSavedStamp(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions();
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            % The synthetic experiment was saved with ptype 'u', mindim 2, maxdim 3.
            testCase.verifyTrue(any(cellfun(@(d) contains(d, '_u_2_3_'), new_dirs)), ...
                sprintf('The stamp does not describe the loaded subset: %s', strjoin(new_dirs, ', ')));
            testCase.verifyFalse(any(cellfun(@(d) contains(d, '_u_1_2_'), new_dirs)), ...
                'The default problem selection leaked into the stamp of a reloaded experiment.');
        end

        function loadWithNarrowerFilterIntersectsStamp(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('maxdim', 2);
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            % maxdim 2 intersects the saved selection 'u', 2..3 down to 'u', 2..2.
            testCase.verifyTrue(any(cellfun(@(d) contains(d, '_u_2_2_'), new_dirs)), ...
                sprintf('The stamp does not describe the intersected subset: %s', strjoin(new_dirs, ', ')));
        end

        function loadHonorsExplicitNone(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('draw_hist_plots', 'none');
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            pdfs = dir(fullfile(pwd, 'bench', '**', 'history_plots', '**', '*.pdf'));
            testCase.verifyEmpty(pdfs, 'History plots were drawn despite an explicit draw_hist_plots=''none''.');
        end

        function loadDefaultsToSequentialWhenOmitted(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions();
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            pdfs = dir(fullfile(pwd, 'bench', '**', 'history_plots', '**', '*.pdf'));
            testCase.verifyNotEmpty(pdfs, 'History plots are missing although draw_hist_plots was omitted on load.');
        end

        function loadHonorsExplicitParallel(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('draw_hist_plots', 'parallel');
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            pdfs = dir(fullfile(pwd, 'bench', '**', 'history_plots', '**', '*.pdf'));
            testCase.verifyNotEmpty(pdfs, 'History plots are missing for an explicit draw_hist_plots=''parallel'' on load.');
        end

        function scoreOnlyWithExplicitDrawingWarns(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('score_only', true, 'draw_hist_plots', 'sequential');
            testCase.verifyWarning(@() benchmark(options), 'MATLAB:getDefaultProfileOptions:draw_hist_plotsIgnoredWithScoreOnly');
            pdfs = dir(fullfile(pwd, 'bench', '**', 'history_plots', '**', '*.pdf'));
            testCase.verifyEmpty(pdfs, 'History plots were drawn despite score_only=true.');
        end

        function multiRunLoadDrawsHistoryPlots(testCase)
            % Regression for the loaded multi-run history plots: the per-problem
            % slice maxcv_inits(i_problem, :) is a row of length n_runs, which
            % meritFunCompute must accept in its 'single' case. Before the fix
            % every history plot of an n_runs > 1 reload failed and was silently
            % swallowed by the catch in exportHist.
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 5);
            options = TestLoadReplot.loadOptions();
            new_dirs = TestLoadReplot.loadAndDiff(options);
            testCase.verifyNotEmpty(new_dirs);
            combined = dir(fullfile(pwd, 'bench', '**', 'history_plots', 'synthetic', '*.pdf'));
            testCase.verifyGreaterThanOrEqual(numel(combined), 2, ...
                'Per-problem history plots are missing after reloading an n_runs=5 experiment.');
        end

        function solverNamesWrongLengthErrors(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('solver_names', {'only_one'});
            testCase.verifyError(@() benchmark(options), 'MATLAB:benchmark:solver_namesAndLoadedSolversLengthNotSame');
        end

        function solverIsrandWrongLengthErrors(testCase)
            % `solver_isrand` is a per-solver logical array and is never
            % broadcast, so a single value cannot describe two loaded solvers.
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('solver_isrand', true, 'score_only', true);
            testCase.verifyError(@() benchmark(options), 'MATLAB:benchmark:solver_israndAndLoadedSolversLengthNotSame');
        end

        function solverIsrandMatchingLengthAccepted(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('solver_isrand', [true, false], 'score_only', true);
            scores = benchmark(options);
            testCase.verifyEqual(numel(scores), 2);
        end

        function solverIsrandValidatedAfterNarrowing(testCase)
            % The check must use the final solver count, i.e. the one left after
            % `solvers_to_load` narrowing, not the count saved on disk. Three
            % values match the saved data but not the two selected solvers.
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            options = TestLoadReplot.loadOptions('solvers_to_load', [1, 3], ...
                'solver_isrand', [true, false, true], 'score_only', true);
            testCase.verifyError(@() benchmark(options), 'MATLAB:benchmark:solver_israndAndLoadedSolversLengthNotSame');
        end

        function solverIsrandMatchesNarrowedCount(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 3, 1);
            options = TestLoadReplot.loadOptions('solvers_to_load', [1, 3], ...
                'solver_isrand', [true, false], 'score_only', true);
            scores = benchmark(options);
            testCase.verifyEqual(numel(scores), 2);
        end

        function singleSolversToLoadErrors(testCase)
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            options = TestLoadReplot.loadOptions('solvers_to_load', 1);
            testCase.verifyError(@() benchmark(options), 'MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid');
        end

        function loadWithProblemIsRejectedBeforeAnyOutput(testCase)
            % With or without solvers, and even an empty problem field, the
            % contradictory request neither loads nor solves nor writes.
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            setappdata(0, 'OptiProfilerLoadReplotSolverCalls', 0);
            testCase.addTeardown(@() rmappdata(0, 'OptiProfilerLoadReplotSolverCalls'));
            problem = Problem(struct('fun', @(x) sum(x.^2), 'x0', [1; 2]));
            before = dir(fullfile(pwd, '**'));
            for value = {problem, []}
                options = TestLoadReplot.loadOptions('problem', value{1});
                testCase.verifyError(@() benchmark(options), 'MATLAB:benchmark:ProblemWithLoad');
                testCase.verifyError(@() benchmark({@TestLoadReplot.countingSolver, @TestLoadReplot.countingSolver}, options), ...
                    'MATLAB:benchmark:ProblemWithLoad');
            end
            testCase.verifyEqual(getappdata(0, 'OptiProfilerLoadReplotSolverCalls'), 0);
            after = dir(fullfile(pwd, '**'));
            testCase.verifyEqual(sort(fullfile({after.folder}, {after.name})), sort(fullfile({before.folder}, {before.name})));
        end

        function notesFollowSilent(testCase)
            % The notes of a load and of the option defaults are progress
            % information, as in Python. Warnings stay: see
            % scoreOnlyWithExplicitDrawingWarns.
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            % (A load that selects no problem warns whatever `silent` says: see TestEmptySelection.)
            routes = {{'score_only', true}, {}};
            notes = {'Loading data from the directory', 'Loaded experiment successfully.', ...
                'Since the option "score_only" is true, we will not draw', ...
                'Since the option "load" is provided'};
            for silent = [true, false]
                printed = '';
                for route = routes
                    options = TestLoadReplot.loadOptions('silent', silent, route{1}{:}); %#ok<NASGU>
                    printed = [printed, evalc('benchmark(options);')]; %#ok<AGROW>
                end
                if silent
                    testCase.verifyEmpty(strtrim(printed));
                else
                    printed = regexprep(printed, '\s+', ' ');
                    testCase.verifyTrue(all(cellfun(@(note) contains(printed, note), notes)), printed);
                end
            end
            options = struct('problem', Problem(struct('fun', @(x) sum(x.^2), 'x0', [1; 2])), 'score_only', true, ...
                'silent', true, 'n_jobs', 1, 'max_eval_factor', 2); %#ok<NASGU>
            % (A solver that evaluates nothing gets a warning also with `silent`: see TestEvaluationsElsewhere.)
            testCase.verifyEmpty(strtrim(evalc('benchmark({@(fun, x0) x0 + 0 * fun(x0), @(fun, x0) x0 + 0 * fun(x0)}, options);')));
        end

    end

    methods (Static, Access = private)

        function x = countingSolver(fun, x0)
            setappdata(0, 'OptiProfilerLoadReplotSolverCalls', getappdata(0, 'OptiProfilerLoadReplotSolverCalls') + 1);
            fun(x0);
            x = x0;
        end

    end

end
