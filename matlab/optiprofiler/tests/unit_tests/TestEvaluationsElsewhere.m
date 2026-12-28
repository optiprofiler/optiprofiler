classdef TestEvaluationsElsewhere < matlab.unittest.TestCase
%TESTEVALUATIONSELSEWHERE Evaluations on the workers of a pool, or through a copy, are refused, and the run counts as failed.
%   Mirrors Python's test_evaluations_elsewhere.py.
    properties
        OldCwd
        OldPath
        OldRegistry
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.OldRegistry = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY');
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', fullfile(testCase.WorkDir, 'registry.mat'));
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'), fileparts(mfilename('fullpath')));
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
        function x = serial(fun, x0, varargin)
            points = x0 .* (1 - (0:5) / 8);
            values = nan(1, 6);
            for i = 1:6, values(i) = fun(points(:, i)); end
            [~, i] = min(values);
            x = points(:, i);
        end
        function x = in_parfor(fun, x0, varargin)
            points = x0 .* (1 - (0:5) / 8);
            values = nan(1, 6);
            parfor i = 1:6, values(i) = fun(points(:, i)); end
            [~, i] = min(values);
            x = points(:, i);
        end
        function x = copied(fun, x0, varargin)
            % What a worker of a pool receives, without a pool.
            file = [tempname, '.mat'];
            remove = onCleanup(@() delete(file));
            save(file, 'fun');
            other = load(file);
            fun(x0);
            x = TestEvaluationsElsewhere.serial(other.fun, x0);
        end
        function x = reports_its_own_error(fun, x0, varargin)
            try
                x = TestEvaluationsElsewhere.copied(fun, x0);
            catch cause
                throw(addCause(MException('Solver:failed', 'the solver failed'), cause));
            end
        end
        function x = catches(fun, x0, varargin)
            file = [tempname, '.mat'];
            remove = onCleanup(@() delete(file));
            save(file, 'fun');
            other = load(file);
            x = x0 / 2;
            try, other.fun(x); catch, end
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
        function options = library(work_dir, name)
            root = fullfile(work_dir, name);
            mkdir(root);
            TestEvaluationsElsewhere.writeFile(fullfile(root, [name, '_select.m']), sprintf( ...
                'function names = %s_select(options)\n names = {''A'', ''B''};\n end\n', name));
            TestEvaluationsElsewhere.writeFile(fullfile(root, [name, '_load.m']), sprintf([ ...
                'function problem = %s_load(name)\n' ...
                'x0 = [2; 1];\nif strcmp(name, ''B''), x0 = [3; 1]; end\n' ...
                'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name));\nend\n'], name));
            registerProblemLibrary(struct('name', name, 'root', root, ...
                'select_function', [name, '_select'], 'load_function', [name, '_load']));
            options = struct('plibs', {{name}}, 'ptype', 'u', 'mindim', 1, 'maxdim', 2, 'max_tol_order', 1, ...
                'max_eval_factor', 20, 'n_jobs', 1, 'draw_hist_plots', 'none', 'normalized_scores', false);
        end
        function text = oneLine(text)
            text = regexprep(strrep(text, '[WARNING]', ''), '\s+', ' ');
        end
    end
    methods (Test)
        function aRunThatEvaluatesThroughACopyFails(testCase)
            options = TestEvaluationsElsewhere.library(testCase.WorkDir, 'elsewhere_copy');
            for solver = {@TestEvaluationsElsewhere.copied, @TestEvaluationsElsewhere.reports_its_own_error}
                options.solver_names = {'first', 'second'};
                options.benchmark_id = func2str(solver{1});
                options.benchmark_id = regexprep(options.benchmark_id, '\W', '_');
                [text, ~, profile_scores] = evalc('benchmark({solver{1}, @TestEvaluationsElsewhere.serial}, options)');
                testCase.verifySubstring(TestEvaluationsElsewhere.oneLine(text), ...
                    '2 of the 4 solver runs on the problems of "elsewhere_copy" called the functions of a problem on a worker of a parallel pool, or through a copy of them (first)');
                testCase.verifyEqual(profile_scores(1, 1, 2, 1), 0);
                testCase.verifyGreaterThan(profile_scores(2, 1, 2, 1), 0);
                report = dir(fullfile(options.benchmark_id, '*', 'test_log', 'report.txt'));
                sections = strsplit(fileread(fullfile(report.folder, report.name)), sprintf('\n## '));
                failed = sections{contains(sections, 'Solver runs that terminated abnormally')};
                testCase.verifySubstring(failed, 'first');
                testCase.verifyEmpty(strfind(failed, 'second'));
            end
        end
        function theWarningIsGivenAlsoWithSilentAndForASingleProblem(testCase)
            options = TestEvaluationsElsewhere.library(testCase.WorkDir, 'elsewhere_silent');
            options.silent = true;
            options.run_plain = true;
            options.feature_name = 'noisy';
            options.n_runs = 2;
            text = evalc('benchmark({@TestEvaluationsElsewhere.copied, @TestEvaluationsElsewhere.serial}, options)');
            text = TestEvaluationsElsewhere.oneLine(text);
            testCase.verifyNumElements(strfind(text, 'called the functions of a problem on a worker'), 1);
            testCase.verifySubstring(text, '4 of the 8 solver runs');
            problem = Problem(struct('fun', @(x) sum(x.^2), 'x0', [2; 1], 'name', 'SUM'));
            text = evalc('benchmark({@TestEvaluationsElsewhere.copied, @TestEvaluationsElsewhere.serial}, struct(''problem'', problem, ''silent'', true, ''n_jobs'', 1))');
            testCase.verifySubstring(TestEvaluationsElsewhere.oneLine(text), '1 of the 2 solver runs on the problem "SUM" called the functions');
        end
        function aSolverThatCatchesTheErrorHasLearnedNothing(testCase)
            options = TestEvaluationsElsewhere.library(testCase.WorkDir, 'elsewhere_catch');
            options.silent = true;
            [text, ~, profile_scores] = evalc('benchmark({@TestEvaluationsElsewhere.catches, @TestEvaluationsElsewhere.serial}, options)');
            testCase.verifySubstring(TestEvaluationsElsewhere.oneLine(text), ...
                '2 of the 4 solver runs on the problems of "elsewhere_catch" returned a point although no evaluation of the objective function was recorded');
            testCase.verifyEqual(profile_scores(1, 1, 1, 1), 0);
        end
        function aFeaturedProblemOfTheUserCanBeCopied(testCase)
            featured = FeaturedProblem(Problem(struct('fun', @(x) sum(x.^2), 'x0', [2; 1])), Feature('plain'), 10, 0);
            file = fullfile(testCase.WorkDir, 'featured.mat');
            save(file, 'featured');
            other = load(file);
            testCase.verifyEqual(other.featured.fun([3; 4]), 25);
            featured.recordRun();
            testCase.verifyEqual(featured.fun([3; 4]), 25);
            save(file, 'featured');
            other = load(file);
            testCase.verifyError(@() other.featured.fun([3; 4]), 'OptiProfiler:EvaluationElsewhere');
            testCase.verifyEqual(featured.n_eval_fun, 1);
        end
        function theConstraintsRefuseToo(testCase)
            featured = FeaturedProblem(Problem(struct('fun', @(x) sum(x.^2), 'x0', [2; 1], 'cub', @(x) x, 'ceq', @(x) x(1))), Feature('permuted+noisy'), 10, 0);
            featured.recordRun();
            file = fullfile(testCase.WorkDir, 'featured.mat');
            save(file, 'featured');
            other = load(file);
            for channel = {'fun', 'cub', 'ceq'}
                testCase.verifyWarningFree(@() featured.(channel{1})([3; 4]));
                testCase.verifyError(@() other.featured.(channel{1})([3; 4]), 'OptiProfiler:EvaluationElsewhere');
            end
        end
        function aPoolOfTheSolver(testCase)
            testCase.assumeTrue(exist('parpool', 'file') == 2 && logical(license('test', 'Distrib_Computing_Toolbox')));
            options = TestEvaluationsElsewhere.library(testCase.WorkDir, 'elsewhere_pool');
            options.silent = true;
            try
                pool = gcp('nocreate');
                if isempty(pool)
                    evalc('pool = parpool(2);');
                    remove = onCleanup(@() delete(pool));
                end
            catch cause
                testCase.assumeFail(['No parallel pool: ', cause.message]);
            end
            [text, ~, profile_scores] = evalc('benchmark({@TestEvaluationsElsewhere.in_parfor, @TestEvaluationsElsewhere.serial}, options)');
            testCase.verifySubstring(TestEvaluationsElsewhere.oneLine(text), '2 of the 4 solver runs');
            testCase.verifyEqual(profile_scores(1, 1, 1:2, 1), zeros(1, 1, 2));
            % Inside a worker of the benchmark, a parfor stays in the process of the solver.
            options.n_jobs = 2;
            [text, ~, profile_scores] = evalc('benchmark({@TestEvaluationsElsewhere.in_parfor, @TestEvaluationsElsewhere.serial}, options)');
            testCase.verifyEmpty(strtrim(text));
            testCase.verifyGreaterThan(profile_scores(1, 1, 1:2, 1), zeros(1, 1, 2));
        end
    end
end
