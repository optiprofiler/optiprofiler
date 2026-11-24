classdef TestEmptySelection < matlab.unittest.TestCase
%TESTEMPTYSELECTION A selection without any problem gives a warning and leaves no experiment folder.
%   Mirrors Python's test_empty_selection.py.
    properties
        OldCwd
        OldPath
        OldRegistry
        WorkDir
    end
    properties (TestParameter)
        silent = {true, false}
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
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = zero(fun, x0, varargin)
            x = zeros(size(x0));
            fun(x);
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
        function names = entries(folder)
            listing = dir(folder);
            names = sort(setdiff({listing.name}, {'.', '..'}));
        end
    end
    methods (Access = private)
        function [solvers, options] = library(testCase, silent)
            root = fullfile(testCase.WorkDir, 'library');
            mkdir(root);
            TestEmptySelection.writeFile(fullfile(root, 'empty_library_select.m'), sprintf([ ...
                'function names = empty_library_select(options)\n' ...
                'names = {};\n' ...
                'if ~isfield(options, ''mindim''), options.mindim = 1; end\n' ...
                'if ~isfield(options, ''maxdim''), options.maxdim = 99; end\n' ...
                'if options.mindim <= 2 && 2 <= options.maxdim, names{end + 1} = ''P''; end\n' ...
                'if options.mindim <= 3 && 3 <= options.maxdim, names{end + 1} = ''Q''; end\n end\n']));
            TestEmptySelection.writeFile(fullfile(root, 'empty_library_load.m'), sprintf([ ...
                'function problem = empty_library_load(name)\n' ...
                'x0 = [2; 1];\nif strcmp(name, ''Q''), x0 = [1; 3; 2]; end\n' ...
                's = struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name);\n' ...
                'problem = Problem(s);\n end\n']));
            registerProblemLibrary(struct('name', 'empty_library', 'root', root, ...
                'select_function', 'empty_library_select', 'load_function', 'empty_library_load'));
            solvers = {@TestEmptySelection.stay, @TestEmptySelection.zero};
            options = struct('plibs', {{'empty_library'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'silent', silent);
        end
    end
    methods (Test)
        function runWithoutProblemsWarnsAndKeepsNoFolder(testCase, silent)
            [solvers, options] = testCase.library(silent);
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
            testCase.verifyFalse(isfolder(fullfile(out, 'out')));

            % A folder of the benchmark that holds an earlier experiment stays as it was.
            benchmark(solvers, options);
            before = TestEmptySelection.entries(fullfile(out, 'out'));
            testCase.assertNotEmpty(before);
            empty.report_path = fullfile(testCase.WorkDir, 'empty.json');
            testCase.verifyWarning(@() benchmark(solvers, empty), 'MATLAB:benchmark:NoProblemSelected');
            testCase.verifyEqual(TestEmptySelection.entries(fullfile(out, 'out')), before);
            report = jsondecode(fileread(empty.report_path));
            testCase.verifyEmpty(report.artifact_root);
            testCase.verifyEmpty(report.artifacts);
        end
        function loadWithoutProblemsWarnsAndWritesNothing(testCase, silent)
            [solvers, options] = testCase.library(true);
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
            if isfolder(load_options.savepath)
                testCase.verifyEmpty(TestEmptySelection.entries(load_options.savepath));
            end
        end
        function scoreOnlyRunWithoutProblemsWarns(testCase)
            [solvers, options] = testCase.library(true);
            options.savepath = fullfile(testCase.WorkDir, 'results');
            options.score_only = true;
            options.mindim = 50;
            options.maxdim = 60;
            scores = testCase.verifyWarning(@() benchmark(solvers, options), 'MATLAB:benchmark:NoProblemSelected');
            testCase.verifyEqual(scores, [0; 0]);
            if isfolder(options.savepath)
                testCase.verifyEmpty(TestEmptySelection.entries(options.savepath));
            end
        end
    end
end
