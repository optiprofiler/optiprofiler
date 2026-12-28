classdef TestReportHistoryLength < matlab.unittest.TestCase
%TESTREPORTHISTORYLENGTH The history panels of the report use the padded length of the problem itself in every drawing mode.
%   Mirrors Python's test_report_history_length.py.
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
        function x = walk(fun, x0, varargin)
            x = x0;
            for k = 0:119
                i = mod(k, numel(x)) + 1;
                x(i) = x(i) - 0.01 * mod(k, 7);
                fun(x);
            end
        end
        function x = stay(fun, x0, varargin)
            for k = 1:40, fun(x0); end
            x = x0;
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
    end
    methods (Test)
        function panelsDoNotDependOnTheDrawingMode(testCase)
            root = fullfile(testCase.WorkDir, 'sizes');
            mkdir(root);
            testCase.writeFile(fullfile(root, 'sizes_select.m'), sprintf('function names = sizes_select(options)\nnames = {''SMALL'', ''LARGE''};\nend\n'));
            testCase.writeFile(fullfile(root, 'sizes_load.m'), sprintf(['function problem = sizes_load(name)\nn = 8;\nif strcmp(name, ''SMALL''), n = 2; end\n' ...
                'problem = Problem(struct(''name'', name, ''fun'', @(x) sum(x.^2), ''x0'', ones(n, 1)));\nend\n']));
            registerProblemLibrary(struct('name', 'sizes', 'root', root, 'select_function', 'sizes_select', 'load_function', 'sizes_load'));
            modes = {'sequential', 'none', 'score_only', 'load'};
            for k = 1:numel(modes)
                options = struct('plibs', {{'sizes'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 500, 'silent', true, ...
                    'draw_hist_plots', 'none', 'benchmark_id', modes{k}, 'report_path', fullfile(testCase.WorkDir, [modes{k}, '.json']));
                solvers = {{@TestReportHistoryLength.walk, @TestReportHistoryLength.stay}};
                switch modes{k}
                    case 'sequential', options.draw_hist_plots = 'sequential';
                    case 'score_only', options.score_only = true;
                    case 'load'
                        options = rmfield(options, {'plibs', 'max_eval_factor'});
                        options.load = 'latest'; options.benchmark_id = 'none'; solvers = {};
                end
                benchmark(solvers{:}, options);
                plots = jsondecode(fileread(fullfile(testCase.WorkDir, [modes{k}, '.plot_data.json']))).plots;
                if isstruct(plots), plots = num2cell(plots); end
                plots = plots(cellfun(@(plot) strcmp(plot.kind, 'history'), plots));
                small = contains(cellfun(@(plot) plot.problem_id, plots, 'UniformOutput', false), 'SMALL');
                testCase.verifyEqual(unique(cellfun(@(plot) plot.padded_length, plots(small))), 1000, modes{k});
                testCase.verifyEqual(unique(cellfun(@(plot) plot.padded_length, plots(~small))), 4000, modes{k});
                raw = plots{find(small & cellfun(@(plot) strcmp(plot.mode, 'raw'), plots), 1)};
                series = raw.series;
                if iscell(series), series = series{1}; else, series = series(1); end
                % A problem whose own padded length is below the threshold is not thinned at all.
                testCase.verifyEqual(numel(series.x), 121, modes{k});
            end
        end
    end
end
