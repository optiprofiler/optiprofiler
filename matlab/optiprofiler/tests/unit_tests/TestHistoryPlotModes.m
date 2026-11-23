classdef TestHistoryPlotModes < matlab.unittest.TestCase
%TESTHISTORYPLOTMODES A history plot shows the same points whether it is drawn while solving or afterwards.
%   Mirrors Python's test_history_plot_modes.py.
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
        function x = walker(fun, x0, varargin)
            % Fifty evaluations per variable on the segment from the initial point to the origin.
            steps = 50 * numel(x0);
            for k = 0:steps - 1
                fun(x0 * (1 - k / steps));
            end
            x = zeros(size(x0));
        end
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
        function panels = historyPanels(file)
            % One text per history panel: the problem, the padded length and the evaluations shown.
            detail = jsondecode(fileread(file));
            plots = detail.plots;
            if ~iscell(plots)
                plots = num2cell(plots);
            end
            panels = {};
            for i = 1:numel(plots)
                if isfield(plots{i}, 'padded_length')
                    series = plots{i}.series;
                    if iscell(series)
                        series = series{1};
                    end
                    panels{end + 1} = sprintf('%s %s %s %d %s', plots{i}.problem_id, plots{i}.channel, plots{i}.mode, ...
                        plots{i}.padded_length, mat2str(series(1).evaluation_indices(:)')); %#ok<AGROW>
                end
            end
            panels = sort(panels);
        end
    end
    methods (Access = private)
        function options = library(testCase)
            root = fullfile(testCase.WorkDir, 'library');
            mkdir(root);
            TestHistoryPlotModes.writeFile(fullfile(root, 'mixed_library_select.m'), sprintf( ...
                'function names = mixed_library_select(options)\n names = {''SMALL'', ''LARGE''};\n end\n'));
            TestHistoryPlotModes.writeFile(fullfile(root, 'mixed_library_load.m'), sprintf([ ...
                'function problem = mixed_library_load(name)\n' ...
                'x0 = [2; 1];\nif strcmp(name, ''LARGE''), x0 = [1; 3; 2; 1; 2; 3]; end\n' ...
                's = struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name);\n' ...
                'problem = Problem(s);\n end\n']));
            registerProblemLibrary(struct('name', 'mixed_library', 'root', root, ...
                'select_function', 'mixed_library_select', 'load_function', 'mixed_library_load'));
            % The budget is 500 evaluations for SMALL and 1500 for LARGE; one array of length 1500 holds both
            % histories of a solver. Display aggregation starts above 1002 points.
            options = struct('plibs', {{'mixed_library'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 250, 'silent', true);
        end
    end
    methods (Test)
        function historyPlotsDoNotDependOnWhenTheyAreDrawn(testCase)
            options = testCase.library();
            modes = {'parallel', 'sequential'};
            panels = cell(1, numel(modes));
            for i = 1:numel(modes)
                options.draw_hist_plots = modes{i};
                options.savepath = fullfile(testCase.WorkDir, modes{i});
                options.report_path = fullfile(testCase.WorkDir, [modes{i}, '.json']);
                benchmark({@TestHistoryPlotModes.walker, @TestHistoryPlotModes.stay}, options);
                panels{i} = TestHistoryPlotModes.historyPanels(fullfile(testCase.WorkDir, [modes{i}, '.plot_data.json']));
            end
            testCase.verifyNotEmpty(panels{1});
            testCase.verifyEqual(panels{2}, panels{1});
            % SMALL is below the aggregation limit and keeps its own padded length.
            small = panels{2}(contains(panels{2}, 'SMALL'));
            testCase.verifyNotEmpty(small);
            testCase.verifyTrue(all(contains(small, ' 500 ')));

            % A load is not given the factor of the saved run: it reads it from the archive. It draws the
            % same panels, also when it keeps SMALL only, and also from an archive written before the factor
            % was recorded (the length of the saved histories and the largest dimension of the library give it).
            cd(fullfile(testCase.WorkDir, 'sequential'));
            archive = dir(fullfile(testCase.WorkDir, 'sequential', '**', 'data_for_loading.mat'));
            testCase.assertNumElements(archive, 1);
            archive = fullfile(archive.folder, archive.name);
            for with_factor = [true, false]
                if ~with_factor
                    saved = load(archive);
                    for k = 1:numel(saved.results_plibs)
                        testCase.assertEqual(saved.results_plibs{k}.max_eval_factor, 250);
                        saved.results_plibs{k} = rmfield(saved.results_plibs{k}, 'max_eval_factor');
                    end
                    save(archive, '-struct', 'saved', '-v7.3');
                end
                for keep_small = [false, true]
                    label = sprintf('load%d%d', with_factor, keep_small);
                    load_options = struct('load', 'latest', 'benchmark_id', 'out', 'n_jobs', 1, 'max_tol_order', 1, ...
                        'draw_hist_plots', 'sequential', 'silent', true, 'savepath', fullfile(testCase.WorkDir, label), ...
                        'report_path', fullfile(testCase.WorkDir, [label, '.json']));
                    expected = panels{1};
                    if keep_small
                        load_options.maxdim = 2;
                        expected = expected(contains(expected, 'SMALL'));
                    end
                    benchmark(load_options);
                    testCase.verifyEqual(TestHistoryPlotModes.historyPanels(fullfile(testCase.WorkDir, [label, '.plot_data.json'])), expected, label);
                end
            end
        end
    end
end
