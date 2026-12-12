classdef TestPortableRoute < matlab.unittest.TestCase
%TESTPORTABLEROUTE The SVG and HTML output that replaces the PDF and FIG files without native graphics.
%   The files are where the README says, the README names what is written, and a profile is drawn
%   on an axis from 0 to 1 with round ticks.
    properties (Access = private)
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
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = halve(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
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
            names = sort(setdiff({listing.name}, {'.', '..', 'README.txt'}));
        end
        function names = readmeNames(file)
            % The names in the first column of a README table. A name longer than the column stands
            % alone on its line, above its type and description.
            lines = splitlines(fileread(file));
            names = {};
            for i = 1:numel(lines)
                row = regexp(lines{i}, '^(\S+)\s{2,}(File|Folder)\s', 'tokens', 'once');
                alone = regexp(lines{i}, '^(\S{34,})$', 'tokens', 'once');
                if ~isempty(alone) && all(alone{1} == '-')
                    alone = {};  % a rule of the table
                end
                if ~isempty(row)
                    names{end + 1} = row{1}; %#ok<AGROW>
                elseif ~isempty(alone)
                    names{end + 1} = alone{1}; %#ok<AGROW>
                end
            end
            names = sort(names);
        end
        function restoreTmpdir(was_set, value)
            if was_set
                setenv('TMPDIR', value);
            else
                unsetenv('TMPDIR');
            end
        end
    end
    methods (Test)
        function singleProfilesAreWrittenWhereThePdfProfilesAre(testCase)
            old = cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            back = onCleanup(@() cd(old));
            record = struct('perf', {repmat({[0, 1, 2; 0, 0.5, 0.9048]}, 2, 2)}, ...
                'data', {repmat({[0, 1, 2; 0, 0.5, 0.9048]}, 2, 2)}, ...
                'log_ratio', {{[1, 2; -1, -0.5], [3; 0.75]}});
            curves = {struct('hist', record, 'out', record)};
            options = struct('semilogx', true, 'summarize_performance_profiles', true, 'summarize_data_profiles', true, ...
                'summarize_log_ratio_profiles', true, 'summarize_output_based_profiles', true);
            out = fullfile(testCase.WorkDir, 'experiment');
            mkdir(out);
            exportPortableProfiles(curves, {'one', 'two'}, options, out);
            % The folder of the experiment holds the summary and its index only.
            testCase.verifyEqual(TestPortableRoute.entries(out), {'detailed_profiles', 'summary.html', 'summary.svg'});
            testCase.verifyEqual(TestPortableRoute.entries(fullfile(out, 'detailed_profiles')), ...
                {'data_history-based', 'data_output-based', 'log-ratio_history-based', 'log-ratio_output-based', 'perf_history-based', 'perf_output-based'});
            testCase.verifyEqual(TestPortableRoute.entries(fullfile(out, 'detailed_profiles', 'perf_history-based')), {'perf_hist_1.svg'});
            testCase.verifyEqual(TestPortableRoute.entries(fullfile(out, 'detailed_profiles', 'log-ratio_output-based')), {'log-ratio_out_1.svg'});
            % A profile is a proportion: its axis goes from 0 to 1 with round ticks, although the
            % curves end at 0.9048, and the title says what the profile is.
            chart = fileread(fullfile(out, 'detailed_profiles', 'perf_history-based', 'perf_hist_1.svg'));
            testCase.verifySubstring(chart, 'History-based performance profile, tolerance 1e-1');
            for tick = {'0', '0.2', '0.4', '0.6', '0.8', '1'}
                testCase.verifySubstring(chart, ['text-anchor="end">', tick{1}, '</text>']);
            end
            testCase.verifyEmpty(strfind(chart, '0.9048<'));
            for tick = {'0', '0.5', '1', '1.5', '2'}
                testCase.verifySubstring(chart, ['text-anchor="middle">', tick{1}, '</text>']);
            end
            chart = fileread(fullfile(out, 'detailed_profiles', 'data_output-based', 'data_out_1.svg'));
            testCase.verifySubstring(chart, 'Output-based data profile, tolerance 1e-1');
            % The index links every chart at its place.
            index = fileread(fullfile(out, 'summary.html'));
            testCase.verifySubstring(index, 'href="detailed_profiles/perf_history-based/perf_hist_1.svg"');
            testCase.verifySubstring(index, 'href="summary.svg"');
        end
        function readmeNamesWhatThePortableRouteWrites(testCase)
            % Linux R2026a cannot use its native renderer with a long TMPDIR: benchmark then writes
            % SVG charts. The README files described the PDF and FIG files of the other route.
            testCase.assumeTrue(strcmp(computer('arch'), 'glnxa64') && strcmp(version('-release'), '2026a'), ...
                'The portable route can be asked for through TMPDIR on Linux R2026a only.');
            was_set = isenv('TMPDIR');
            original = getenv('TMPDIR');
            testCase.addTeardown(@() TestPortableRoute.restoreTmpdir(was_set, original));
            long_tmpdir = fullfile(testCase.WorkDir, repmat('t', 1, 70));
            mkdir(long_tmpdir);
            setenv('TMPDIR', long_tmpdir);

            root = fullfile(testCase.WorkDir, 'portable_library');
            mkdir(root);
            TestPortableRoute.writeFile(fullfile(root, 'portable_library_select.m'), sprintf( ...
                'function names = portable_library_select(options)\nnames = {''A'', ''B''};\nend\n'));
            TestPortableRoute.writeFile(fullfile(root, 'portable_library_load.m'), sprintf([ ...
                'function problem = portable_library_load(name)\n' ...
                'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', [2; 1] * (1 + strcmp(name, ''B'')), ''name'', name));\nend\n']));
            registerProblemLibrary(struct('name', 'portable_library', 'root', root, ...
                'select_function', 'portable_library_select', 'load_function', 'portable_library_load'));
            options = struct('plibs', {{'portable_library'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 4, ...
                'savepath', testCase.WorkDir, 'solver_names', {{'stay', 'halve'}}, 'summarize_log_ratio_profiles', true);
            text = evalc('scores = benchmark({@TestPortableRoute.stay, @TestPortableRoute.halve}, options);');
            testCase.verifyNumElements(scores, 2);
            testCase.verifySubstring(regexprep(text, '\s+', ' '), 'Saving portable SVG charts and an HTML summary instead of PDF/FIG');

            listing = dir(fullfile(testCase.WorkDir, 'out'));
            experiments = setdiff({listing([listing.isdir]).name}, {'.', '..'});
            testCase.verifyNumElements(experiments, 1);
            experiment = fullfile(testCase.WorkDir, 'out', experiments{1});
            % Each README names exactly what its folder holds.
            testCase.verifyEqual(TestPortableRoute.readmeNames(fullfile(experiment, 'README.txt')), TestPortableRoute.entries(experiment));
            testCase.verifyEqual(TestPortableRoute.readmeNames(fullfile(experiment, 'test_log', 'README.txt')), ...
                TestPortableRoute.entries(fullfile(experiment, 'test_log')));
            testCase.verifyTrue(all(ismember({'summary.svg', 'summary.html', 'detailed_profiles', 'history_plots'}, TestPortableRoute.entries(experiment))));
            % No folder for the FIG files, which this route cannot write, and no PDF is announced.
            testCase.verifyFalse(isfolder(fullfile(experiment, 'test_log', 'profile_figs')));
            readme = fileread(fullfile(experiment, 'README.txt'));
            testCase.verifyEmpty(strfind(readme, '.pdf'));
            testCase.verifySubstring(regexprep(readme, '\s+', ' '), 'combined history plots for each problem as SVG charts');
            testCase.verifySubstring(regexprep(readme, '\s+', ' '), 'all the single profiles as SVG charts');
            % The charts are where the README says.
            charts = dir(fullfile(experiment, 'detailed_profiles', '**', '*.svg'));
            testCase.verifyEqual(sort({charts.name}), {'data_hist_1.svg', 'data_out_1.svg', 'log-ratio_hist_1.svg', 'log-ratio_out_1.svg', 'perf_hist_1.svg', 'perf_out_1.svg'});
            testCase.verifyNotEmpty(dir(fullfile(experiment, 'history_plots', '**', '*.svg')));
            testCase.verifyEmpty(dir(fullfile(experiment, '**', '*.pdf')));
        end
    end
end
