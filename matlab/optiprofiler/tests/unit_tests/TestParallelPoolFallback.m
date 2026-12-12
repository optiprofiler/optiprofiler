classdef TestParallelPoolFallback < matlab.unittest.TestCase
%TESTPARALLELPOOLFALLBACK A run that cannot open a parallel pool says so in its report.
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
    end
    methods (Static)
        function addLicenceStubs(work_dir)
            % The toolbox is installed, but its licence cannot be checked out: every function that
            % asks for the pool or the cluster raises the error that MATLAB raises then.
            stubs = fullfile(work_dir, 'licence_stubs');
            mkdir(stubs);
            names = {'gcp', 'parcluster', 'parpool'};
            for i = 1:numel(names)
                TestParallelPoolFallback.writeFile(fullfile(stubs, [names{i}, '.m']), strjoin({ ...
                    ['function varargout = ', names{i}, '(varargin)'], ...
                    'error(''parallel:cluster:LicenseUnavailable'', ''Unable to check out a license for the Parallel Computing Toolbox: no licence seat.'');', ...
                    'end', ''}, newline));
            end
            addpath(stubs);
        end
        function options = registerTwoProblems(work_dir, name)
            root = fullfile(work_dir, name);
            mkdir(root);
            TestParallelPoolFallback.writeFile(fullfile(root, [name, '_select.m']), sprintf( ...
                'function names = %s_select(options)\n names = {''A'', ''B''};\n end\n', name));
            TestParallelPoolFallback.writeFile(fullfile(root, [name, '_load.m']), sprintf([ ...
                'function problem = %s_load(name)\n' ...
                'x0 = 2;\nif strcmp(name, ''B''), x0 = 3; end\n' ...
                'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name));\nend\n'], name));
            registerProblemLibrary(struct('name', name, 'root', root, ...
                'select_function', [name, '_select'], 'load_function', [name, '_load']));
            options = struct('plibs', {{name}}, 'ptype', 'u', 'mindim', 1, 'maxdim', 1, ...
                'max_tol_order', 1, 'score_only', true, 'solver_verbose', 0);
        end
        function diagnostics = poolDiagnostics(report_path)
            report = jsondecode(fileread(report_path));
            diagnostics = report.diagnostics;
            if isstruct(diagnostics), diagnostics = num2cell(diagnostics); end
            if isempty(diagnostics), diagnostics = {}; end
            codes = cellfun(@(d) d.code, diagnostics, 'UniformOutput', false);
            diagnostics = diagnostics(strcmp(codes, 'parallel_pool_unavailable'));
        end
    end
    methods (Test)
        function licenceThatCannotBeCheckedOutLeavesTheDefaultRunSequential(testCase)
            % Without `n_jobs`, the default asks the toolbox for the number of workers. A licence
            % that cannot be checked out must not stop the benchmark: it runs sequentially and
            % says why.
            TestParallelPoolFallback.addLicenceStubs(testCase.WorkDir);
            options = TestParallelPoolFallback.registerTwoProblems(testCase.WorkDir, 'pool_licence_default');
            [text, scores] = evalc('benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, options)');
            testCase.verifyNumElements(scores, 2);
            testCase.verifySubstring(text, 'The Parallel Computing Toolbox cannot be used');
            testCase.verifySubstring(text, 'no licence seat');
            % With `silent`, the same run prints nothing.
            options.silent = true;
            [text, scores] = evalc('benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, options)');
            testCase.verifyNumElements(scores, 2);
            testCase.verifyEmpty(strtrim(text));
        end
        function nJobsOfOneAsksNothingOfTheToolbox(testCase)
            % A user who asks for a sequential run must get it whatever the state of the toolbox.
            TestParallelPoolFallback.addLicenceStubs(testCase.WorkDir);
            options = TestParallelPoolFallback.registerTwoProblems(testCase.WorkDir, 'pool_licence_sequential');
            options.n_jobs = 1;
            [text, scores] = evalc('benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, options)');
            testCase.verifyNumElements(scores, 2);
            testCase.verifyEmpty(strfind(text, 'Parallel Computing Toolbox'));
        end
        function nJobsWithoutLicenceIsRecordedAndTheRunIsSequential(testCase)
            % `n_jobs = 2` asks for a pool; without a licence the run is sequential, warns, and
            % the report records it like a pool that cannot start.
            TestParallelPoolFallback.addLicenceStubs(testCase.WorkDir);
            options = TestParallelPoolFallback.registerTwoProblems(testCase.WorkDir, 'pool_licence_requested');
            options.n_jobs = 2;
            options.report_path = fullfile(testCase.WorkDir, 'report_licence.json');
            [text, scores] = evalc('benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, options)');
            testCase.verifyNumElements(scores, 2);
            testCase.verifySubstring(text, 'The Parallel Computing Toolbox cannot be used');
            match = TestParallelPoolFallback.poolDiagnostics(fullfile(testCase.WorkDir, 'report_licence.json'));
            testCase.assertNumElements(match, 1);
            testCase.verifyEqual(match{1}.scope.requested_workers, 2);
            testCase.verifyEqual(match{1}.scope.reason, 'parallel_pool_start_failed');
        end
        function poolThatCannotStartIsRecordedAndTheRunIsSequential(testCase)
            % No pool exists, and opening one fails, as without a licence seat for a worker.
            stubs = fullfile(testCase.WorkDir, 'stubs');
            mkdir(stubs);
            TestParallelPoolFallback.writeFile(fullfile(stubs, 'gcp.m'), strjoin({ ...
                'function pool = gcp(varargin)', 'pool = [];', 'end', ''}, newline));
            TestParallelPoolFallback.writeFile(fullfile(stubs, 'parpool.m'), strjoin({ ...
                'function varargout = parpool(varargin)', ...
                'error(''TestParallelPoolFallback:NoSeat'', ''no licence seat'');', 'end', ''}, newline));
            addpath(stubs);
            root = fullfile(testCase.WorkDir, 'library');
            mkdir(root);
            TestParallelPoolFallback.writeFile(fullfile(root, 'pool_fallback_library_select.m'), sprintf( ...
                'function names = pool_fallback_library_select(options)\n names = {''A'', ''B''};\n end\n'));
            TestParallelPoolFallback.writeFile(fullfile(root, 'pool_fallback_library_load.m'), sprintf([ ...
                'function problem = pool_fallback_library_load(name)\n' ...
                'x0 = 2;\nif strcmp(name, ''B''), x0 = 3; end\n' ...
                'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name));\nend\n']));
            registerProblemLibrary(struct('name', 'pool_fallback_library', 'root', root, ...
                'select_function', 'pool_fallback_library_select', 'load_function', 'pool_fallback_library_load'));
            report_path = fullfile(testCase.WorkDir, 'report.json');
            scores = benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, ...
                struct('plibs', {{'pool_fallback_library'}}, 'ptype', 'u', 'mindim', 1, 'maxdim', 1, ...
                'n_jobs', 2, 'max_tol_order', 1, 'score_only', true, 'silent', true, 'solver_verbose', 0, ...
                'report_path', report_path));
            testCase.verifyNumElements(scores, 2);
            report = jsondecode(fileread(report_path));
            diagnostics = report.diagnostics;
            if isstruct(diagnostics), diagnostics = num2cell(diagnostics); end
            if isempty(diagnostics), diagnostics = {}; end
            codes = cellfun(@(d) d.code, diagnostics, 'UniformOutput', false);
            match = diagnostics(strcmp(codes, 'parallel_pool_unavailable'));
            testCase.assertNumElements(match, 1);
            testCase.verifyEqual(match{1}.stage, 'numerical');
            testCase.verifyEqual(match{1}.scope.library, 'pool_fallback_library');
            testCase.verifyEqual(match{1}.scope.requested_workers, 2);
            testCase.verifyEqual(match{1}.scope.reason, 'parallel_pool_start_failed');
        end
    end
end
