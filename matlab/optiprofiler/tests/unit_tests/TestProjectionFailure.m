classdef TestProjectionFailure < matlab.unittest.TestCase
%TESTPROJECTIONFAILURE An initial point that cannot be projected (option project_x0) is reported.
%   Apart from bound constraints and linear equalities, the projection needs lsqlin or fmincon of
%   the Optimization Toolbox. Where they could not be used (the toolbox missing, or its licence
%   unavailable), the solvers started from the initial points of the problems without a word. The
%   start is the same as before; the run now says so.
    properties (Access = private)
        OldCwd
        OldPath
        OldRegistry
        WorkDir
        Stubs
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
            % Stand-ins for the routines of the Optimization Toolbox that fail as they do when the
            % licence cannot be checked out.
            testCase.Stubs = fullfile(testCase.WorkDir, 'stubs');
            mkdir(testCase.Stubs);
            for name = {'fmincon', 'lsqlin'}
                TestProjectionFailure.writeFile(fullfile(testCase.Stubs, [name{1}, '.m']), sprintf([ ...
                    'function varargout = %s(varargin) %%#ok<STOUT>\n' ...
                    'error(''TestProjectionFailure:license'', ''License checkout failed (stand-in for %s).'');\nend\n'], name{1}, name{1}));
            end
            TestProjectionFailure.writeFile(fullfile(testCase.Stubs, 'optimoptions.m'), ...
                sprintf('function options = optimoptions(varargin) %%#ok<INUSD>\n%s\nend\n', 'options = struct();'));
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
        function x = shrink(fun, x0, varargin)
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
        function problem = circle()
            % Nonlinear constraint, infeasible initial point.
            problem = Problem(struct('fun', @(x) sum((x - 1) .^ 2), 'x0', [3; 3], 'cub', @(x) x(1) ^ 2 + x(2) ^ 2 - 1, 'name', 'CIRCLE'));
        end
        function problem = slab()
            % Linear inequality, infeasible initial point.
            problem = Problem(struct('fun', @(x) sum((x - 1) .^ 2), 'x0', [3; 3], 'aub', [1, 1], 'bub', 1, 'name', 'SLAB'));
        end
        function problem = box(x0)
            % Bound constraints: projected without the toolbox.
            problem = Problem(struct('fun', @(x) sum((x - 1) .^ 2), 'x0', x0, 'xl', [0; 0], 'xu', [2; 2], 'name', 'BOX'));
        end
    end
    methods (Access = private)
        function [text, scores] = runLibrary(testCase, varargin)
            % A run of two solvers on the three problems of a library, with project_x0.
            root = fullfile(testCase.WorkDir, 'projection_library');
            if ~isfolder(root)
                mkdir(root);
                TestProjectionFailure.writeFile(fullfile(root, 'projection_library_select.m'), sprintf( ...
                    'function names = projection_library_select(options)\nnames = {''BOX'', ''CIRCLE'', ''SLAB''};\nend\n'));
                % The initial point of BOX is feasible, so that it starts at the same point with and
                % without the projection; the other two are infeasible.
                TestProjectionFailure.writeFile(fullfile(root, 'projection_library_load.m'), sprintf([ ...
                    'function problem = projection_library_load(name)\n' ...
                    'f = @(x) sum((x - 1) .^ 2);\n' ...
                    'switch name\n' ...
                    ' case ''BOX''\n  problem = Problem(struct(''fun'', f, ''x0'', [1.5; 0.5], ''xl'', [0; 0], ''xu'', [2; 2], ''name'', name));\n' ...
                    ' case ''CIRCLE''\n  problem = Problem(struct(''fun'', f, ''x0'', [3; 3], ''cub'', @(x) x(1) ^ 2 + x(2) ^ 2 - 1, ''name'', name));\n' ...
                    ' otherwise\n  problem = Problem(struct(''fun'', f, ''x0'', [3; 3], ''aub'', [1, 1], ''bub'', 1, ''name'', name));\n' ...
                    'end\nend\n']));
                registerProblemLibrary(struct('name', 'projection_library', 'root', root, ...
                    'select_function', 'projection_library_select', 'load_function', 'projection_library_load'));
            end
            options = struct('plibs', {{'projection_library'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 4, ...
                'score_only', true, 'silent', true, 'savepath', fullfile(testCase.WorkDir, 'results'));
            for i = 1:2:numel(varargin)
                options.(varargin{i}) = varargin{i + 1};
            end
            scores = [];
            text = evalc('scores = benchmark({@TestProjectionFailure.stay, @TestProjectionFailure.shrink}, options);');
        end
    end
    methods (Test)
        function problemSaysWhyItCouldNotProject(testCase)
            addpath(testCase.Stubs);
            for factory = {@TestProjectionFailure.circle, @TestProjectionFailure.slab}
                problem = factory{1}();
                reason = problem.project_x0();
                testCase.verifySubstring(reason, 'License checkout failed (stand-in for');
                % The initial point is left as it is.
                testCase.verifyEqual(problem.x0, [3; 3]);
            end
            % Bounds need no toolbox, and an unconstrained problem nothing at all.
            problem = TestProjectionFailure.box([3; 3]);
            testCase.verifyEmpty(problem.project_x0());
            testCase.verifyEqual(problem.x0, [2; 2]);
            problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [3; 3]));
            testCase.verifyEmpty(problem.project_x0());
            testCase.verifyEqual(problem.x0, [3; 3]);
            % The method is still called as a command, without an output.
            problem = TestProjectionFailure.circle();
            problem.project_x0;
            testCase.verifyEqual(problem.x0, [3; 3]);
        end
        function problemWithoutTheToolboxSaysSo(testCase)
            % The routines are taken off the path, as on an installation without the toolbox.
            for name = {'fmincon', 'lsqlin'}
                for attempt = 1:5
                    if isempty(which(name{1})), break; end
                    rmpath(fileparts(which(name{1})));
                end
                testCase.assumeEmpty(which(name{1}), sprintf('%s cannot be taken off the path here.', name{1}));
            end
            problem = TestProjectionFailure.circle();
            testCase.verifyEqual(problem.project_x0(), 'lsqlin and fmincon of the Optimization Toolbox are not available');
            testCase.verifyEqual(problem.x0, [3; 3]);
            problem = TestProjectionFailure.slab();
            testCase.verifyEqual(problem.project_x0(), 'lsqlin and fmincon of the Optimization Toolbox are not available');
        end
        function libraryRunWarnsOnceAndKeepsItsResults(testCase)
            [reference_text, reference] = testCase.runLibrary('project_x0', false);
            testCase.verifyEmpty(strfind(reference_text, 'could not be projected'));
            addpath(testCase.Stubs);
            [text, scores] = testCase.runLibrary('project_x0', true);
            text = regexprep(text, '\s+', ' ');
            % One warning, also with `silent`, that names the problems and the reason.
            testCase.verifyNumElements(strfind(text, 'could not be projected'), 1);
            testCase.verifySubstring(text, ['[WARNING] The initial points of 2 of the 3 problems of "projection_library" could not be projected ', ...
                'onto the feasible region (option project_x0): CIRCLE, SLAB. The solvers started from the initial points of these problems. ', ...
                'The reason for CIRCLE: License checkout failed (stand-in for fmincon).']);
            % The solvers started where they start without the projection (the initial point of BOX
            % is feasible), so the scores are those of a run without it.
            testCase.verifyEqual(scores, reference);
        end
        function singleProblemRunWarns(testCase)
            addpath(testCase.Stubs);
            options = struct('problem', TestProjectionFailure.circle(), 'project_x0', true, 'n_jobs', 1, 'max_tol_order', 1, ...
                'max_eval_factor', 4, 'score_only', true, 'silent', true, 'savepath', fullfile(testCase.WorkDir, 'results'));
            scores = [];
            text = evalc('scores = benchmark({@TestProjectionFailure.stay, @TestProjectionFailure.shrink}, options);');
            testCase.verifyNumElements(scores, 2);
            testCase.verifySubstring(regexprep(text, '\s+', ' '), ['[WARNING] The initial point of the problem could not be projected onto the feasible region ', ...
                '(option project_x0), so the solvers started from the initial point of the problem: License checkout failed (stand-in for fmincon).']);
        end
        function projectionThatWorksIsNotReported(testCase)
            % With the toolbox (skipped where it is missing or its licence cannot be checked out).
            problem = TestProjectionFailure.circle();
            try
                reason = problem.project_x0();
            catch failure
                testCase.assumeFail(failure.message);
            end
            testCase.assumeEmpty(reason, sprintf('The toolbox cannot be used here: %s', reason));
            testCase.verifyLessThan(problem.maxcv(problem.x0), 1e-6);
            [text, scores] = testCase.runLibrary('project_x0', true);
            testCase.verifyEmpty(strfind(text, 'could not be projected'));
            testCase.verifyNumElements(scores, 2);
        end
    end
end
