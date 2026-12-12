classdef TestLogWording < matlab.unittest.TestCase
%TESTLOGWORDING Small points of the wording of the log.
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
        function x = halve(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
        function x = raiseAtOnce(varargin)
            error('TestLogWording:cannotStart', 'this solver cannot start');
        end
        function x = returnNothing(fun, x0, varargin)
            fun(x0);
            x = [];
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
    end
    methods (Test)
        function tolerancesArePrintedAsPowersOfTen(testCase)
            % Every tolerance has the same form in the log and in report.txt, as in Python: 1e-1,
            % ..., 1e-10, where '%g' gave 0.1, 0.01, 0.001, 0.0001, 1e-05, ...
            cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            for k = 1:16
                [raw, formatted] = formatFloatScientificLatex(10 ^ (-k), 1);
                testCase.verifyEqual(raw, sprintf('1e-%d', k));
                testCase.verifyEqual(formatted, sprintf('10^{-%d}', k));
            end
            [raw, formatted] = formatFloatScientificLatex(1, 1);
            testCase.verifyEqual({raw, formatted}, {'1', '1'});
            [raw, formatted] = formatFloatScientificLatex(0.5, 1);
            testCase.verifyEqual({raw, formatted}, {'5e-1', '5 \times 10^{-1}'});
            [raw, formatted] = formatFloatScientificLatex(100, 1);
            testCase.verifyEqual({raw, formatted}, {'1e2', '10^{2}'});
        end
        function runWithoutOutputIsLoggedAsRecordedAtTheInitialPoint(testCase)
            % A solver that raises an error or returns nothing has no output: the value of the
            % initial point is recorded for it, and the log says so. A run that never evaluated the
            % objective function has no best value. The same lines as in Python.
            solvers = {@TestLogWording.raiseAtOnce, @TestLogWording.returnNothing, @TestLogWording.halve};
            options = struct('n_jobs', 1, 'max_tol_order', 1, 'score_only', true, 'solver_names', {{'raises', 'nothing', 'halves'}});
            options.problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P'));
            text = regexprep(evalc('benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifySubstring(text, 'Output result for P with raises (run 1/ 1): none, the initial point is recorded instead: f = 5.0000e+00.');
            testCase.verifySubstring(text, 'Best result for P with raises (run 1/ 1): none, no point was evaluated.');
            testCase.verifySubstring(text, 'Output result for P with nothing (run 1/ 1): none, the initial point is recorded instead: f = 5.0000e+00.');
            testCase.verifySubstring(text, 'Best result for P with nothing (run 1/ 1): f = 5.0000e+00.');
            testCase.verifySubstring(text, 'Output result for P with halves (run 1/ 1): f = 1.2500e+00.');
            testCase.verifySubstring(text, 'Best result for P with halves (run 1/ 1): f = 1.2500e+00.');
            % With constraints the violation is given as well.
            options.problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'xl', [-3; -3], 'xu', [3; 3], 'name', 'B'));
            text = regexprep(evalc('benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifySubstring(text, 'Output result for B with raises (run 1/ 1): none, the initial point is recorded instead: f = 5.0000e+00, maxcv = 0.0000e+00.');
            testCase.verifySubstring(text, 'Best result for B with raises (run 1/ 1): none, no point was evaluated.');
            testCase.verifySubstring(text, 'Output result for B with halves (run 1/ 1): f = 1.2500e+00, maxcv = 0.0000e+00.');
        end
        function selectionOptionsGivenWithAProblemAreAnnouncedAsNotApplied(testCase)
            solvers = {@TestLogWording.halve, @TestLogWording.halve};
            options = struct('n_jobs', 1, 'max_tol_order', 1, 'score_only', true, 'solver_names', {{'one', 'two'}});
            options.problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P'));
            given = options;
            given.plibs = {'s2mpj'};
            given.maxdim = 5;
            given.ptype = 'ub';
            lastwarn('', '');
            text = evalc('benchmark(solvers, given);');
            [message, identifier] = lastwarn();
            testCase.verifyEqual(identifier, 'MATLAB:benchmark:OptionsNotAppliedWithProblem');
            testCase.verifySubstring(message, ['The solvers are run on the problem given by the option `problem` only, so the following ', ...
                'options, which select problems from libraries, are not applied: plibs, maxdim, ptype.']);
            % The warning is also printed (MATLAB wraps its lines).
            testCase.verifySubstring(regexprep(text, '\s+', ' '), 'are not applied: plibs, maxdim, ptype.');
            % Nothing is announced without such an option, or in a silent run.
            lastwarn('', '');
            evalc('benchmark(solvers, options);');
            [~, identifier] = lastwarn();
            testCase.verifyEmpty(identifier);
            given.silent = true;
            evalc('benchmark(solvers, given);');
            [~, identifier] = lastwarn();
            testCase.verifyEmpty(identifier);
        end
        function problemsOutsideTheSelectionOfTheCallAreAnnounced(testCase)
            % The selector of a library applies the selection options itself. One that does not gets
            % one warning that names the problems and what they do not satisfy; the problems are
            % still solved. The same texts as in Python.
            root = fullfile(testCase.WorkDir, 'lazy_library');
            mkdir(root);
            TestLogWording.writeFile(fullfile(root, 'lazy_library_select.m'), sprintf( ...
                'function names = lazy_library_select(options)\nnames = {''QUAD1'', ''QUAD2'', ''QUAD3'', ''BOX2''};\nend\n'));
            TestLogWording.writeFile(fullfile(root, 'lazy_library_load.m'), sprintf([ ...
                'function problem = lazy_library_load(name)\n' ...
                'n = str2double(name(end));\n' ...
                's = struct(''fun'', @(x) sum(x.^2), ''x0'', ones(n, 1), ''name'', name);\n' ...
                'if strncmp(name, ''BOX'', 3), s.xl = -2 * ones(n, 1); s.xu = 2 * ones(n, 1); end\n' ...
                'problem = Problem(s);\nend\n']));
            registerProblemLibrary(struct('name', 'lazy_library', 'root', root, ...
                'select_function', 'lazy_library_select', 'load_function', 'lazy_library_load'));
            solvers = {@TestLogWording.halve, @TestLogWording.halve};
            base = struct('plibs', {{'lazy_library'}}, 'solver_names', {{'one', 'two'}}, 'n_jobs', 1, 'max_tol_order', 1, ...
                'score_only', true, 'solver_verbose', 0);
            duty = ['The selector of a problem library has to apply the options ptype, mindim, maxdim, minb, maxb, minlcon, ', ...
                'maxlcon, minnlcon, maxnlcon, mincon and maxcon that it receives; OptiProfiler solves the problems that ', ...
                'the selector returns, so these are in the results.'];

            options = base; options.maxdim = 2; options.ptype = 'u';
            text = regexprep(evalc('scores = benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifySize(scores, [2, 1]);
            testCase.verifySubstring(text, ['[WARNING] 2 of the 4 problems that the problem library "lazy_library" selected do not satisfy the ', ...
                'selection options of this call: QUAD3 (dimension 3 > maxdim = 2); BOX2 (type ''b'' is not in ptype = ''u''). ', duty]);

            options = base; options.mindim = 3; options.minb = 1; options.silent = true;
            text = regexprep(evalc('benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifySubstring(text, ['4 of the 4 problems that the problem library "lazy_library" selected do not satisfy the selection options ', ...
                'of this call: QUAD1 (dimension 1 < mindim = 3, number of bound constraints 0 < minb = 1); QUAD2 (dimension 2 ', ...
                '< mindim = 3, number of bound constraints 0 < minb = 1); QUAD3 (number of bound constraints 0 < minb = 1); ', ...
                'BOX2 (dimension 2 < mindim = 3).']);

            % The defaults are not held against a library, and options that every problem satisfies give no warning.
            options = base;
            testCase.verifyEmpty(strfind(evalc('benchmark(solvers, options);'), 'do not satisfy'));
            options = base; options.mindim = 1; options.maxdim = 3; options.ptype = 'ub'; options.maxcon = 0;
            testCase.verifyEmpty(strfind(evalc('benchmark(solvers, options);'), 'do not satisfy'));
        end
        function oneProblemIsAnnouncedInTheSingular(testCase)
            names = {{'A'}, {'A', 'B'}};
            expected = {'There is 1 problem from "wording_library_1" to test.', 'There are 2 problems from "wording_library_2" to test.'};
            for i = 1:2
                library = sprintf('wording_library_%d', i);
                root = fullfile(testCase.WorkDir, library);
                mkdir(root);
                TestLogWording.writeFile(fullfile(root, [library, '_select.m']), sprintf( ...
                    'function names = %s_select(options)\n names = {%s};\n end\n', library, strjoin(cellfun(@(name) sprintf('''%s''', name), names{i}, 'UniformOutput', false), ', ')));
                TestLogWording.writeFile(fullfile(root, [library, '_load.m']), sprintf([ ...
                    'function problem = %s_load(name)\n' ...
                    'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', 2, ''name'', name));\nend\n'], library));
                registerProblemLibrary(struct('name', library, 'root', root, ...
                    'select_function', [library, '_select'], 'load_function', [library, '_load']));
                options = struct('plibs', {{library}}, 'n_jobs', 1, 'max_tol_order', 1, 'score_only', true, 'solver_verbose', 0);
                text = evalc('benchmark({@TestLogWording.halve, @TestLogWording.halve}, options);');
                testCase.verifySubstring(regexprep(text, '\s+', ' '), expected{i});
            end
        end
    end
end
