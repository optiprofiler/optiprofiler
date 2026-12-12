classdef TestOptionChecks < matlab.unittest.TestCase
%TESTOPTIONCHECKS Unusual values of the options are rejected by the option checks, before any solver runs.
%   The MATLAB twin of the Python tests of the option checks (test_option_checks.py).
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
            setappdata(0, 'TestOptionChecksCalls', {});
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
            setappdata(0, 'TestOptionChecksCalls', [getappdata(0, 'TestOptionChecksCalls'), {'stay'}]);
            fun(x0);
            x = x0;
        end
        function x = zero(fun, x0, varargin)
            setappdata(0, 'TestOptionChecksCalls', [getappdata(0, 'TestOptionChecksCalls'), {'zero'}]);
            x = zeros(size(x0));
            fun(x);
        end
        function calls = calls()
            calls = getappdata(0, 'TestOptionChecksCalls');
        end
        function value = fail(varargin) %#ok<STOUT>
            error('TestOptionChecks:deliberate', 'deliberate failure');
        end
        function value = meritThatRecords(fun_value, ~, ~)
            setappdata(0, 'TestOptionChecksSeen', [getappdata(0, 'TestOptionChecksSeen'), {TestOptionChecks.calls()}]);
            value = fun_value;
        end
        function value = weightThatRecords(x)
            setappdata(0, 'TestOptionChecksSeen', [getappdata(0, 'TestOptionChecksSeen'), {TestOptionChecks.calls()}]);
            value = 1 + 0 * x;
        end
        function value = scoreThatRecords(profile_scores)
            setappdata(0, 'TestOptionChecksSeen', [getappdata(0, 'TestOptionChecksSeen'), {TestOptionChecks.calls()}]);
            value = mean(profile_scores(:, :, 1, 1), 2);
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
        function checked = profileOptions(options)
            % The private check of the profile options, called from its folder.
            old = cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            back = onCleanup(@() cd(old));
            checked = checkValidityProfileOptions({@TestOptionChecks.stay, @TestOptionChecks.zero}, options);
        end
        function checked = problemOptions(options)
            old = cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            back = onCleanup(@() cd(old));
            checked = checkValidityProblemOptions(options, struct());
        end
    end
    methods (Access = private)
        function varargout = runProblem(testCase, varargin)
            % A run of two solvers on one problem of two variables.
            options = struct('problem', Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P')), ...
                'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, 'score_only', true, 'silent', true, ...
                'savepath', fullfile(testCase.WorkDir, 'results'));
            for i = 1:2:numel(varargin)
                options.(varargin{i}) = varargin{i + 1};
            end
            if isequal(options.problem, 'none')
                % A run on a library: no problem is given.
                options = rmfield(options, 'problem');
            end
            setappdata(0, 'TestOptionChecksCalls', {});
            [varargout{1:nargout}] = benchmark({@TestOptionChecks.stay, @TestOptionChecks.zero}, options);
        end
        function varargout = runLibrary(testCase, varargin)
            % The same run on a library of one problem: profiles are built and the score functions are applied.
            root = fullfile(testCase.WorkDir, 'checks_library');
            if ~isfolder(root)
                mkdir(root);
                TestOptionChecks.writeFile(fullfile(root, 'checks_library_select.m'), sprintf( ...
                    'function names = checks_library_select(options)\nnames = {''P''};\nend\n'));
                TestOptionChecks.writeFile(fullfile(root, 'checks_library_load.m'), sprintf([ ...
                    'function problem = checks_library_load(name)\n' ...
                    'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', [2; 1], ''name'', name));\nend\n']));
                registerProblemLibrary(struct('name', 'checks_library', 'root', root, ...
                    'select_function', 'checks_library_select', 'load_function', 'checks_library_load'));
            end
            [varargout{1:nargout}] = testCase.runProblem('problem', 'none', 'plibs', {'checks_library'}, varargin{:});
        end
        function verifyRefused(testCase, call, identifier, fragments)
            % The call raises the error with this identifier, whose message holds the fragments.
            try
                call();
                testCase.verifyFail(sprintf('No error; expected %s.', identifier));
            catch refused
                testCase.verifyEqual(refused.identifier, identifier, refused.message);
                if nargin > 3
                    if ~iscell(fragments), fragments = {fragments}; end
                    for i = 1:numel(fragments)
                        testCase.verifySubstring(refused.message, fragments{i});
                    end
                end
            end
        end
    end
    methods (Test)
        function numbersOfOtherClassesAreTakenAsDoubles(testCase)
            % int8(2) as max_tol_order passed the check and failed after the solvers had run, in
            % the powers of ten of the tolerances.
            checked = TestOptionChecks.profileOptions(struct('n_runs', int8(2), 'n_jobs', uint16(3), 'seed', int32(7), ...
                'max_tol_order', int8(2), 'max_eval_factor', single(1.5), 'solver_verbose', uint8(2), 'line_widths', single([1, 2])));
            names = fieldnames(checked);
            for i = 1:numel(names)
                testCase.verifyClass(checked.(names{i}), 'double', names{i});
            end
            testCase.verifyEqual(checked, struct('n_runs', 2, 'n_jobs', 3, 'seed', 7, 'max_tol_order', 2, ...
                'max_eval_factor', 1.5, 'solver_verbose', 2, 'line_widths', [1, 2]));
            checked = TestOptionChecks.problemOptions(struct('mindim', int8(2), 'maxdim', single(5), 'minb', uint8(0), 'maxb', Inf, ...
                'mincon', int16(1), 'maxcon', int16(9)));
            testCase.verifyEqual(checked, struct('mindim', 2, 'maxdim', 5, 'minb', 0, 'maxb', Inf, 'mincon', 1, 'maxcon', 9));
            names = fieldnames(checked);
            for i = 1:numel(names)
                testCase.verifyClass(checked.(names{i}), 'double', names{i});
            end
            scores = testCase.runLibrary('max_tol_order', int8(2), 'n_runs', int8(1), 'max_eval_factor', single(2));
            testCase.verifySize(scores, [2, 1]);
            testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
        end
        function lineWidthsAreFinitePositiveAndBounded(testCase)
            % An empty or infinite width passed the check and left the profiles undrawn; a width of
            % 2^70 points ended the MATLAB session when the first figure was drawn.
            for value = {{}, [], '', 'x', true, NaN, Inf, -Inf, -1, 0, [1, NaN], [2, 0], 1 + 2i, ones(2, 2), @(x) 1}
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('line_widths', {value{1}})), ...
                    'MATLAB:checkValidityProfileOptions:line_widthsNotValid', 'should be a positive finite scalar or vector');
            end
            for value = {2 ^ 70, 1e300, 1001, [1, 5000]}
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('line_widths', value{1})), ...
                    'MATLAB:checkValidityProfileOptions:line_widthsTooLarge', 'cannot be larger than 1000');
            end
            for value = {1, 1.5, [1, 2.5], [1; 2], 1000, 1e-3}
                checked = TestOptionChecks.profileOptions(struct('line_widths', value{1}));
                testCase.verifyEqual(checked.line_widths, value{1});
            end
        end
        function benchmarkIdHasAtMost255Characters(testCase)
            testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('benchmark_id', repmat('b', 1, 256))), ...
                'MATLAB:checkValidityProfileOptions:benchmark_idTooLong', 'cannot have more than 255 characters (it has 256)');
            % '.' stays what it was: the results go into `savepath` itself.
            for value = {'a.b-c_1', '.', repmat('b', 1, 255)}
                checked = TestOptionChecks.profileOptions(struct('benchmark_id', value{1}));
                testCase.verifyEqual(checked.benchmark_id, value{1});
            end
        end
        function savepathIsCheckedButNotCreatedByTheOptionCheck(testCase)
            new = fullfile(testCase.WorkDir, 'new', 'deeper');
            checked = TestOptionChecks.profileOptions(struct('savepath', string(new)));
            testCase.verifyEqual(checked.savepath, new);
            testCase.verifyFalse(isfolder(fullfile(testCase.WorkDir, 'new')));
            % A call that a later check rejects leaves nothing behind.
            testCase.verifyRefused(@() testCase.runProblem('savepath', new, 'errorbar_type', 'x'), ...
                'MATLAB:checkValidityProfileOptions:errorbar_typeNotValid');
            testCase.verifyFalse(isfolder(fullfile(testCase.WorkDir, 'new')));
            a_file = fullfile(testCase.WorkDir, 'file.txt');
            TestOptionChecks.writeFile(a_file, 'x');
            testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('savepath', a_file)), ...
                'MATLAB:checkValidityProfileOptions:savepathNotFolder', 'The option `savepath` is not a folder');
            testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('savepath', fullfile(a_file, 'below', 'deeper'))), ...
                'MATLAB:checkValidityProfileOptions:savepathNotFolder', {'cannot be created, because', 'file.txt is not a folder'});
            for value = {'', '   ', ""}
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('savepath', value{1})), ...
                    'MATLAB:checkValidityProfileOptions:savepathNotValid', 'cannot be empty');
            end
            % A relative path is taken as it is.
            checked = TestOptionChecks.profileOptions(struct('savepath', 'relative folder'));
            testCase.verifyEqual(checked.savepath, 'relative folder');
            testCase.verifyFalse(isfolder(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private', 'relative folder')));
            % A run that writes nothing creates nothing either.
            testCase.runProblem('savepath', new);
            testCase.verifyFalse(isfolder(fullfile(testCase.WorkDir, 'new')));
        end
        function runCreatesTheSavepathItNeeds(testCase)
            new = fullfile(testCase.WorkDir, 'new', 'deeper');
            testCase.runProblem('savepath', new, 'score_only', false, 'draw_hist_plots', 'none');
            listing = dir(new);
            testCase.verifyEqual(setdiff({listing.name}, {'.', '..'}), {'out'});
            experiments = dir(fullfile(new, 'out'));
            testCase.verifyNumElements(setdiff({experiments.name}, {'.', '..'}), 1);
        end
        function problemIsAProblem(testCase)
            % A name, a struct or anything else that is not a Problem failed inside the run, after
            % the folder of the experiment had been created. An empty field is not a Problem
            % either: with `load` it is refused as every problem is, without `load` as a value of
            % the wrong class.
            problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'name', 'P'));
            for value = {'ROSENBR', "ROSENBR", 3, struct('name', 'P'), @(x) 0, {problem}, [problem, problem], [], {}}
                testCase.verifyRefused(@() testCase.runProblem('problem', value{1}, 'score_only', false), ...
                    'MATLAB:benchmark:problemNotProblem', 'The option `problem` must be a Problem object, not a value of class');
                testCase.verifyEmpty(TestOptionChecks.calls());
            end
            testCase.verifyFalse(isfolder(fullfile(testCase.WorkDir, 'results')));
            testCase.verifyRefused(@() benchmark(struct('load', '20200101_000000', 'problem', [], 'savepath', testCase.WorkDir)), ...
                'MATLAB:benchmark:ProblemWithLoad');
            scores = testCase.runProblem('problem', problem);
            testCase.verifySize(scores, [2, 1]);
            testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
        end
        function problemLibraryIsListedOnce(testCase)
            testCase.verifyRefused(@() TestOptionChecks.problemOptions(struct('plibs', {{'s2mpj', 'S2MPJ'}})), ...
                'MATLAB:checkValidityProblemOptions:plibsNotUnique', 'must list each problem library once, but the following libraries are given more than once: s2mpj.');
            checked = TestOptionChecks.problemOptions(struct('plibs', {{'s2mpj'}}));
            testCase.verifyEqual(checked.plibs, {'s2mpj'});
        end
        function emptyColoursStylesAndTypeAreRefused(testCase)
            % An empty cell of colours or of styles passed the check of its elements; the profiles
            % could then not be drawn, and were written as SVG charts without a word. An empty
            % `ptype` selected no problem.
            cases = {
                'line_colors', {}, 'MATLAB:checkValidityProfileOptions:line_colorsEmpty';
                'line_colors', zeros(0, 3), 'MATLAB:checkValidityProfileOptions:line_colorsMatrixNotValid';
                'bar_colors', {}, 'MATLAB:checkValidityProfileOptions:bar_colorsEmpty';
                'bar_colors', zeros(0, 3), 'MATLAB:checkValidityProfileOptions:bar_colorsMatrixNotValid';
                'line_styles', {}, 'MATLAB:checkValidityProfileOptions:line_stylesEmpty';
                };
            testCase.assertSize(cases, [5, 3]);
            for i = 1:size(cases, 1)
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct(cases{i, 1}, {cases{i, 2}})), cases{i, 3});
            end
            for value = {'', ""}
                testCase.verifyRefused(@() TestOptionChecks.problemOptions(struct('ptype', value{1})), ...
                    'MATLAB:checkValidityProblemOptions:ptypeEmpty', 'The option `ptype` cannot be empty');
            end
            % What was valid is accepted as before; the letters of `ptype` are taken in either case.
            checked = TestOptionChecks.profileOptions(struct('line_colors', {{'r', 'b'}}, 'bar_colors', [0, 0.5, 1], 'line_styles', {{'-', '--o'}}));
            testCase.verifyEqual(checked.line_colors, [1, 0, 0; 0, 0, 1]);
            testCase.verifyEqual(checked.bar_colors, [0, 0.5, 1]);
            testCase.verifyEqual(checked.line_styles, {'-', '--o'});
            checked = TestOptionChecks.problemOptions(struct('ptype', 'UB'));
            testCase.verifyEqual(checked.ptype, 'ub');
        end
        function solverNamesHaveVisibleCharacters(testCase)
            for names = {{'', 'b'}, {'a', '   '}, {sprintf('\t'), 'b'}, {"", "b"}}
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('solver_names', {names{1}})), ...
                    'MATLAB:checkValidityProfileOptions:solver_namesEmptyName', 'must give each solver a name that is not empty');
            end
            checked = TestOptionChecks.profileOptions(struct('solver_names', {{' a', 'b '}}));
            testCase.verifyEqual(checked.solver_names, {' a', 'b '});
        end
        function repeatedIndexOfSolversToLoadIsNamed(testCase)
            testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('load', 'latest', 'solvers_to_load', [2, 1, 2, 3, 3])), ...
                'MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid', 'the following indices are given more than once: 2, 3.');
            for value = {true, [true, false], 'ab', {1, 2}, 1, [0, 1], [1.5, 2], []}
                testCase.verifyRefused(@() TestOptionChecks.profileOptions(struct('load', 'latest', 'solvers_to_load', {value{1}})), ...
                    'MATLAB:checkValidityProfileOptions:solvers_to_loadNotValid');
            end
            checked = TestOptionChecks.profileOptions(struct('load', 'latest', 'solvers_to_load', int8([3, 1])));
            testCase.verifyEqual(checked.solvers_to_load, [3, 1]);
            testCase.verifyClass(checked.solvers_to_load, 'double');
        end
        function scoreFunctionWhoseResultCannotBeUsedIsNamed(testCase)
            % The weight function failed in the arithmetic of the integral ("Incorrect dimensions
            % for matrix multiplication"), or its text was used as numbers.
            cases = {
                'score_weight_fun', @(x) 'x', 'MATLAB:integrate:score_weight_funOutputNotValid', 'it returned a value of class char and size [1 1]';
                'score_weight_fun', @(x) [], 'MATLAB:integrate:score_weight_funOutputNotValid', 'must accept an array and return real numbers, one for each point (or one for all)';
                'score_weight_fun', @(x) 1i * x, 'MATLAB:integrate:score_weight_funOutputNotValid', 'it returned a value of class complex double';
                'score_weight_fun', @(x) ones(2, 7), 'MATLAB:integrate:score_weight_funOutputNotValid', 'it returned a value of class double and size [2 7]';
                'score_weight_fun', @(x) {1}, 'MATLAB:integrate:score_weight_funOutputNotValid', 'class cell';
                'score_fun', @(p) 1, 'MATLAB:benchmark:score_funOutputWrongSize', 'must return one score per solver';
                'score_fun', @(p) ones(5, 1), 'MATLAB:benchmark:score_funOutputWrongSize', 'must return one score per solver';
                'score_fun', @(p) [], 'MATLAB:benchmark:score_funOutputWrongSize', 'must return one score per solver';
                'score_fun', @(p) 'xy', 'MATLAB:benchmark:score_funOutputNotReal', 'must return real numeric scores';
                'score_fun', @(p) [1i; 2], 'MATLAB:benchmark:score_funOutputNotReal', 'must return real numeric scores';
                };
            for i = 1:size(cases, 1)
                testCase.verifyRefused(@() testCase.runLibrary(cases{i, 1}, cases{i, 2}), cases{i, 3}, cases{i, 4});
                % The functions of the user are applied to the results of the solvers.
                testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'}, cases{i, 4});
                % The run of a single problem builds no profile, so the score functions are not looked at.
                testCase.verifySize(testCase.runProblem(cases{i, 1}, cases{i, 2}), [2, 1]);
            end
        end
        function functionsOfTheUserAreFirstCalledAfterTheSolvers(testCase)
            % An experiment whose merit or score function fails keeps the results of its solvers,
            % to be loaded with a corrected function; so none of them is tried before the run.
            functions = struct('merit_fun', @TestOptionChecks.meritThatRecords, 'score_weight_fun', @TestOptionChecks.weightThatRecords, ...
                'score_fun', @TestOptionChecks.scoreThatRecords);
            names = fieldnames(functions);
            for i = 1:numel(names)
                setappdata(0, 'TestOptionChecksSeen', {});
                testCase.runLibrary(names{i}, functions.(names{i}));
                seen = getappdata(0, 'TestOptionChecksSeen');
                testCase.verifyNotEmpty(seen, names{i});
                testCase.verifyTrue(all(cellfun(@(calls) isequal(calls, {'stay', 'zero'}), seen)), names{i});
            end
        end
        function functionOfTheUserThatRaisesIsLeftToTheRun(testCase)
            % Such a function may work on the data of the run; if it does not, the run fails as
            % before, after the solvers.
            for name = {'merit_fun', 'score_weight_fun', 'score_fun'}
                try
                    testCase.runLibrary(name{1}, @TestOptionChecks.fail);
                    testCase.verifyFail(['No error with a ', name{1}, ' that raises.']);
                catch failure
                    if strcmp(name{1}, 'merit_fun')
                        testCase.verifyEqual(failure.identifier, 'MATLAB:benchmark:merit_fun_error');
                        failure = failure.cause{1};
                    end
                    testCase.verifyEqual(failure.identifier, 'TestOptionChecks:deliberate', name{1});
                end
                testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'}, name{1});
            end
        end
        function functionsOfTheUserThatWorkAreUsedAsBefore(testCase)
            [plain_scores, plain_profile_scores] = testCase.runLibrary();
            testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
            custom = testCase.runLibrary('merit_fun', @(f, v, v0) f + 100 * v, 'score_weight_fun', @(x) 1 ./ (1 + x), ...
                'score_fun', @(p) mean(p(:, :, 1, 1), 2));
            testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
            testCase.verifySize(custom, size(plain_scores));
            % A constant weight and the default score function give the default scores, bit for bit.
            [scores, profile_scores] = testCase.runLibrary('score_weight_fun', @(x) 1 + 0 * x, 'score_fun', @(p) mean(p(:, :, 1, 1), 2));
            testCase.verifyEqual(scores, plain_scores);
            testCase.verifyEqual(profile_scores, plain_profile_scores);
            [scores, profile_scores] = testCase.runLibrary('score_weight_fun', @(x) true);
            testCase.verifyEqual(scores, plain_scores);
            testCase.verifyEqual(profile_scores, plain_profile_scores);
        end
        function weightOfTheWrongKindIsRefusedWhereItIsUsed(testCase)
            % The values of the weight function are checked at the points of the profiles.
            old = cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            back = onCleanup(@() cd(old));
            curve = [0, 1, 3; 0.5, 1, 1];
            options = struct('score_weight_fun', @(x) 1 ./ (1 + x));
            testCase.verifyGreaterThan(integrate(curve, 'perf', options), 0);
            for weight = {@(x) 'a', @(x) 1i + x, @(x) [x, x], @(x) {x}, @(x) repmat('a', size(x))}
                options.score_weight_fun = weight{1};
                testCase.verifyRefused(@() integrate(curve, 'perf', options), 'MATLAB:integrate:score_weight_funOutputNotValid', ...
                    'must accept an array and return real numbers, one for each point (or one for all)');
            end
        end
        function meritFunctionThatReturnsNoNumberIsNamedInTheError(testCase)
            % The merit function is first called after the solvers. A text, a vector or a complex
            % number that it returned was used as if it were numbers, or failed where the values
            % are compared, with an error that named neither the option nor the function.
            cases = {@(f, v, v0) 'bad', 'class char and size [1 3]'; @(f, v, v0) [f, f], 'class double and size [1 2]'; ...
                @(f, v, v0) [], 'class double and size [0 0]'; @(f, v, v0) 1i, 'class complex double and size [1 1]'; ...
                @(f, v, v0) {f}, 'class cell and size [1 1]'};
            for i = 1:size(cases, 1)
                try
                    testCase.runLibrary('merit_fun', cases{i, 1});
                    testCase.verifyFail(['No error: ', cases{i, 2}]);
                catch failure
                    testCase.verifyEqual(failure.identifier, 'MATLAB:benchmark:merit_fun_error');
                    testCase.verifyNumElements(failure.cause, 1);
                    testCase.verifyEqual(failure.cause{1}.identifier, 'MATLAB:meritFunCompute:merit_funOutputNotValid');
                    testCase.verifySubstring(failure.cause{1}.message, 'The option `merit_fun` must return a real number; for fun_value = ');
                    testCase.verifySubstring(failure.cause{1}.message, ['it returned a value of ', cases{i, 2}]);
                end
                testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
            end
            % A logical or an integer is a real number.
            testCase.verifySize(testCase.runLibrary('merit_fun', @(f, v, v0) f > 1), [2, 1]);
            testCase.verifySize(testCase.runLibrary('merit_fun', @(f, v, v0) int32(f)), [2, 1]);
        end
        function modifierOfTheCustomFeatureThatReturnsTheWrongThingIsNamed(testCase)
            cases = {
                'mod_x0', @(rs, p) ones(4, 1), 'MATLAB:Feature:mod_x0_OutputNotValid', 'a vector of 2 real numbers (the dimension of the problem); it returned a value of class double and size [4 1]';
                'mod_x0', @(rs, p) 1, 'MATLAB:Feature:mod_x0_OutputNotValid', 'it returned a value of class double and size [1 1]';
                'mod_x0', @(rs, p) 'ab', 'MATLAB:Feature:mod_x0_OutputNotValid', 'it returned a value of class char and size [1 2]';
                'mod_x0', @(rs, p) [1i; 2], 'MATLAB:Feature:mod_x0_OutputNotValid', 'it returned a value of class complex double and size [2 1]';
                'mod_affine', @(rs, p) eye(2), 'MATLAB:Feature:mod_affine_OutputsNotValid', 'The option `mod_affine` of the custom feature must return the 3 values (A, b, inv)';
                'mod_bounds', @(rs, p) p.xl, 'MATLAB:Feature:mod_bounds_OutputsNotValid', 'The option `mod_bounds` of the custom feature must return the 2 values (xl, xu)';
                'mod_linear_ub', @(rs, p) zeros(0, 2), 'MATLAB:Feature:mod_linear_ub_OutputsNotValid', 'The option `mod_linear_ub` of the custom feature must return the 2 values (aub, bub)';
                'mod_linear_eq', @(rs, p) zeros(0, 2), 'MATLAB:Feature:mod_linear_eq_OutputsNotValid', 'The option `mod_linear_eq` of the custom feature must return the 2 values (aeq, beq)';
                };
            for i = 1:size(cases, 1)
                testCase.verifyRefused(@() testCase.runProblem('feature_name', 'custom', cases{i, 1}, cases{i, 2}), cases{i, 3}, cases{i, 4});
                testCase.verifyEmpty(TestOptionChecks.calls(), cases{i, 1});
            end
            % An error that the modifier raises itself is not replaced.
            testCase.verifyRefused(@() testCase.runProblem('feature_name', 'custom', 'mod_bounds', @TestOptionChecks.failWithTwoOutputs), 'TestOptionChecks:deliberate');
        end
        function modifiersOfTheCustomFeatureThatReturnTheRightThingsWork(testCase)
            scores = testCase.runProblem('feature_name', 'custom', 'mod_x0', @(rs, p) p.x0 + 1, ...
                'mod_affine', @TestOptionChecks.twice, 'mod_bounds', @TestOptionChecks.box);
            testCase.verifySize(scores, [2, 1]);
            testCase.verifyEqual(TestOptionChecks.calls(), {'stay', 'zero'});
            % A row is a point as well.
            scores = testCase.runProblem('feature_name', 'custom', 'mod_x0', @(rs, p) p.x0' + 1);
            testCase.verifySize(scores, [2, 1]);
        end
        function pointOfTheWrongSizeIsNamedByAFeaturedProblem(testCase)
            % A solver that asked for a value at a point of another size got "Incorrect dimensions
            % for matrix multiplication" from inside the featured problem.
            problem = Problem(struct('fun', @(x) sum(x .^ 2), 'x0', [2; 1], 'cub', @(x) x(1) - 1, 'ceq', @(x) x(2) - 1));
            for feature = {'plain', 'noisy'}
                for method = {'fun', 'cub', 'ceq'}
                    for point = {[], zeros(3, 1), [1, 2, 3], 4, 'ab', {1, 2}, [1i; 2], zeros(2, 2)}
                        featured = FeaturedProblem(problem, Feature(feature{1}), 10, 1);
                        testCase.verifyRefused(@() featured.(method{1})(point{1}), sprintf('MATLAB:FeaturedProblem:%sInvalidPoint', method{1}), ...
                            sprintf('The point given to `%s` must be a real vector with 2 entries', method{1}));
                    end
                end
            end
            % A row is the point that its column is, as it is for maxcv, and the values are those of the problem.
            for method = {'fun', 'cub', 'ceq'}
                featured = FeaturedProblem(problem, Feature('plain'), 10, 1);
                of_row = featured.(method{1})([2, 1]);
                of_column = featured.(method{1})([2; 1]);
                testCase.verifyEqual(of_row, of_column);
                testCase.verifyEqual(of_column, problem.(method{1})([2; 1]));
            end
        end
        function conditionFactorThatOverflowsIsNamed(testCase)
            testCase.verifyRefused(@() testCase.runProblem('feature_name', 'linearly_transformed', 'condition_factor', 2 ^ 70), ...
                'MATLAB:Feature:AffineTransformationInvalid', {'The option `condition_factor` = 1.18059e+21 is too large for a problem of dimension 2', ...
                'the entries of the transformation must be finite, but its condition number, 2^sqrt(condition_factor * n / 2) = 2^3.43597e+10, overflows'});
            testCase.verifyEmpty(TestOptionChecks.calls());
            testCase.verifySize(testCase.runProblem('feature_name', 'linearly_transformed', 'condition_factor', 4), [2, 1]);
        end
        function featureOptionOfAnotherFeatureIsNamed(testCase)
            testCase.verifyRefused(@() testCase.runProblem('feature_name', 'plain', 'noise_level', 1e-3), ...
                'MATLAB:Feature:InvalidOptionForFeature', 'The option `noise_level` is not valid for the feature ''plain''.');
            testCase.verifyRefused(@() Feature('noisy', struct('mesh_size', 1)), ...
                'MATLAB:Feature:InvalidOptionForFeature', 'The option `mesh_size` is not valid for the feature ''noisy''.');
        end
    end
    methods (Static)
        function [A, b, inv] = twice(~, problem)
            A = 2 * eye(problem.n);
            b = zeros(problem.n, 1);
            inv = 0.5 * eye(problem.n);
        end
        function [xl, xu] = failWithTwoOutputs(varargin) %#ok<STOUT>
            error('TestOptionChecks:deliberate', 'deliberate failure');
        end
        function [xl, xu] = box(~, problem)
            xl = -10 * ones(problem.n, 1);
            xu = 10 * ones(problem.n, 1);
        end
    end
end
