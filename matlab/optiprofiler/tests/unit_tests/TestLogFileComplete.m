classdef TestLogFileComplete < matlab.unittest.TestCase
%TESTLOGFILECOMPLETE The log file of an experiment records what the command window showed, also before the file existed.
%   Mirrors Python's test_log_file_complete.py.
    properties
        OldCwd
        OldPath
        OldRegistry
        OldDiary
        OldDiaryFile
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.OldRegistry = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY');
            testCase.OldDiary = get(0, 'Diary');
            testCase.OldDiaryFile = get(0, 'DiaryFile');
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', fullfile(testCase.WorkDir, 'registry.mat'));
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            diary('off');
            set(0, 'DiaryFile', testCase.OldDiaryFile);
            if strcmp(testCase.OldDiary, 'on'), diary('on'); end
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
        function x = half(fun, x0, varargin)
            x = x0 / 2;
            fun(x);
        end
        function writeFile(file, code)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
        function text = logOf(folder)
            log = dir(fullfile(folder, '**', 'log.txt'));
            assert(isscalar(log));
            text = regexprep(fileread(fullfile(log.folder, log.name)), '\s+', ' ');
        end
    end
    methods (Access = private)
        function [solvers, options] = library(testCase)
            root = fullfile(testCase.WorkDir, 'library');
            mkdir(root);
            TestLogFileComplete.writeFile(fullfile(root, 'log_library_select.m'), sprintf( ...
                'function names = log_library_select(options)\n names = {''P'', ''Q''};\n end\n'));
            TestLogFileComplete.writeFile(fullfile(root, 'log_library_load.m'), sprintf([ ...
                'function problem = log_library_load(name)\n' ...
                'x0 = [2; 1];\nif strcmp(name, ''Q''), x0 = [1; 3; 2]; end\n' ...
                's = struct(''fun'', @(x) sum(x.^2), ''x0'', x0, ''name'', name);\n' ...
                'problem = Problem(s);\n end\n']));
            registerProblemLibrary(struct('name', 'log_library', 'root', root, ...
                'select_function', 'log_library_select', 'load_function', 'log_library_load'));
            solvers = {@TestLogFileComplete.stay, @TestLogFileComplete.zero, @TestLogFileComplete.half};
            options = struct('plibs', {{'log_library'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'summarize_log_ratio_profiles', true);
        end
    end
    methods (Test)
        function logFileHoldsTheMessagesPrintedBeforeItWasOpened(testCase)
            [solvers, options] = testCase.library();
            % Three solvers and log-ratio profiles: a warning while the options are checked, before the
            % folder of the experiment exists.
            options.savepath = testCase.WorkDir;
            options.benchmark_id = 'saved';
            warning_state = warning('off', 'backtrace');
            restore = onCleanup(@() warning(warning_state));
            % (evalc would disable the diary, so the output of the calls goes to the command window.)
            benchmark(solvers, options);
            log = TestLogFileComplete.logOf(fullfile(testCase.WorkDir, 'saved'));
            testCase.verifySubstring(log, 'The log-ratio profiles are available only when there are exactly two solvers');

            % A load prints the description of the loaded experiment, and its warnings, before its log file exists.
            load_options = struct('load', 'latest', 'benchmark_id', 'saved', 'savepath', fullfile(testCase.WorkDir, 'loaded'), ...
                'n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'seed', 3);
            cd(testCase.WorkDir);
            benchmark(load_options);
            log = TestLogFileComplete.logOf(fullfile(testCase.WorkDir, 'loaded'));
            expected = {'Loading data from the directory', 'Information about the loaded experiment', ...
                'the following options are not applied: seed.'};
            for i = 1:numel(expected)
                testCase.verifySubstring(log, expected{i});
            end
            % The file records these lines once, in the order of the command window.
            testCase.verifyNumElements(strfind(log, 'Information about the loaded experiment'), 1);
            testCase.verifyLessThan(strfind(log, 'Loading data from the directory'), strfind(log, 'Information about the loaded experiment'));
        end
        function callersDiaryIsKeptAndReceivesTheEarlyMessages(testCase)
            [solvers, options] = testCase.library();
            options.score_only = true;
            options.savepath = testCase.WorkDir;
            own_diary = fullfile(testCase.WorkDir, 'own_diary.txt');
            diary(own_diary);
            warning_state = warning('off', 'backtrace');
            restore = onCleanup(@() warning(warning_state));
            benchmark(solvers, options);
            testCase.verifyEqual(get(0, 'Diary'), 'on');
            testCase.verifyEqual(get(0, 'DiaryFile'), own_diary);
            diary('off');
            testCase.verifySubstring(regexprep(fileread(own_diary), '\s+', ' '), ...
                'The log-ratio profiles are available only when there are exactly two solvers');
            % A run without a log file leaves no file behind.
            testCase.verifyEmpty(dir(fullfile(testCase.WorkDir, '**', 'log.txt')));
        end
    end
end
