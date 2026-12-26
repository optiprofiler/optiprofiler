classdef TestHistoryFileNames < matlab.unittest.TestCase
%TESTHISTORYFILENAMES Each problem of a library has history plots of its own.
%   Mirrors Python's test_history_file_names.py.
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
    end
    methods (Test)
        function namesAreTheSameInBothLanguages(testCase)
            % The same list as in test_history_file_names.py.
            names = {'P.1', 'P1_c924feb4.pdf'; 'P1', 'P1_aabc4f91.pdf'; 'A-1', 'A_1_ffed6430.pdf'; char([38382 39064]), 'problem_8acd50ed.pdf'};
            for k = 1:size(names, 1)
                testCase.verifyEqual(optiprofiler_internal.historyPdfFileName(names{k, 1}, true), names{k, 2});
            end
            testCase.verifyEqual(optiprofiler_internal.historyPdfFileName(char([38382 39064])), 'problem_8acd50ed.pdf');
            testCase.verifyEqual(optiprofiler_internal.historyPdfFileName('ROSENBR'), 'ROSENBR.pdf');
            file_names = optiprofiler_internal.distinctHistoryFileNames({'P.1', 'P1', 'ROSENBR', 'rosenbr', 'BEALE'});
            testCase.verifyEqual(sort(file_names.keys()), sort({'P.1', 'P1', 'ROSENBR', 'rosenbr'}));
            testCase.verifyEqual(optiprofiler_internal.distinctHistoryFileNames({'BEALE', 'HATFLDF'}).Count, uint64(0));
        end
        function eachProblemHasItsOwnPlots(testCase)
            root = fullfile(testCase.WorkDir, 'twins');
            mkdir(root);
            testCase.writeFile(fullfile(root, 'twins_select.m'), sprintf('function names = twins_select(options)\nnames = {''P.1'', ''P1'', char([38382 39064])};\nend\n'));
            testCase.writeFile(fullfile(root, 'twins_load.m'), sprintf('function problem = twins_load(name)\nproblem = Problem(struct(''name'', name, ''fun'', @(x) sum((x - numel(name)).^2), ''x0'', [1; 1]));\nend\n'));
            registerProblemLibrary(struct('name', 'twins', 'root', root, 'select_function', 'twins_select', 'load_function', 'twins_load'));
            for mode = {'parallel', 'sequential'}
                options = struct('plibs', {{'twins'}}, 'n_jobs', 1, 'silent', true, 'max_eval_factor', 3, 'max_tol_order', 1, ...
                    'draw_hist_plots', mode{1}, 'benchmark_id', mode{1});
                benchmark({@TestHistoryFileNames.stay, @TestHistoryFileNames.halve}, options);
                for folder = {'twins', fullfile('twins', 'raw'), fullfile('twins', 'cummin')}
                    files = dir(fullfile(testCase.WorkDir, mode{1}, '*', 'history_plots', folder{1}, '*.*'));
                    files = files(~[files.isdir]);
                    [~, stems] = cellfun(@fileparts, {files.name}, 'UniformOutput', false);
                    testCase.verifyEqual(sort(stems), sort({'P1_c924feb4', 'P1_aabc4f91', 'problem_8acd50ed'}), [mode{1} ' ' folder{1}]);
                end
            end
        end
    end
end
