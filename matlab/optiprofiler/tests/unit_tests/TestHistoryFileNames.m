classdef TestHistoryFileNames < matlab.unittest.TestCase
%TESTHISTORYFILENAMES Each problem of a library has history plots of its own.
%   Mirrors Python's test_history_file_names.py.
    properties
        OldCwd
        OldPath
        FileName
        DistinctFileNames
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source, fileparts(mfilename('fullpath')));
            cd(fullfile(source, 'private'));
            testCase.FileName = @historyPdfFileName;
            testCase.DistinctFileNames = @distinctHistoryFileNames;
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cd(fixture.Folder);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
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
    end
    methods (Test)
        function namesAreTheSameInBothLanguages(testCase)
            % The same list as in test_history_file_names.py.
            names = {'P.1', 'P1_c924feb4.pdf'; 'P1', 'P1_aabc4f91.pdf'; 'A-1', 'A_1_ffed6430.pdf'; char([38382 39064]), 'problem_8acd50ed.pdf'};
            for k = 1:size(names, 1)
                testCase.verifyEqual(testCase.FileName(names{k, 1}, true), names{k, 2});
            end
            testCase.verifyEqual(testCase.FileName(char([38382 39064])), 'problem_8acd50ed.pdf');
            testCase.verifyEqual(testCase.FileName('ROSENBR'), 'ROSENBR.pdf');
            file_names = testCase.DistinctFileNames({'P.1', 'P1', 'ROSENBR', 'rosenbr', 'BEALE'});
            testCase.verifyEqual(sort(file_names.keys()), sort({'P.1', 'P1', 'ROSENBR', 'rosenbr'}));
            testCase.verifyEqual(testCase.DistinctFileNames({'BEALE', 'HATFLDF'}).Count, uint64(0));
        end
        function eachProblemHasItsOwnPlots(testCase)
            library = TemporaryLibrary({'P.1', 'P1', char([38382 39064])}, ...
                'problem = Problem(struct(''name'', name, ''fun'', @(x) sum((x - numel(name)).^2), ''x0'', [1; 1]));');
            for mode = {'parallel', 'sequential'}
                options = struct('plibs', {{library.Name}}, 'n_jobs', 1, 'silent', true, 'max_eval_factor', 3, 'max_tol_order', 1, ...
                    'draw_hist_plots', mode{1}, 'benchmark_id', mode{1});
                benchmark({@TestHistoryFileNames.stay, @TestHistoryFileNames.halve}, options);
                for folder = {library.Name, fullfile(library.Name, 'raw'), fullfile(library.Name, 'cummin')}
                    files = dir(fullfile(pwd, mode{1}, '*', 'history_plots', folder{1}, '*.*'));
                    files = files(~[files.isdir]);
                    if isempty(files), continue; end
                    [~, stems] = cellfun(@fileparts, {files.name}, 'UniformOutput', false);
                    testCase.verifyEqual(sort(stems), sort({'P1_c924feb4', 'P1_aabc4f91', 'problem_8acd50ed'}), [mode{1} ' ' folder{1}]);
                end
                testCase.verifyNotEmpty(dir(fullfile(pwd, mode{1}, '*', 'history_plots', library.Name, 'P1_*.*')));
            end
        end
    end
end
