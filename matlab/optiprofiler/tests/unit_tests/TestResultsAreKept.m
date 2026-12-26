classdef TestResultsAreKept < matlab.unittest.TestCase
%TESTRESULTSAREKEPT An experiment never replaces the folder of another one, and its results are really saved.
    properties (Access = private)
        SaveResults
        ExclusiveDirectory
    end
    methods (TestMethodSetup)
        function useATemporaryFolder(testCase)
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source);
            current = pwd;
            cd(fullfile(source, 'private'));
            testCase.SaveResults = @saveResultsForLoading;
            testCase.ExclusiveDirectory = @exclusiveDirectory;
            cd(current);
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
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
        function options = options(varargin)
            options = struct('problem_names', {{'ROSENBR'}}, 'n_jobs', 1, 'max_eval_factor', 2, 'max_tol_order', 1, ...
                'draw_hist_plots', 'none', 'silent', true);
            for k = 1:2:numel(varargin), options.(varargin{k}) = varargin{k + 1}; end
        end
    end
    methods (Test)
        function anotherExperimentOfTheSameSecondIsKept(testCase)
            % Another experiment with the same settings holds the folder of this second and of the next ones.
            names = {'stay', 'halve'};
            solvers = {@TestResultsAreKept.stay, @TestResultsAreKept.halve};
            benchmark(solvers, TestResultsAreKept.options('solver_names', names));
            first = dir(fullfile('out', '*', 'test_log'));
            [~, name] = fileparts(first(1).folder(1:end - numel('/test_log')));
            prefix = name(1:end - numel('yyyyMMdd_HHmmss'));
            now_ = datetime('now');
            for k = 0:20
                other = fullfile('out', [prefix, char(datetime(now_ + seconds(k), 'Format', 'yyyyMMdd_HHmmss'))]);
                [~, ~] = mkdir(other);
                fclose(fopen(fullfile(other, 'mine.txt'), 'w'));
            end
            benchmark(solvers, TestResultsAreKept.options('solver_names', names, 'seed', 1));
            testCase.verifyNumElements(dir(fullfile('out', '*', 'mine.txt')), 21);
            saved = dir(fullfile('out', '*', 'test_log', 'data_for_loading.mat'));
            testCase.verifyNumElements(saved, 2);
            stamps = dir(fullfile('out', '*', 'test_log', 'time_stamp_*.txt'));
            testCase.verifyNumElements(unique({stamps.name}), 2);
            % The later one is the latest for a load, and it is found by its own time stamp.
            latest = sort({stamps.name});
            text = evalc(['benchmark(struct(''load'', ''', latest{2}(12:end - 4), ''', ''benchmark_id'', ''out'', ''max_tol_order'', 1, ''draw_hist_plots'', ''none''));']);
            testCase.verifySubstring(regexprep(text, '\s', ''), [prefix, latest{2}(12:end - 4)]);
        end
        function aFolderIsTakenOnce(testCase)
            testCase.verifyTrue(testCase.ExclusiveDirectory('taken'));
            testCase.verifyTrue(isfolder(fullfile(pwd, 'taken')));
            testCase.verifyFalse(testCase.ExclusiveDirectory('taken'));
            testCase.verifyFalse(testCase.ExclusiveDirectory(fullfile(pwd, 'taken')));
        end
        function largeResultsAreInTheFile(testCase)
            % The limit of 2 GB is replaced by one of 1 kB.
            results = {struct('values', magic(20))};
            testCase.SaveResults('small.mat', results);
            testCase.SaveResults('large.mat', results, 1000);
            for name = {'small.mat', 'large.mat'}
                saved = load(name{1}, 'results_plibs');
                testCase.verifyEqual(saved.results_plibs, results);
            end
            testCase.verifySubstring(TestResultsAreKept.header('small.mat'), 'MATLAB 5.0 MAT-file');
            testCase.verifySubstring(TestResultsAreKept.header('large.mat'), 'MATLAB 7.3 MAT-file');
        end
    end
    methods (Static)
        function text = header(name)
            fid = fopen(name);
            text = char(fread(fid, 100)');
            fclose(fid);
        end
    end
end
