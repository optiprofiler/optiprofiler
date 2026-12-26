classdef TestLoadThroughLink < matlab.unittest.TestCase
%TESTLOADTHROUGHLINK An experiment that is also reached through a symbolic link is one experiment.
%   Mirrors Python's test_load_search.py. A copy stays ambiguous, see TestExperimentIdentity.
    methods (Test)
        function theTimeStampIsNotAmbiguous(testCase)
            testCase.assumeTrue(isunix && usejava('jvm'));
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            data = dir(fullfile('bench', '*', 'test_log', 'data_for_loading.mat'));
            experiment = fileparts(data.folder);
            marker = dir(fullfile(data.folder, 'time_stamp_*.txt'));
            options = struct('load', marker.name(12:end-4), 'max_tol_order', 1, 'silent', true, 'draw_hist_plots', 'none', 'score_only', true);
            scores = benchmark(options);
            testCase.assertEqual(system(sprintf('ln -s "%s" "%s"', experiment, fullfile(pwd, 'newest'))), 0);
            testCase.verifyEqual(benchmark(options), scores);
            options.load = 'latest';
            testCase.verifyEqual(benchmark(options), scores);
        end
    end
end
