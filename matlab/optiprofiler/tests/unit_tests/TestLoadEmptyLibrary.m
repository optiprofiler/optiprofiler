classdef TestLoadEmptyLibrary < matlab.unittest.TestCase
%TESTLOADEMPTYLIBRARY A load whose filters leave one of several libraries without a problem uses the others.
%   Mirrors Python's test_load_empty_library.py.
    methods (Test)
        function oneLibraryWithoutAProblem(testCase)
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
            TestLoadReplot.makeExperiment(pwd, 'bench', 2, 1);
            file = dir(fullfile('bench', '*', 'test_log', 'data_for_loading.mat'));
            file = fullfile(file.folder, file.name);
            saved = load(file);
            first = saved.results_plibs{1};
            first.plib = 's2mpj';
            second = first;
            second.plib = 'custom';
            second.problem_names = {'OTHER1', 'OTHER2'};
            for order = {{first, second}, {second, first}}
                results_plibs = order{1};
                save(file, 'results_plibs');
                for draw_hist_plots = {'none', 'sequential'}
                    options = struct('load', 'latest', 'benchmark_id', 'bench', 'max_tol_order', 1, 'silent', true, ...
                        'savepath', fullfile(pwd, 'new'), 'draw_hist_plots', draw_hist_plots{1});
                    options.plibs = {first.plib};
                    [expected, expected_profiles] = benchmark(options);
                    options = rmfield(options, 'plibs');
                    options.problem_names = first.problem_names;
                    [scores, profiles] = benchmark(options);
                    testCase.verifyEqual(scores, expected);
                    testCase.verifyEqual(profiles, expected_profiles);
                end
            end
        end
    end
end
