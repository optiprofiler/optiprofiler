classdef TestRoundTicks < matlab.unittest.TestCase
%TESTROUNDTICKS The ticks of linear axes are round numbers, and those of a history of one evaluation are readable.
%   The same table as in Python's test_plotting.py.
    properties
        RoundTicks
        Draw
        SavedPath
        OldCwd
    end
    methods (TestMethodSetup)
        function obtainPrivateHelpers(testCase)
            testCase.SavedPath = path;
            testCase.OldCwd = pwd;
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source);
            cd(fullfile(source, 'private'));
            testCase.RoundTicks = @roundTicks;
            testCase.Draw = @drawFunMaxcvMeritHist;
            cd(testCase.OldCwd);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.SavedPath);
        end
    end
    methods (Static)
        function x = slow(fun, x0, varargin)
            for k = 1:150, fun(x0); end
            x = x0 / 2;
            fun(x);
        end
        function x = fast(fun, x0, varargin)
            x = x0 / 2;
            fun(x);
        end
    end
    methods (Test)
        function theTable(testCase)
            expected = {5, 0:5; 6, 0:2:6; 10, 0:2:10; 11, 0:5:10; 25, 0:5:25; 37, 0:10:30; 74, 0:20:60; 250, 0:50:250; 366, 0:100:300; 12345, 0:5000:10000};
            for row = expected'
                testCase.verifyEqual(testCase.RoundTicks(row{1}), row{2});
            end
        end
        function theTicksOfTheProfiles(testCase)
            testCase.assumeTrue(usejava('jvm'));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cd(fixture.Folder);
            problem_names = {'BEALE', 'ROSENBR'};
            testCase.assumeEqual(exist('s2mpj_load', 'file'), 2);
            benchmark({@TestRoundTicks.slow, @TestRoundTicks.fast}, struct('problem_names', {problem_names}, 'semilogx', false, 'n_jobs', 1, ...
                'max_tol_order', 1, 'silent', true, 'draw_hist_plots', 'none', 'summarize_data_profiles', false));
            files = dir(fullfile('out', '*', 'test_log', 'profile_figs', '*.fig'));
            testCase.assertNotEmpty(files);
            checked = 0;
            for file = files'
                fig = openfig(fullfile(file.folder, file.name), 'invisible');
                close_figure = onCleanup(@() close(fig));
                for ax = findobj(fig, 'Type', 'axes')'
                    ticks = ax.XTick;
                    if numel(ticks) > 2 && max(ticks) >= 5 && ~contains(file.name, 'log-ratio')
                        steps = diff(ticks(ticks > 1));
                        testCase.verifyLessThanOrEqual(numel(ticks), 7);
                        testCase.verifyTrue(any(steps(1) == [1, 2, 5]' .* 10.^(0:6), 'all'), file.name);
                        testCase.verifyEqual(steps, repmat(steps(1), size(steps)));
                        checked = checked + 1;
                    end
                end
                clear close_figure;
            end
            testCase.verifyGreaterThan(checked, 0);
        end
        function theHistoryOfOneEvaluation(testCase)
            options = struct('errorbar_type', 'minmax', 'hist_aggregation', 'min', 'line_colors', [0, 0.4, 0.7; 0.9, 0.4, 0], ...
                'line_styles', {{'-', '--'}}, 'line_widths', [1, 1], 'xlabel_data_profile', 'Evaluations / (n+1)');
            fig = figure('Visible', 'off');
            cleanup = onCleanup(@() close(fig));
            ax = axes(fig);
            testCase.Draw(ax, reshape([3, 2], 2, 1, 1), {'A', 'B'}, false, 1, 0, [1; 1], options);
            drawnow;
            testCase.verifyEqual(ax.XLim, [0.25, 0.75]);
            testCase.verifyLessThanOrEqual(max(cellfun(@numel, ax.XTickLabel)), 6);
        end
    end
end
