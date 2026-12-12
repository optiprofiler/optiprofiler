classdef TestHistoryLabels < matlab.unittest.TestCase
%TESTHISTORYLABELS Labels of the history plots: plain words, the shift on a second line, one font size on a page.
%   The same cases and texts as in the Python test of the labels of the history plots.
    properties (Access = private)
        DrawHistory
        SavedPath
        Figure
    end
    properties (Constant)
        Shift = 'shifted up by $2.22 \times 10^{-16}$'
    end
    methods (TestMethodSetup)
        function obtainPrivateHelper(testCase)
            testCase.SavedPath = path;
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source);
            old = pwd;
            restore = onCleanup(@() cd(old));
            cd(fullfile(source, 'private'));
            testCase.DrawHistory = @drawHist;
            testCase.Figure = figure('Visible', 'off');
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            close(testCase.Figure);
            path(testCase.SavedPath);
        end
    end
    methods (Access = private)
        function ticks = decadeTicks(testCase, values)
            % The labelled ticks of the y-axis of the history of one solver with these values (the
            % second solver has the same history).
            history = repmat(reshape(values, 1, 1, []), 2, 1, 1);
            options = struct('errorbar_type', 'minmax', 'hist_aggregation', 'min', ...
                'line_colors', [0, 0.4, 0.7; 0.9, 0.4, 0], 'line_styles', {{'-', '--'}}, ...
                'line_widths', [1, 1], 'xlabel_data_profile', 'Number of simplex gradients');
            clf(testCase.Figure);
            panel = subplot(1, 1, 1, 'Parent', testCase.Figure);
            testCase.DrawHistory(history, history, history, values(1), values(1), values(1), {'a', 'b'}, {panel}, false, 'u', 2, ...
                numel(values) * ones(2, 1), options, 420);
            testCase.verifyEqual(panel.YScale, 'log');
            limits = panel.YLim;
            ticks = round(log10(panel.YTick(panel.YTick >= limits(1) & panel.YTick <= limits(2))));
        end
        function [ticks, labels, mode] = axisTicks(testCase, values)
            % The ticks of the y-axis of the same history that lie on the axis, with their labels.
            history = repmat(reshape(values, 1, 1, []), 2, 1, 1);
            options = struct('errorbar_type', 'minmax', 'hist_aggregation', 'min', ...
                'line_colors', [0, 0.4, 0.7; 0.9, 0.4, 0], 'line_styles', {{'-', '--'}}, ...
                'line_widths', [1, 1], 'xlabel_data_profile', 'Number of simplex gradients');
            clf(testCase.Figure);
            panel = subplot(1, 1, 1, 'Parent', testCase.Figure);
            testCase.DrawHistory(history, history, history, values(1), values(1), values(1), {'a', 'b'}, {panel}, false, 'u', 2, ...
                numel(values) * ones(2, 1), options, 420);
            testCase.verifyEqual(panel.YScale, 'log');
            limits = panel.YLim;
            on_axis = panel.YTick >= limits(1) & panel.YTick <= limits(2);
            ticks = panel.YTick(on_axis);
            mode = panel.YTickLabelMode;
            labels = reshape(cellstr(panel.YTickLabel), 1, []);
            if strcmp(mode, 'manual')
                labels = labels(on_axis);
            end
        end
        function [texts, sizes] = labels(testCase, is_cum, ptype, default_height)
            % Function values and constraint violations that reach zero (so that they are shifted
            % on the logarithmic axis), and merit values that stay positive.
            fun = reshape([4, 4, 1, 2, 0, 1], [2, 1, 3]);
            maxcv = reshape([2, 2, 0, 1, 0, 0], [2, 1, 3]);
            merit = reshape([9, 9, 5, 6, 3, 4], [2, 1, 3]);
            options = struct('errorbar_type', 'minmax', 'hist_aggregation', 'min', ...
                'line_colors', [0, 0.4, 0.7; 0.9, 0.4, 0], 'line_styles', {{'-', '--'}}, ...
                'line_widths', [1, 1], 'xlabel_data_profile', 'Number of simplex gradients');
            clf(testCase.Figure);
            n_panels = 1 + 2 * ~strcmp(ptype, 'u');
            panels = arrayfun(@(k) subplot(1, n_panels, k, 'Parent', testCase.Figure), 1:n_panels, 'UniformOutput', false);
            testCase.DrawHistory(fun, maxcv, merit, 4, 2, 9, {'a', 'b'}, panels, is_cum, ptype, 2, 3 * ones(2, 1), options, default_height);
            texts = cellfun(@(ax) strjoin(reshape(cellstr(ax.YLabel.String), 1, []), newline), panels, 'UniformOutput', false);
            sizes = cellfun(@(ax) ax.YLabel.FontSize, panels);
            testCase.verifyTrue(all(cellfun(@(ax) strcmp(ax.YLabel.Interpreter, 'latex'), panels)));
        end
    end
    methods (Test)
        function labelsUsePlainWordsWithTheShiftOnTheSecondLine(testCase)
            texts = testCase.labels(false, 'n', 420);
            testCase.verifyEqual(texts, {['Function values', newline, testCase.Shift], ...
                ['Maximum constraint violations', newline, testCase.Shift], 'Merit function values'});
            texts = testCase.labels(true, 'n', 420);
            testCase.verifyEqual(texts, {['Cumulative minimum of function values', newline, testCase.Shift], ...
                ['Cumulative minimum of maximum constraint violations', newline, testCase.Shift], ...
                'Cumulative minimum of merit function values'});
            texts = testCase.labels(true, 'u', 420);
            testCase.verifyEqual(texts, {['Cumulative minimum of function values', newline, testCase.Shift]});
        end
        function decadesOfAWideAxisAreLabelled(testCase)
            % MATLAB labelled as few as two decades of an axis of sixteen. Every decade is labelled
            % up to seven of them, and about six of a longer axis.
            testCase.verifyEqual(testCase.decadeTicks([1e3, 1, 1e-3, 1e-12]), -12:3:3);
            testCase.verifyEqual(testCase.decadeTicks([100, 10, 1, 0.1, 0.01]), -2:2);
            testCase.verifyEqual(testCase.decadeTicks([1e6, 1e3, 1]), 0:6);
            testCase.verifyEqual(testCase.decadeTicks([1e7, 1e3, 1]), 0:2:6);
            % The labelled decades are multiples of the step: 10^0 is labelled, not 10^-14 and 10^2.
            testCase.verifyEqual(testCase.decadeTicks([1e2, 1, 1e-14]), -12:3:0);
            testCase.verifyEqual(testCase.decadeTicks([150, 1, 1e-16]), -16:4:0);
        end
        function narrowAxisLabelsOneTwoAndFive(testCase)
            % An axis with one or two decades on it had one or two labels: 10^0 alone on an axis
            % from 0.1 to 6. The values 1, 2 and 5 of each decade are labelled.
            [ticks, labels] = testCase.axisTicks([6, 2, 0.11]);
            testCase.verifyEqual(ticks, [0.1, 0.2, 0.5, 1, 2, 5], 'RelTol', 1e-12);
            testCase.verifyEqual(labels, {'$0.1$', '$0.2$', '$0.5$', '$1$', '$2$', '$5$'});
            [ticks, labels] = testCase.axisTicks([30, 20, 5]);
            testCase.verifyEqual(ticks, [5, 10, 20], 'RelTol', 1e-12);
            testCase.verifyEqual(labels, {'$5$', '$10$', '$20$'});
            % Far from 1 the labels are multiples of powers of ten.
            [ticks, labels] = testCase.axisTicks([3e-12, 1e-12, 2e-13]);
            testCase.verifyEqual(ticks, [2e-13, 5e-13, 1e-12, 2e-12], 'RelTol', 1e-12);
            testCase.verifyEqual(labels, {'$2 \times 10^{-13}$', '$5 \times 10^{-13}$', '$10^{-12}$', '$2 \times 10^{-12}$'});
            % An axis of less than a decade keeps the ticks of MATLAB, which are not decades there.
            [ticks, ~, mode] = testCase.axisTicks([9, 8, 7]);
            testCase.verifyEqual(mode, 'auto');
            testCase.verifyGreaterThanOrEqual(numel(ticks), 2);
        end
        function allTheLabelsOfOnePageHaveOneFontSize(testCase)
            % The size was counted for each label from its text with the LaTeX markup of the shift,
            % so that the labels of the middle panels were much smaller than the others.
            for ptype = {'u', 'n'}
                for is_cum = [false, true]
                    [~, sizes] = testCase.labels(is_cum, ptype{1}, 420);
                    testCase.verifyEqual(sizes, 10 * ones(size(sizes)));
                end
            end
            % In a small figure the longest label that the page can have sets the size of them all.
            [~, sizes] = testCase.labels(false, 'n', 200);
            expected = 1.5 * 200 / length('Cumulative minimum of maximum constraint violations');
            testCase.verifyEqual(sizes, expected * ones(1, 3), 'RelTol', 1e-12);
        end
    end
end
