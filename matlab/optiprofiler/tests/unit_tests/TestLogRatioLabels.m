classdef TestLogRatioLabels < matlab.unittest.TestCase
%TESTLOGRATIOLABELS The names of the two solvers of a log-ratio profile stand in its corners and fit the panel.
%   The same cases as in the Python tests of the labels of the log-ratio profiles.
    properties (Access = private)
        CurrentDirectory
        LogRatioAxes
        DrawLogRatio
    end
    methods (TestMethodSetup)
        function takePrivateFunctions(testCase)
            testCase.CurrentDirectory = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.LogRatioAxes = @getLogRatioProfileAxes;
            testCase.DrawLogRatio = @drawLogRatioProfiles;
            cd(testCase.CurrentDirectory);
        end
    end
    methods (Test)
        function namesOfTheSolversStandInTheCornersAndFitThePanel(testCase)
            work = [5, 5; 7, 7; 3, NaN; NaN, 2];
            [x, y, ratio_max, n_fail] = testCase.LogRatioAxes(work, struct('perf', {cell(2, 2)}, 'data', {cell(2, 2)}, 'log_ratio', {cell(1, 2)}));
            options = struct('bar_colors', [0, 0.447, 0.741; 0.85, 0.325, 0.098]);
            long_name = repmat('a', 1, 150);
            names = {{'first', 'second'}, {long_name, 'second'}};
            for i = 1:numel(names)
                fig = figure('Visible', 'off');
                guard = onCleanup(@() close(fig));
                ax = axes(fig);
                testCase.DrawLogRatio(ax, x, y, ratio_max, n_fail, names{i}, options);
                yyaxis(ax, 'left');
                testCase.verifyEqual(ax.YLim, [-1.1, 1.1]);
                labels = findobj(ax, 'Type', 'text');
                testCase.assertNumElements(labels, 2);
                strings = arrayfun(@(label) char(label.String), labels, 'UniformOutput', false);
                % A name of 150 characters does not fit at 6 points and is shown by its ends.
                position = getpixelposition(ax);
                room = floor(0.9 * position(3) * 72 / get(groot, 'ScreenPixelsPerInch') / (0.6 * 6));
                shown = names{i}{1};
                if numel(shown) > room
                    n_first = ceil((room - 3) / 2);
                    shown = [shown(1:n_first), '...', shown(end - (room - 3 - n_first) + 1:end)];
                end
                lower = labels(strcmp(strings, shown));
                upper = labels(strcmp(strings, names{i}{2}));
                testCase.assertNumElements(lower, 1);
                testCase.assertNumElements(upper, 1);
                % The first solver, whose bars go down, is named in the lower right corner; the
                % second, whose bars go up, in the upper left corner.
                testCase.verifyEqual(lower.Units, 'normalized');
                testCase.verifyEqual(lower.Position(1:2), [0.97, 0.04]);
                testCase.verifyEqual(lower.HorizontalAlignment, 'right');
                testCase.verifyEqual(lower.VerticalAlignment, 'bottom');
                testCase.verifyEqual(upper.Position(1:2), [0.03, 0.96]);
                testCase.verifyEqual(upper.HorizontalAlignment, 'left');
                testCase.verifyEqual(upper.VerticalAlignment, 'top');
                testCase.verifyEqual(upper.FontSize, 24);
                % The names are written as the legends of the other profiles are: through LaTeX.
                testCase.verifyEqual(lower.Interpreter, 'latex');
                testCase.verifyEqual(upper.Interpreter, 'latex');
                if i == 1
                    testCase.verifyEqual(lower.FontSize, 24);
                else
                    % A name of 150 characters is written at 6 points, the smallest size that a PDF
                    % file of MATLAB shows as the figure holds it, and shortened to fit the panel.
                    testCase.verifyEqual(lower.FontSize, 6);
                    testCase.verifyLessThan(numel(shown), 150);
                    testCase.verifyNumElements(shown, room);
                    drawnow;
                    set(lower, 'Units', 'pixels');
                    extent = get(lower, 'Extent');
                    testCase.verifyLessThanOrEqual(extent(3), position(3));
                end
                clear guard;
            end
        end
    end
end
