classdef TestHistoryLogTicks < matlab.unittest.TestCase
%TESTHISTORYLOGTICKS The logarithmic axis of a history plot labels its ticks through the LaTeX interpreter.
%   With the default interpreter, recent MATLAB releases export a label such as 10^2 of this axis with
%   the base at the edge of the page and the exponent apart from it, in a size that cannot be read.

    properties (Access = private)
        CurrentDirectory
        Draw
        Options
        Figure
    end

    methods (TestMethodSetup)

        function setupDrawing(testCase)
            testCase.CurrentDirectory = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.Draw = @drawFunMaxcvMeritHist;
            cd(testCase.CurrentDirectory);
            options = struct();
            options.(ProfileOptionKey.LINE_COLORS.value) = [0, 0.4470, 0.7410; 0.8500, 0.3250, 0.0980];
            options.(ProfileOptionKey.LINE_STYLES.value) = {'-', '-.'};
            options.(ProfileOptionKey.LINE_WIDTHS.value) = 1.5;
            options.(ProfileOptionKey.ERRORBAR_TYPE.value) = 'minmax';
            options.(ProfileOptionKey.HIST_AGGREGATION.value) = 'min';
            options.(ProfileOptionKey.XLABEL_DATA_PROFILE.value) = 'Number of simplex gradients';
            testCase.Options = options;
            testCase.Figure = figure('Visible', 'off');
        end

    end

    methods (TestMethodTeardown)

        function closeFigure(testCase)
            try
                close(testCase.Figure);
            catch
            end
            cd(testCase.CurrentDirectory);
        end

    end

    methods (Test)

        function testLogarithmicAxisUsesLatexTickLabels(testCase)
            % Two solvers, one run, four evaluations each: the values change, so the axis is logarithmic.
            histories = zeros(2, 1, 4);
            histories(1, 1, :) = [100, 10, 1, 0.1];
            histories(2, 1, :) = [50, 5, 0.5, 0.05];
            ax = axes(testCase.Figure);
            testCase.Draw(ax, histories, {'first', 'second'}, false, 2, 0, [4; 4], testCase.Options);
            testCase.verifyEqual(ax.YScale, 'log');
            testCase.verifyEqual(ax.TickLabelInterpreter, 'latex');
        end

        function testConstantHistoryKeepsLinearAxis(testCase)
            % A history without any change stays on a linear axis, whose labels are plain numbers.
            histories = 3 * ones(2, 1, 4);
            ax = axes(testCase.Figure);
            testCase.Draw(ax, histories, {'first', 'second'}, false, 2, 0, [4; 4], testCase.Options);
            testCase.verifyEqual(ax.YScale, 'linear');
        end

    end

end
