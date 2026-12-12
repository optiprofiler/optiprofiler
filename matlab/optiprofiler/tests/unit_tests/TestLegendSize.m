classdef TestLegendSize < matlab.unittest.TestCase
%TESTLEGENDSIZE The names in the legend of a panel have the size of the tick labels and stay inside the panel.
%   MATLAB writes a legend at nine tenths of the font size of its axes, so the names of the
%   solvers were the smallest text of every page, and a legend of long names was wider than the
%   page (its frame crossed the panel, its text was cut).
    properties (Access = private)
        PlaceLegend
        Figure
    end
    methods (TestMethodSetup)
        function takePrivateFunction(testCase)
            current = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            cd(fullfile(source_dir, 'private'));
            testCase.PlaceLegend = @placeSolverLegend;
            cd(current);
            testCase.Figure = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100, 100, 640, 480]);
            testCase.addTeardown(@() close(testCase.Figure));
        end
    end
    methods (Access = private)
        function [lgd, ax, panel_points] = legendOf(testCase, names, axes_size)
            % The legend that OptiProfiler places on a panel with one curve for each name.
            clf(testCase.Figure);
            ax = axes(testCase.Figure);
            hold(ax, 'on');
            for i = 1:numel(names)
                plot(ax, [0, 1], [0, i], 'DisplayName', names{i});
            end
            hold(ax, 'off');
            set(ax, 'FontSize', axes_size);
            testCase.PlaceLegend(ax, numel(names), 'southeast');
            lgd = ax.Legend;
            position = getpixelposition(ax);
            panel_points = position(3) * 72 / get(groot, 'ScreenPixelsPerInch');
        end
        function width = renderedWidth(testCase, lgd)
            % The width in points that MATLAB gives the legend when the figure is rendered.
            drawnow;
            position = getpixelposition(lgd);
            width = position(3) * 72 / get(groot, 'ScreenPixelsPerInch');
            testCase.assertGreaterThan(width, 0);
        end
    end
    methods (Test)
        function namesHaveTheSizeOfTheTickLabels(testCase)
            for axes_size = [10, 9]
                lgd = testCase.legendOf({'first', 'second\_solver'}, axes_size);
                testCase.verifyEqual(lgd.FontSize, axes_size);
                testCase.verifyEqual(lgd.Interpreter, 'latex');
            end
            % The longest name that leaves the legend within 65 % of the panel keeps that size.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            longest = floor((0.65 * panel - 40) / (0.6 * 10));
            testCase.assertGreaterThan(longest, 20);
            lgd = testCase.legendOf({repmat('a', 1, longest), 'b'}, 10);
            testCase.verifyEqual(lgd.FontSize, 10);
            lgd = testCase.legendOf({repmat('a', 1, longest + 3), 'b'}, 10);
            testCase.verifyLessThan(lgd.FontSize, 10);
        end
        function legendOfLongNamesTakesAtMostTwoThirdsOfThePanel(testCase)
            % Between 7 and 10 points the text is as large as 65 % of the width of the panel allow.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            n_characters = round((0.65 * panel - 40) / (0.6 * 8.5));
            lgd = testCase.legendOf({repmat('a', 1, n_characters), 'b'}, 10);
            testCase.verifyLessThan(lgd.FontSize, 10);
            testCase.verifyGreaterThan(lgd.FontSize, 7);
            testCase.verifyEqual(lgd.FontSize, (0.65 * panel - 40) / (0.6 * n_characters), 'RelTol', 1e-12);
            testCase.verifyLessThanOrEqual(testCase.renderedWidth(lgd), 0.65 * panel);
            % A name that does not fit so at 7 points keeps them while the legend is inside the panel.
            n_characters = round(((0.65 + 0.96) / 2 * panel - 40) / (0.6 * 7));
            lgd = testCase.legendOf({repmat('a', 1, n_characters), 'b'}, 10);
            testCase.verifyEqual(lgd.FontSize, 7);
            testCase.verifyLessThanOrEqual(testCase.renderedWidth(lgd), panel);
        end
        function namesAreWrittenAtSixPointsAtTheLeast(testCase)
            % Between 7 and 6 points the text is as large as the width of the panel allows.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            n_characters = round((0.96 * panel - 40) / (0.6 * 6.5));
            name = repmat('a', 1, n_characters);
            lgd = testCase.legendOf({name, 'b'}, 10);
            testCase.verifyEqual(lgd.FontSize, (0.96 * panel - 40) / (0.6 * n_characters), 'RelTol', 1e-12);
            testCase.verifyGreaterThan(lgd.FontSize, 6);
            testCase.verifyLessThan(lgd.FontSize, 7);
            testCase.verifyEqual(lgd.String, {name, 'b'});
            testCase.verifyLessThanOrEqual(testCase.renderedWidth(lgd), panel);
        end
        function nameThatDoesNotFitAtSixPointsIsShownByItsEnds(testCase)
            % The frame of a legend of names of 300 characters was almost three times as wide as
            % the page. Smaller text is no way out in MATLAB: its PDF files do not show LaTeX text
            % of less than about 4 points as the figure holds it. Such a name is shortened.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            room = floor((0.96 * panel - 40) / (0.6 * 6));
            for n_characters = [room + 1, 150, 300]
                name = [repmat('a', 1, n_characters - 1), 'z'];
                lgd = testCase.legendOf({name, repmat('W', 1, 20)}, 10);
                testCase.verifyEqual(lgd.FontSize, 6);
                shown = lgd.String{1};
                testCase.verifyNumElements(shown, room);
                n_first = ceil((room - 3) / 2);
                testCase.verifyEqual(shown, [repmat('a', 1, n_first), '...', repmat('a', 1, room - 3 - n_first - 1), 'z']);
                % The other name is short and stays as it is.
                testCase.verifyEqual(lgd.String{2}, repmat('W', 1, 20));
                testCase.verifyLessThanOrEqual(testCase.renderedWidth(lgd), panel);
            end
            % The longest name that fits at 6 points is not shortened.
            name = repmat('a', 1, room);
            lgd = testCase.legendOf({name, 'b'}, 10);
            testCase.verifyEqual(lgd.String{1}, name);
            testCase.verifyEqual(lgd.FontSize, (0.96 * panel - 40) / (0.6 * room), 'RelTol', 1e-12);
        end
        function shortenedNameKeepsItsLatexEscapesWhole(testCase)
            % An underscore is written \_ for LaTeX: a name is cut between characters that it shows.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            room = floor((0.96 * panel - 40) / (0.6 * 6));
            lgd = testCase.legendOf({repmat('\_', 1, 300), 'b'}, 10);
            shown = lgd.String{1};
            n_first = ceil((room - 3) / 2);
            testCase.verifyEqual(shown, [repmat('\_', 1, n_first), '...', repmat('\_', 1, room - 3 - n_first)]);
            lgd = testCase.legendOf({[repmat('\textbackslash{}', 1, 150), repmat('\^{}', 1, 150)], 'b'}, 10);
            shown = lgd.String{1};
            testCase.verifyEqual(shown, [repmat('\textbackslash{}', 1, n_first), '...', repmat('\^{}', 1, room - 3 - n_first)]);
        end
        function charactersOfTheLatexEscapesAreNotCounted(testCase)
            % An underscore is written \_ for LaTeX and shows one character.
            [~, ~, panel] = testCase.legendOf({'a', 'b'}, 10);
            n_characters = round((0.65 * panel - 40) / (0.6 * 8.5));
            plain = testCase.legendOf({repmat('a', 1, n_characters), 'b'}, 10);
            plain_size = plain.FontSize;
            testCase.assertLessThan(plain_size, 10);
            escaped = testCase.legendOf({[repmat('a', 1, n_characters - 10), repmat('\_', 1, 10)], 'b'}, 10);
            testCase.verifyEqual(escaped.FontSize, plain_size, 'RelTol', 1e-12);
            other = testCase.legendOf({[repmat('a', 1, n_characters - 6), '\textbackslash{}\^{}\~{}\#\%\&'], 'b'}, 10);
            testCase.verifyEqual(other.FontSize, plain_size, 'RelTol', 1e-12);
        end
        function panelWithoutCurvesIsLeftAsItWas(testCase)
            % No solver may have evaluated anything: the panel then has no curve and no legend entry.
            clf(testCase.Figure);
            ax = axes(testCase.Figure);
            try
                testCase.PlaceLegend(ax, 2, 'northeast');
            catch failure
                testCase.verifyFail(sprintf('The legend of a panel without curves failed: %s', failure.message));
            end
            testCase.verifyEmpty(findobj(ax, 'Type', 'line'));
        end
        function legendOfManySolversKeepsItsCompactSizes(testCase)
            % More than ten solvers are listed beside the panel, in the sizes chosen for that.
            sizes = [8, 7, 6];
            counts = [11, 21, 31];
            for i = 1:numel(counts)
                names = arrayfun(@(k) sprintf('solver%d', k), 1:counts(i), 'UniformOutput', false);
                lgd = testCase.legendOf(names, 10);
                testCase.verifyEqual(lgd.FontSize, sizes(i));
                testCase.verifyEqual(lgd.Location, 'eastoutside');
            end
        end
    end
end
