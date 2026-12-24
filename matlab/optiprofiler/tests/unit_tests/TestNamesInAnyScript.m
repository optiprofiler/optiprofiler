classdef TestNamesInAnyScript < matlab.unittest.TestCase
%TESTNAMESINANYSCRIPT A solver whose name LaTeX cannot draw keeps its name in every figure.
    properties (Access = private)
        PlaceLegend
        NamesForFigure
        NeedsPlainText
    end
    methods (TestMethodSetup)
        function takePrivateFunctions(testCase)
            current = pwd;
            cd(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src', 'private'));
            testCase.PlaceLegend = @placeSolverLegend;
            testCase.NamesForFigure = @namesForFigure;
            testCase.NeedsPlainText = @needsPlainText;
            cd(current);
        end
    end
    methods (Access = private)
        function lgd = legendOf(testCase, names)
            fig = figure('Visible', 'off', 'Units', 'pixels', 'Position', [100, 100, 640, 480]);
            testCase.addTeardown(@() close(fig));
            ax = axes(fig);
            hold(ax, 'on');
            shown = testCase.NamesForFigure(names);
            for i = 1:numel(names), plot(ax, [0, 1], [0, i], 'DisplayName', shown{i}); end
            testCase.PlaceLegend(ax, numel(names), 'southeast');
            lgd = ax.Legend;
        end
    end
    methods (Test)
        function asciiNamesAreWrittenByLatexAsBefore(testCase)
            lgd = testCase.legendOf({'a_b', '50% & $x$'});
            testCase.verifyEqual(lgd.Interpreter, 'latex');
            testCase.verifyEqual(lgd.String, {'a\_b', '50\% \& \$x\$'});
        end
        function otherNamesAreWrittenAsTheyAre(testCase)
            chinese = [char([31639 27861]), ' 1'];
            for count = [2, 12]
                names = arrayfun(@(k) sprintf('a_%d', k), 1:count, 'UniformOutput', false);
                names{2} = chinese;
                lgd = testCase.legendOf(names);
                testCase.verifyEqual(lgd.Interpreter, 'none');
                testCase.verifyEqual(lgd.String, names);
            end
        end
        function onlyLettersThatLatexCannotDrawCount(testCase)
            testCase.verifyFalse(testCase.NeedsPlainText({'plain', 'with ~ and \', "string"}));
            testCase.verifyTrue(testCase.NeedsPlainText({'plain', ['step ', char(945)]}));
        end
        function everyPageOfABenchmarkShowsTheName(testCase)
            root = tempname;
            mkdir(root);
            testCase.addTeardown(@() rmdir(root, 's'));
            chinese = char([31639 27861]);
            options = struct('plibs', {{'custom'}}, 'maxdim', 2, 'n_jobs', 1, 'max_eval_factor', 5, 'max_tol_order', 1, 'silent', true, ...
                'savepath', root, 'draw_hist_plots', 'none', 'summarize_log_ratio_profiles', true, 'solver_names', {{chinese, 'a_b'}});
            testCase.verifyWarningFree(@() benchmark({@(f, x0) TestNamesInAnyScript.search(f, x0, 0.5), @(f, x0) TestNamesInAnyScript.search(f, x0, 0.9)}, options));
            % MATLAB's own libraries must not be used by the tool.
            tool = 'env -u LD_LIBRARY_PATH pdftotext -enc UTF-8';
            for page = {'perf_hist', 'log-ratio_hist'}
                file = dir(fullfile(root, 'out', '*', [page{1}, '.pdf']));
                target = fullfile(root, [page{1}, '.txt']);
                [status, ~] = system(sprintf('%s "%s" "%s"', tool, fullfile(file(1).folder, file(1).name), target));
                testCase.assumeEqual(status, 0, 'The PDF file cannot be read without pdftotext.');
                text = fileread(target, 'Encoding', 'UTF-8');
                testCase.verifySubstring(text, 'a_b', page{1});
                if isMATLABReleaseOlderThan('R2025a')
                    % The PDF export shows a letter that the fonts of the session lack as '#'. The entry is not empty.
                    testCase.verifyTrue(any(text > 255) || contains(text, '##'), page{1});
                else
                    testCase.verifySubstring(text, chinese, page{1});
                end
            end
        end
    end
    methods (Static)
        function x = search(fun, x0, factor)
            x = x0;
            for k = 1:8, x = factor * x; fun(x); end
        end
    end
end
