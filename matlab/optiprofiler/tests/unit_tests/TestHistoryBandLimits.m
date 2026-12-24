classdef TestHistoryBandLimits < matlab.unittest.TestCase
%TESTHISTORYBANDLIMITS The logarithmic axis of a history plot is set by the curves, not by the lowest edge of an error band.
%   Mirrors Python's test_history_band_limits.py.
    properties
        Draw
        ComputeShift
        SavedPath
    end
    properties (TestParameter)
        errorbar_type = {'meanstd', 'minmax'}
        is_cum = {false, true}
    end
    methods (TestMethodSetup)
        function obtainPrivateHelpers(testCase)
            testCase.SavedPath = path;
            source = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source);
            old = pwd;
            restore = onCleanup(@() cd(old));
            cd(fullfile(source, 'private'));
            testCase.Draw = @drawFunMaxcvMeritHist;
            testCase.ComputeShift = @computeHistoryYShift;
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            path(testCase.SavedPath);
        end
    end
    methods
        function [limits, curves] = drawn(testCase, history, errorbar_type, is_cum)
            options = struct('errorbar_type', errorbar_type, 'hist_aggregation', 'min', 'line_colors', [0, 0.4, 0.7; 0.9, 0.4, 0], ...
                'line_styles', {{'-', '--'}}, 'line_widths', [1, 1], 'xlabel_data_profile', 'Evaluations / (n+1)');
            fig = figure('Visible', 'off');
            cleanup = onCleanup(@() close(fig));
            ax = axes(fig);
            n_eval = repmat(size(history, 3), size(history, 1), size(history, 2));
            testCase.Draw(ax, history, {'A', 'B'}, is_cum, 2, testCase.ComputeShift(history, options), n_eval, options);
            limits = ax.YLim;
            lines = findobj(ax, 'Type', 'Line');
            curves = [lines.YData];
        end
    end
    methods (Test)
        function theAxisFollowsTheCurves(testCase, errorbar_type, is_cum)
            % Two solvers, three runs that differ much: the band goes down to zero (and, with meanstd, below).
            decay = reshape(10 .^ linspace(2, 0, 50), 1, 1, []);
            history = repmat([0 * decay, decay, 2.5 * decay], 2, 1, 1);
            [limits, curves] = testCase.drawn(history, errorbar_type, is_cum);
            testCase.verifyLessThanOrEqual(limits(1), min(curves));
            testCase.verifyGreaterThanOrEqual(limits(2), max(curves));
            testCase.verifyGreaterThan(limits(1), 1e-3);
        end
        function theAxisOfASingleRunIsUnchanged(testCase)
            history = cat(1, reshape([5, 2, -3], 1, 1, []), reshape([4, 1, 0.5], 1, 1, []));
            [limits, curves] = testCase.drawn(history, 'minmax', false);
            testCase.verifyLessThan(min(curves), 1e-14);
            testCase.verifyLessThanOrEqual(limits(1), min(curves));
        end
    end
end
