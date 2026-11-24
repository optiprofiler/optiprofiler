classdef TestSilentMessages < matlab.unittest.TestCase
%TESTSILENTMESSAGES With silent true no progress information is printed.
%   A silent run announced that it would print nothing, a silent run with score_only also that no
%   history plot would be drawn, and a silent load printed the description of the loaded experiment.
    properties
        OldCwd
        OldPath
        WorkDir
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'));
            cd(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            if exist(testCase.WorkDir, 'dir') == 7, rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Static)
        function x = stay(fun, x0, varargin)
            fun(x0);
            x = x0;
        end
        function x = half(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
    end
    methods (Access = private)
        function printed = outputOf(testCase, silent)
            % What a run, a run with score_only and two loads print.
            solvers = {@TestSilentMessages.stay, @TestSilentMessages.half};
            folder = fullfile(testCase.WorkDir, sprintf('silent%d', silent));
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'silent', silent, 'savepath', folder, 'benchmark_id', 'saved');
            printed = TestSilentMessages.printedBy(solvers, options);
            options.score_only = true;
            printed = [printed, TestSilentMessages.printedBy(solvers, options)];
            cd(folder);
            options = struct('load', 'latest', 'benchmark_id', 'saved', 'n_jobs', 1, 'max_tol_order', 1, 'silent', silent, ...
                'score_only', true, 'savepath', fullfile(folder, 'loaded'));
            printed = [printed, TestSilentMessages.printedBy({}, options)];
            options = struct('load', 'latest', 'benchmark_id', 'saved', 'n_jobs', 1, 'max_tol_order', 1, 'silent', silent, ...
                'savepath', fullfile(folder, 'loaded'));
            printed = [printed, TestSilentMessages.printedBy({}, options)];
            cd(testCase.WorkDir);
        end
    end
    methods (Static)
        function printed = printedBy(solvers, options)
            % What benchmark prints, called with the options alone for a load.
            inputs = {options};
            if ~isempty(solvers)
                inputs = {solvers, options}; %#ok<NASGU>
            end
            printed = evalc('benchmark(inputs{:});');
        end
    end
    methods (Test)
        function silentRunsPrintNothing(testCase)
            testCase.verifyEmpty(strtrim(testCase.outputOf(true)));
        end
        function theNotesArePrintedOtherwise(testCase)
            printed = regexprep(testCase.outputOf(false), '\s+', ' ');
            notes = {'Loading data from the directory', 'Loaded experiment successfully.', ...
                'Since the option "score_only" is true, we will not draw', 'Since the option "load" is provided'};
            for i = 1:numel(notes)
                testCase.verifySubstring(printed, notes{i});
            end
            % A run that is not silent has nothing to say about the option silent.
            testCase.verifyEmpty(strfind(printed, 'Since the option "silent" is true'));
        end
    end
end
