classdef TestSummaryOwnership < matlab.unittest.TestCase
%TESTSUMMARYOWNERSHIP A summary.pdf that OptiProfiler did not write is left unchanged.
%   The summaries of the latest experiments are merged into summary.pdf in the folder of the
%   benchmark, which for a load with default options is the current directory. Whatever file of
%   that name was there used to be replaced.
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
        function content = readBytes(file)
            fid = fopen(file, 'r');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            content = fread(fid, Inf, '*uint8');
        end
        function writeText(file, text)
            fid = fopen(file, 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', text);
        end
    end
    methods (Test)
        function summaryOfTheUserIsLeftUnchanged(testCase)
            solvers = {@TestSummaryOwnership.stay, @TestSummaryOwnership.half}; %#ok<NASGU>
            options = struct('problem_names', {{'ROSENBR', 'BEALE'}}, 'n_jobs', 1, 'max_tol_order', 1, 'max_eval_factor', 2, ...
                'draw_hist_plots', 'none', 'silent', true, 'summarize_log_ratio_profiles', false, 'savepath', testCase.WorkDir); %#ok<NASGU>
            aggregate = fullfile(testCase.WorkDir, 'out', 'summary.pdf');
            record = fullfile(testCase.WorkDir, 'out', '.summary.pdf.optiprofiler');
            mkdir(fullfile(testCase.WorkDir, 'out'));
            TestSummaryOwnership.writeText(aggregate, 'a file of the user');
            printed = regexprep(evalc('benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifyEqual(fileread(aggregate), 'a file of the user');
            testCase.verifySubstring(printed, 'has no matching OptiProfiler record and may be a user file');
            testCase.verifySubstring(printed, 'left unchanged');
            testCase.verifyEqual(exist(record, 'file'), 0);
            % The summary of the run itself is written.
            testCase.verifyNumElements(dir(fullfile(testCase.WorkDir, 'out', '*', 'summary_*.pdf')), 1);

            % Without that file, OptiProfiler writes, records and later replaces its own aggregate.
            delete(aggregate);
            printed = evalc('benchmark(solvers, options);');
            testCase.verifyEmpty(strfind(printed, 'no matching'));
            first = TestSummaryOwnership.readBytes(aggregate);
            testCase.verifyEqual(char(first(1:4)'), '%PDF');
            testCase.verifyEqual(exist(record, 'file'), 2);
            printed = evalc('benchmark(solvers, options);');
            testCase.verifyEmpty(strfind(printed, 'no matching'));
            testCase.verifyNotEqual(TestSummaryOwnership.readBytes(aggregate), first);

            % A file of the user put in its place is again left unchanged, ...
            TestSummaryOwnership.writeText(aggregate, 'a file of the user');
            printed = regexprep(evalc('benchmark(solvers, options);'), '\s+', ' ');
            testCase.verifySubstring(printed, 'left unchanged');
            testCase.verifyEqual(fileread(aggregate), 'a file of the user');

            % ... also by a load whose benchmark folder is the current directory.
            cd(fullfile(testCase.WorkDir, 'out'));
            load_options = struct('load', 'latest', 'n_jobs', 1, 'max_tol_order', 1, 'draw_hist_plots', 'none', 'silent', true, ...
                'summarize_log_ratio_profiles', false); %#ok<NASGU>
            printed = regexprep(evalc('benchmark(load_options);'), '\s+', ' ');
            testCase.verifySubstring(printed, 'left unchanged');
            testCase.verifyEqual(fileread(aggregate), 'a file of the user');
        end
    end
end
