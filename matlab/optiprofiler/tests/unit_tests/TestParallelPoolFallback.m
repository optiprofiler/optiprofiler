classdef TestParallelPoolFallback < matlab.unittest.TestCase
%TESTPARALLELPOOLFALLBACK A Parallel Computing Toolbox without a licence does not stop a benchmark.
    properties
        OldCwd
        OldPath
        Library
        Options
    end
    methods (TestMethodSetup)
        function setupState(testCase)
            testCase.OldCwd = pwd;
            testCase.OldPath = path;
            addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src'), fileparts(mfilename('fullpath')));
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            cd(fixture.Folder);
            testCase.Library = TemporaryLibrary({'A', 'B'}, 'problem = Problem(struct(''fun'', @(x) sum(x.^2), ''x0'', 2 + strcmp(name, ''B''), ''name'', name));');
            testCase.Options = struct('plibs', {{testCase.Library.Name}}, 'ptype', 'u', 'mindim', 1, 'maxdim', 1, ...
                'max_tol_order', 1, 'score_only', true, 'solver_verbose', 0);
            % The toolbox is installed, but its licence cannot be checked out: every function that
            % asks for the pool or the cluster raises the error that MATLAB raises then.
            stubs = fullfile(fixture.Folder, 'licence_stubs');
            mkdir(stubs);
            for name = {'gcp', 'parcluster', 'parpool'}
                fid = fopen(fullfile(stubs, [name{1}, '.m']), 'w');
                fprintf(fid, ['function varargout = %s(varargin)\n    error(''parallel:cluster:LicenseUnavailable'', ' ...
                    '''Unable to check out a license for the Parallel Computing Toolbox: no licence seat.'');\nend\n'], name{1});
                fclose(fid);
            end
            addpath(stubs);
        end
    end
    methods (TestMethodTeardown)
        function restoreState(testCase)
            cd(testCase.OldCwd);
            path(testCase.OldPath);
            delete(testCase.Library);
        end
    end
    methods (Static)
        function x = halve(fun, x0, varargin)
            fun(x0);
            x = x0 / 2;
            fun(x);
        end
    end
    methods (Access = private)
        function text = printed(testCase, varargin)
            options = testCase.Options;
            for k = 1:2:numel(varargin), options.(varargin{k}) = varargin{k + 1}; end
            [text, scores] = evalc('benchmark({@TestParallelPoolFallback.halve, @TestParallelPoolFallback.halve}, options)');
            testCase.verifyNumElements(scores, 2);
        end
    end
    methods (Test)
        function theDefaultRunIsSequential(testCase)
            % Without `n_jobs`, the default asks the toolbox for the number of workers.
            text = testCase.printed();
            testCase.verifySubstring(text, 'The Parallel Computing Toolbox cannot be used');
            testCase.verifySubstring(text, 'no licence seat');
            testCase.verifyEmpty(strtrim(testCase.printed('silent', true)));
        end
        function nJobsOfOneAsksNothingOfTheToolbox(testCase)
            testCase.verifyEmpty(strfind(testCase.printed('n_jobs', 1), 'Parallel Computing Toolbox'));
        end
        function aRequestedPoolThatCannotStartLeavesTheRunSequential(testCase)
            testCase.verifySubstring(testCase.printed('n_jobs', 2), 'The Parallel Computing Toolbox cannot be used');
        end
    end
end
