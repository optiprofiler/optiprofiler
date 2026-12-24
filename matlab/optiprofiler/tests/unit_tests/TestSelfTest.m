classdef TestSelfTest < matlab.unittest.TestCase
    % testOptiProfiler, which `setup` recommends, leaves the folder and the session of the user as they are.

    methods (Test)
        function resultsInTheDefaultFolderAreKept(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(fixture.Folder));
            mkdir(fullfile('out', 'my_experiment'));
            fid = fopen(fullfile('out', 'my_experiment', 'data.txt'), 'w');
            fprintf(fid, 'results');
            fclose(fid);
            warning_state = warning;
            restore = onCleanup(@() warning(warning_state));
            warning('off', 'TestSelfTest:switchedOff');

            printed = evalc('testOptiProfiler()');

            testCase.verifySubstring(printed, 'passed all tests');
            testCase.verifyEqual(fileread(fullfile('out', 'my_experiment', 'data.txt')), 'results');
            entries = dir('out');
            testCase.verifyEqual(setdiff({entries.name}, {'.', '..'}), {'my_experiment'});
            state = warning('query', 'TestSelfTest:switchedOff');
            testCase.verifyEqual(state.state, 'off');
        end
    end
end
