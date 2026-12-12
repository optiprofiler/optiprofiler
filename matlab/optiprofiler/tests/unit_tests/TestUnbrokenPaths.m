classdef TestUnbrokenPaths < matlab.unittest.TestCase
%TESTUNBROKENPATHS A path or a file name is never divided, neither by the log nor in a README table.
%   The same cases as in the Python tests of the unbroken paths.
    properties (Access = private)
        CurrentDirectory
        PrintMessage
        PathForLog
        AddToReadme
        InitReadme
        WorkDir
    end
    methods (TestMethodSetup)
        function takePrivateFunctions(testCase)
            testCase.CurrentDirectory = pwd;
            source_dir = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'src');
            addpath(source_dir);
            cd(fullfile(source_dir, 'private'));
            testCase.PrintMessage = @printOptiProfilerMessage;
            testCase.PathForLog = @pathForLog;
            testCase.AddToReadme = @addToReadme;
            testCase.InitReadme = @initReadme;
            cd(testCase.CurrentDirectory);
            testCase.WorkDir = tempname;
            mkdir(testCase.WorkDir);
        end
    end
    methods (TestMethodTeardown)
        function removeWorkDir(testCase)
            if isfolder(testCase.WorkDir), rmdir(testCase.WorkDir, 's'); end
        end
    end
    methods (Access = private)
        function lines = printed(testCase, level, message)
            print_message = testCase.PrintMessage; %#ok<NASGU>
            text = evalc('print_message(level, message)');
            lines = strsplit(strtrim(text), newline);
        end
    end
    methods (Test)
        function wordLongerThanTheLineIsNotDivided(testCase)
            long_word = ['/a/path/without/any/space/', repmat('x', 1, 150), '/file.pdf'];
            lines = testCase.printed('INFO', ['Summary PDF of the profiles is saved as: ', long_word]);
            testCase.verifyEqual(lines, {'[INFO   ] Summary PDF of the profiles is saved as:', [repmat(' ', 1, 10), long_word]});
            % Ordinary text is wrapped at its spaces as before.
            lines = testCase.printed('WARNING', strtrim(repmat('word ', 1, 40)));
            testCase.verifyNumElements(lines, 3);
            testCase.verifyTrue(all(cellfun(@numel, lines) <= 104));
        end
        function pathWithSpacesIsNotDivided(testCase)
            path = ['/home/a user/my results ', repmat('r', 1, 40), '/an experiment (1)/summary of the profiles.pdf'];
            lines = testCase.printed('INFO', ['Report of the experiment is saved as: ', testCase.PathForLog(path)]);
            testCase.verifyEqual(lines, {'[INFO   ] Report of the experiment is saved as:', [repmat(' ', 1, 10), path]});
            lines = testCase.printed('INFO', testCase.PathForLog(path));
            testCase.verifyEqual(lines, {['[INFO   ] ', path]});
            lines = testCase.printed('INFO', ['Saved in ', testCase.PathForLog('/tmp/a b'), '.']);
            testCase.verifyEqual(lines, {'[INFO   ] Saved in /tmp/a b.'});
        end
        function longNameStandsWholeInReadmeTable(testCase)
            readme = fullfile(testCase.WorkDir, 'README.txt');
            init_readme = testCase.InitReadme;
            init_readme(readme);
            long_name = 'summary_solver1_solver2_u_1_2_plain_20261212_021856.pdf';
            add_to_readme = testCase.AddToReadme;
            add_to_readme(readme, 'short.pdf', 'File, a short name.');
            add_to_readme(readme, long_name, 'File, the summary of all the profiles.');
            add_to_readme(readme, repmat('x', 1, 33), 'Folder, a name that fills its column.');
            rows = splitlines(strtrim(fileread(readme)));
            testCase.assertNumElements(rows, 8);
            testCase.verifyEqual(rows{5}, sprintf('%-33s  %-8s  %s', 'short.pdf', 'File', 'A short name.'));
            % The name is on a line of its own; its type and description follow below it.
            testCase.verifyEqual(rows{6}, long_name);
            testCase.verifyEqual(rows{7}, sprintf('%-33s  %-8s  %s', '', 'File', 'The summary of all the profiles.'));
            testCase.verifyEqual(rows{8}, sprintf('%-33s  %-8s  %s', repmat('x', 1, 33), 'Folder', 'A name that fills its column.'));
        end
    end
end
