classdef TestSetupPersistenceIsolation < matlab.unittest.TestCase
    methods (Test)

        function testSetupAndUninstallUsePathdefOverride(testCase)
            state = isolateSetupState(testCase);
            pathdef_file = fullfile(state.root, 'pathdef.m');
            startup_file = fullfile(state.root, 'startup.m');
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF', pathdef_file);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP', startup_file);

            runSetup(state.repository_root, state.library_root);

            testCase.verifyEqual(exist(pathdef_file, 'file'), 2);
            testCase.verifyEqual(exist(startup_file, 'file'), 0);
            verifyDefaultStartupUnchanged(testCase, state);

            runUninstall(state.repository_root);
            path(state.original_path);

            for directory = {'src', fullfile('problem_libs', 's2mpj')}
                owned = fullfile(state.repository_root, 'matlab', 'optiprofiler', directory{1});
                testCase.verifyFalse(contains(fileread(pathdef_file), [owned, pathsep]));
            end
            verifyDefaultStartupUnchanged(testCase, state);
        end

        function testSetupAndUninstallUseStartupOverride(testCase)
            state = isolateSetupState(testCase);
            pathdef_file = fullfile(state.root, 'missing', 'pathdef.m');
            startup_file = fullfile(state.root, 'startup.m');
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF', pathdef_file);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP', startup_file);

            runSetup(state.repository_root, state.library_root);

            testCase.verifyEqual(exist(startup_file, 'file'), 2);
            testCase.verifySubstring( ...
                fileread(startup_file), state.repository_root);
            verifyDefaultStartupUnchanged(testCase, state);

            runUninstall(state.repository_root);
            path(state.original_path);

            testCase.verifyFalse(contains( ...
                fileread(startup_file), state.repository_root));
            verifyDefaultStartupUnchanged(testCase, state);
        end

        function testSetupTakesNoWhereItCannotAsk(testCase)
            % A session started with `matlab -batch` has no user input, and `input` raises an
            % error there: setup ended at its first question. It now takes "no" for an optional
            % library and says which option gives the other answer.
            state = isolateSetupState(testCase);
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF', fullfile(state.root, 'pathdef.m'));
            setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP', fullfile(state.root, 'startup.m'));
            % The error of a batch session, also when this test runs in a session that can ask.
            stub = fullfile(state.root, 'stub');
            mkdir(stub);
            fid = fopen(fullfile(stub, 'input.m'), 'w');
            fprintf(fid, '%s\n', 'function varargout = input(varargin) %#ok<STOUT>', ...
                '    error(''MATLAB:services:MissingRequiredCapability'', ''Support for user input is required, which is not available on this platform.'');', ...
                'end');
            fclose(fid);
            warning_state = warning('off', 'MATLAB:dispatcher:nameConflict');
            restore_warning = onCleanup(@() warning(warning_state));
            addpath(stub);

            original_directory = pwd;
            cleanup = onCleanup(@() cd(original_directory));
            cd(state.repository_root);
            output = evalc('setup(struct(''problem_library_root'', state.library_root));');
            cd(original_directory);

            testCase.verifySubstring(output, 'The SOLAR MATLAB adapter is not set up: setup cannot ask in this MATLAB session (Support for user input is required');
            testCase.verifySubstring(output, 'call setup(struct(''install_solar'', true)) or setup(struct(''install_solar'', false)).');
            if isunix() && ~ismac() && ~(exist('macup', 'file') == 2 && exist('secup', 'file') == 2)
                testCase.verifySubstring(output, 'MatCUTEst is not set up: setup cannot ask in this MATLAB session');
                testCase.verifySubstring(output, 'call setup(struct(''install_matcutest'', true)) or setup(struct(''install_matcutest'', false)).');
            end
            % The package itself is set up, and nothing was downloaded.
            testCase.verifyEqual(exist('benchmark', 'file'), 2);
            listing = dir(state.library_root);
            testCase.verifyEmpty(setdiff({listing.name}, {'.', '..'}));

            runUninstall(state.repository_root);
            path(state.original_path);
        end

    end
end


function state = isolateSetupState(testCase)
    test_dir = fileparts(mfilename('fullpath'));
    [status, attributes] = fileattrib( ...
        fullfile(test_dir, '..', '..', '..', '..'));
    assert(status, 'Cannot resolve the repository root.');
    state.repository_root = attributes.Name;
    state.root = tempname;
    mkdir(state.root);
    state.library_root = fullfile(state.root, 'libraries');
    mkdir(state.library_root);
    state.original_directory = pwd;
    state.original_path = path;
    % These cases exercise newly owned additions. Borrowed paths are covered
    % separately by TestSetupPathOwnership and must not be removed by setup.
    setup_paths = {fullfile(state.repository_root, 'matlab', 'optiprofiler', 'src'), ...
        fullfile(state.repository_root, 'matlab', 'optiprofiler', 'problem_libs', 's2mpj')};
    current_paths = strsplit(path, pathsep);
    for k = 1:numel(setup_paths)
        if ismember(setup_paths{k}, current_paths)
            rmpath(setup_paths{k});
        end
    end
    state.original_registry = getenv( ...
        'OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY');
    state.original_pathdef = getenv( ...
        'OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF');
    state.original_startup = getenv( ...
        'OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP');
    state.default_startup = getDefaultStartupFile();
    [state.default_startup_exists, state.default_startup_text] = ...
        readOptionalFile(state.default_startup);

    setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', ...
        fullfile(state.root, 'problem_libraries.mat'));
    testCase.addTeardown(@() restoreSetupState(state));
end


function runSetup(repository_root, library_root)
    original_directory = pwd;
    cleanup = onCleanup(@() cd(original_directory));
    cd(repository_root);
    options = struct( ...
        'install_matcutest', false, ...
        'install_solar', false, ...
        'problem_library_root', library_root);
    setup(options);
    clear cleanup
end


function runUninstall(repository_root)
    original_directory = pwd;
    cleanup = onCleanup(@() cd(original_directory));
    cd(repository_root);
    setup('uninstall');
    clear cleanup
end


function verifyDefaultStartupUnchanged(testCase, state)
    [exists_now, text_now] = readOptionalFile(state.default_startup);
    testCase.verifyEqual(exists_now, state.default_startup_exists);
    testCase.verifyEqual(text_now, state.default_startup_text);
end


function startup_file = getDefaultStartupFile()
    matlab_userpath = userpath;
    if isempty(matlab_userpath)
        startup_file = '';
    else
        startup_file = fullfile(matlab_userpath, 'startup.m');
    end
end


function [file_exists, text] = readOptionalFile(filename)
    file_exists = ~isempty(filename) && exist(filename, 'file') == 2;
    if file_exists
        text = fileread(filename);
    else
        text = '';
    end
end


function restoreSetupState(state)
    cd(state.original_directory);
    path(state.original_path);
    setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_REGISTRY', ...
        state.original_registry);
    setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF', ...
        state.original_pathdef);
    setenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP', ...
        state.original_startup);
    if exist(state.root, 'dir') == 7
        rmdir(state.root, 's');
    end
end
