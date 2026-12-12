function setup(varargin)
%SETUP sets the package up for MATLAB.
%
%   This file is based on
%       https://github.com/libprima/prima/blob/main/setup.m
%   which is written by Zaikun Zhang.
%
%   This script can be called in the following ways.
%
%   setup  % Add the paths needed to use the package
%   Setup borrows existing paths and records only its own additions.
%   Uninstall without an ownership record preserves legacy paths; it never
%   guesses ownership from directory prefixes or startup-file comments.
%   An interrupted cross-file update may leave an unowned startup entry;
%   setup diagnoses and preserves that entry rather than claiming it.
%   setup(struct('install_matcutest', true))  % Set up MatCUTEst without prompting
%   setup(struct('install_solar', true))  % Download and set up the optional SOLAR MATLAB adapter
%   setup(struct('problem_library_root', '/path/to/libraries'))  % Relocate optional libraries
%   setup uninstall  % Remove setup-managed paths; preserve registrations and data
%
%   A git checkout of a problem library is brought to the commit locked in
%   matlab_problem_libraries.lock. If that commit cannot be reached the library
%   is not used as the locked one. An optional library that fails in any way is
%   reported at the end, left out of the paths and not registered, also if an
%   earlier setup had registered it; the core and S2MPJ paths are configured
%   whatever happens to it. For S2MPJ, whose paths are configured in any case,
%   setup ends with an error after the rest is done. A checkout with local
%   changes, or a directory that is not a git repository, is your own tree:
%   setup leaves it as it is.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
%   REMARKS:
%
%   S2MPJ is bundled with OptiProfiler. Optional problem libraries are stored
%   outside the OptiProfiler source tree under the MATLAB preferences directory
%   by default. Use the `problem_library_root` option to choose another writable
%   location. Use `unregisterProblemLibrary` to detach one optional or custom
%   library without deleting its source, runtime, cache, or compiled artifacts.
%
%   ***********************************************************************
%   Authors:
%           Cunxin HUANG (cun-xin.huang@connect.polyu.hk)
%           Tom M. RAGONNEAU (t.ragonneau@gmail.com)
%           Zaikun ZHANG (zhangzaikun@mail.sysu.edu.cn)
%           Department of Mathematics,
%           Sun Yat-sen University
%   ***********************************************************************

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Attribute: public (can be called directly by users)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    % setup starts
    
    % Name of the package. It will be used as a stamp to be included in the path_string. Needed only
    % if `savepath` fails.
    package_name = 'optiprofiler';
    
    % Check the version of MATLAB.
    if verLessThan('matlab', '9.11')   % MATLAB R2021b = MATLAB 9.11
        fprintf('\nSorry, this package does not support MATLAB R2021a or earlier releases.\n\n');
        return
    end
    
    % The full path to the repository root.
    setup_dir = fileparts(mfilename('fullpath')); % The directory containing this setup script

    % Parse the input before constructing optional-library paths because the
    % caller may relocate them with `problem_library_root`.
    [action, options, wrong_input] = parse_input(varargin);
    if wrong_input
        error('setup: The input is invalid.');
    end
    if strcmp(action, 'uninstall')
        uninstall_optiprofiler(package_name);
        return
    end
    
    % Define the new directory structure
    mat_dir = fullfile(setup_dir, 'matlab'); % Matlab directory
    optiprofiler_dir = fullfile(mat_dir, 'optiprofiler'); % Directory containing the package
    src_dir = fullfile(optiprofiler_dir, 'src'); % Directory containing the source code of the package
    bundled_plib_dir = fullfile(optiprofiler_dir, 'problem_libs'); % Bundled problem libraries
    s2mpj_dir = fullfile(bundled_plib_dir, 's2mpj'); % Directory containing S2MPJ
    problem_library_lock = read_matlab_problem_library_lock(setup_dir);
    s2mpj_spec = get_locked_problem_library(problem_library_lock, 's2mpj');
    matcutest_spec = get_locked_problem_library(problem_library_lock, 'matcutest');
    solar_spec = get_locked_problem_library(problem_library_lock, 'solar');
    optional_plib_dir = get_optional_problem_library_root(options);
    matcutest_dir = fullfile(optional_plib_dir, char(matcutest_spec.install_directory));
    solar_dir = fullfile(optional_plib_dir, char(solar_spec.install_directory));
    matcutest_runtime_root = fullfile(optional_plib_dir, 'runtime');
    s2mpj_repo_url = locked_repository_url(s2mpj_spec);
    matcutest_repo_url = locked_repository_url(matcutest_spec);
    solar_repo_url = locked_repository_url(solar_spec);
    s2mpj_commit = char(s2mpj_spec.commit);
    matcutest_commit = char(matcutest_spec.commit);
    solar_commit = char(solar_spec.commit);
    
    % Install the package if requested.
    if strcmp(action, 'install')
        
        % =================================================================
        % 1. S2MPJ Setup
        % =================================================================
        fprintf('\n--- Setting up S2MPJ ---\n\n');
        
        % Define destination (MATLAB) path for S2MPJ
        s2mpj_dest_matlab = s2mpj_dir;

        % Check if S2MPJ directory exists and is not empty
        if exist(s2mpj_dest_matlab, 'dir') && length(dir(s2mpj_dest_matlab)) > 2
            fprintf('S2MPJ detected at %s. No further action required.\n', s2mpj_dest_matlab);
        else
            fprintf('S2MPJ not found. Cloning the repository...\n');
            
            % Clone S2MPJ from the OptiProfiler GitHub organization to s2mpj_dest_matlab
            clone_args = sprintf('clone "%s" "%s"', s2mpj_repo_url, s2mpj_dest_matlab);
            fprintf('Executing: git %s\n', clone_args);
            
            status = run_git(clone_args, '-echo');
            if status == 0
                fprintf('S2MPJ cloned successfully.\n');
            else
                fprintf('ERROR: Failed to clone S2MPJ repository.\n');
                fprintf('Please manually clone or download "s2mpj_matlab" from:\n');
                fprintf('  https://github.com/%s\n', char(s2mpj_spec.repository));
                fprintf('Then rename the folder from "s2mpj_matlab" to "s2mpj" and place it at:\n');
                fprintf('  %s\n', bundled_plib_dir);
                return; % Stop setup if cloning fails
            end
        end
        % The core and S2MPJ paths are always configured; an S2MPJ checkout
        % that cannot reach its pin is an error once setup has done the rest.
        s2mpj_failure = [];
        try
            checkout_git_repository_commit_if_clean( ...
                s2mpj_dir, s2mpj_repo_url, s2mpj_commit, 'S2MPJ');
        catch failure
            s2mpj_failure = failure;
            fprintf('WARNING: %s: %s\n', failure.identifier, failure.message);
        end
        
        
        % =================================================================
        % 2. MatCUTEst Setup (Linux only)
        % =================================================================
        fprintf('\n--- Setting up MatCUTEst ---\n\n');
        
        % The locked S2MPJ loader uses these exact runtime directories.
        % Record them before evaluation, preserving any existing paths.
        s2mpj_paths = {s2mpj_dir, fullfile(s2mpj_dir, 'src'), ...
            fullfile(s2mpj_dir, 'src', 'matlab_problems')};
        s2mpj_paths = s2mpj_paths(cellfun(@isfolder, s2mpj_paths));
        paths_to_add = [{src_dir}, s2mpj_paths];
        path_owners = repmat({setup_dir}, size(paths_to_add));
        register_matcutest = false;
        register_solar = false;
        % An optional library that fails is reported at the end and left out of
        % the paths and the registry. The core and S2MPJ do not depend on it.
        failed_libraries = cell(0, 4);
        if isunix() && ~ismac()
            % Local variable to track if we should proceed with MatCUTEst actions
            proceed_with_matcutest = false;
            skip_clone_msg = false;

            % 1. Check if MatCUTEst is already installed on the system (global/path):
            % the adapter calls macup and secup. help cannot tell, because for an
            % absent name it may return the help of a similarly spelled function.
            is_matcutest_installed = exist('macup', 'file') == 2 && exist('secup', 'file') == 2;

            % 2. Check if the local MatCUTEst directory is populated
            is_matcutest_dir_populated = exist(matcutest_dir, 'dir') && length(dir(matcutest_dir)) > 2;

            % 3. Determine if we skip asking because we are already good to go
            % (Installed AND Populated -> Good)
            if isfield(options, 'install_matcutest') && ~options.install_matcutest
                fprintf('MatCUTEst setup disabled by setup options.\n');
            elseif is_matcutest_installed && is_matcutest_dir_populated
                fprintf('MatCUTEst is installed and local repository detected. Skipping setup query.\n');
                proceed_with_matcutest = true;
                skip_clone_msg = true; 
            else
                % Ask user if they want to download/setup MatCUTEst (includes OptiProfiler plugins)
                if isfield(options, 'install_matcutest')
                    if options.install_matcutest
                        user_response = 'y';
                    else
                        user_response = 'n';
                    end
                else
                    user_response = ask_user('Do you want to download and install/setup MatCUTEst? (y/n): ', 'MatCUTEst', 'install_matcutest');
                end
                if strcmpi(strtrim(user_response), 'y')
                    proceed_with_matcutest = true;
                end
            end
            
            if proceed_with_matcutest
                try
                    % 4. Clone MatCUTEst repository if needed
                    if exist(matcutest_dir, 'dir') && length(dir(matcutest_dir)) > 2
                        if ~skip_clone_msg
                             fprintf('MatCUTEst directory at %s seems populated. Skipping clone.\n', matcutest_dir);
                        end
                    else
                        fprintf('Cloning MatCUTEst repository (optiprofiler fork)...\n');
                        clone_optional_problem_library(matcutest_repo_url, matcutest_dir, optional_plib_dir, 'MatCUTEst');
                        fprintf('MatCUTEst cloned successfully.\n');
                    end
                    pin_optional_problem_library(matcutest_dir, matcutest_repo_url, matcutest_commit, 'MatCUTEst');

                    % 5. Use only the managed adapter entry point, never native setup.
                    matcutest_paths = {matcutest_dir};
                    runtime_parent = matcutest_runtime_root;
                    expected_tools = fullfile(runtime_parent, 'matcutest', 'mtools', 'src');
                    user_runtime = is_matcutest_installed && ...
                        ~strcmp(fileparts(which('macup')), expected_tools);
                    if user_runtime
                        fprintf('Using the existing user-managed MatCUTEst runtime; no paths are claimed.\n');
                    else
                        [~, prepare_runtime] = setup_helpers();
                        receipt = prepare_runtime(matcutest_dir, runtime_parent);
                        matcutest_paths = [matcutest_paths, receipt.runtime_paths];
                        fprintf('MatCUTEst managed runtime prepared at %s.\n', receipt.runtime_root);
                    end

                    % 6. Add the MatCUTEst directories to the path list
                    paths_to_add = [paths_to_add, matcutest_paths];
                    path_owners = [path_owners, repmat({matcutest_dir}, size(matcutest_paths))];
                    register_matcutest = true;
                catch failure
                    failed_libraries(end + 1, :) = {'MatCUTEst', failure.message, 'matcutest', matcutest_dir};
                    fprintf('WARNING: MatCUTEst is not set up.\n');
                    if strcmp(failure.identifier, 'setup:ProblemLibraryClone')
                        fprintf('You can manually clone or download "matcutest" from:\n');
                        fprintf('  https://github.com/%s\n', char(matcutest_spec.repository));
                        fprintf('Then place it at the following location and run setup again:\n');
                        fprintf('  %s\n', matcutest_dir);
                    end
                end
            else
                fprintf('Skipping MatCUTEst setup.\n');
            end
        else
            fprintf('Not a Linux system. MatCUTEst is not supported and will be skipped.\n');
        end


        % =================================================================
        % 3. SOLAR MATLAB adapter setup (optional)
        % =================================================================
        fprintf('\n--- Setting up SOLAR MATLAB adapter ---\n\n');

        is_solar_dir_populated = is_populated_directory(solar_dir);
        proceed_with_solar = false;
        if is_solar_dir_populated
            if isfield(options, 'install_solar') && ~options.install_solar
                fprintf('SOLAR MATLAB adapter detected at %s but disabled by setup options.\n', solar_dir);
            else
                fprintf('SOLAR MATLAB adapter detected at %s. Skipping setup query.\n', solar_dir);
                proceed_with_solar = true;
            end
        else
            if isfield(options, 'install_solar')
                if options.install_solar
                    user_response = 'y';
                else
                    user_response = 'n';
                end
            else
                user_response = ask_user('Do you want to download/setup the SOLAR MATLAB adapter? (y/n): ', 'The SOLAR MATLAB adapter', 'install_solar');
            end
            if strcmpi(strtrim(user_response), 'y')
                proceed_with_solar = true;
            end
        end

        if proceed_with_solar
            try
                if ~is_solar_dir_populated
                    fprintf('Cloning SOLAR MATLAB adapter (optiprofiler fork)...\n');
                    clone_optional_problem_library(solar_repo_url, solar_dir, optional_plib_dir, 'SOLAR MATLAB adapter');
                    fprintf('SOLAR MATLAB adapter cloned successfully.\n');
                end
                pin_optional_problem_library(solar_dir, solar_repo_url, solar_commit, 'SOLAR MATLAB adapter');
                paths_to_add{end+1} = solar_dir;
                path_owners{end+1} = solar_dir;
                register_solar = true;
                fprintf('SOLAR MATLAB adapter will be added to the MATLAB path.\n');
                fprintf('The adapter vendors a slim SOLAR runtime; see its README, license files, and runtime manifest for details.\n');
            catch failure
                failed_libraries(end + 1, :) = {'SOLAR MATLAB adapter', failure.message, 'solar', solar_dir};
                fprintf('WARNING: The SOLAR MATLAB adapter is not set up.\n');
                if strcmp(failure.identifier, 'setup:ProblemLibraryClone')
                    fprintf('You can manually clone or download "solar_matlab" from:\n');
                    fprintf('  https://github.com/%s\n', char(solar_spec.repository));
                    fprintf('Then rename the folder from "solar_matlab" to "solar" and place it at:\n');
                    fprintf('  %s\n', optional_plib_dir);
                end
            end
        else
            fprintf('Skipping SOLAR MATLAB adapter setup.\n');
        end


        % =================================================================
        % 4. Path Configuration & Persistence
        % =================================================================
        fprintf('\n--- Finalizing Setup ---\n');
        
        paths_saved = add_save_path(paths_to_add, path_owners);

        % Persist explicit optional-library registrations after the source
        % directory is available on the MATLAB path. Bundled S2MPJ is
        % resolved directly from its locked gitlink.
        if register_matcutest
            failed_libraries = register_optional_problem_library( ...
                matcutest_spec, matcutest_dir, 'MatCUTEst', failed_libraries);
        end
        if register_solar
            failed_libraries = register_optional_problem_library( ...
                solar_spec, solar_dir, 'SOLAR MATLAB adapter', failed_libraries);
        end

        % A library that failed leaves nothing behind that claims it is usable,
        % including what an earlier setup registered for this directory.
        for i = 1:size(failed_libraries, 1)
            failed_libraries{i, 2} = withdraw_optional_problem_library(failed_libraries{i, 2:4});
        end
        paths_to_add = paths_to_add(~ismember(path_owners, failed_libraries(:, 4)));

        if all(paths_saved) && isempty(s2mpj_failure)
            fprintf('\nThe package is ready to use.\n');
            fprintf('\nYou may now try ''help optiprofiler'' for information on the usage of the package.\n');
            fprintf('\nYou may also run ''testOptiProfiler'' to test the package.\n');
            fprintf('\nA few examples showing how to use the package are provided in the directory:\n\n');
            ex_dir = fullfile(mat_dir, 'examples');
            fprintf('    %s\n\n', ex_dir);
        elseif ~all(paths_saved)
            fprintf('\nPaths are available in this MATLAB session, but setup could not persist all required paths.\n');
            fprintf('\n***** To use the package in other MATLAB sessions, append the following lines to your startup script. *****\n');
            fprintf('\n  (see https://www.mathworks.com/help/matlab/ref/startup.html for information):\n');
            for i = 1:length(paths_to_add)
                fprintf('    addpath(''%s'');\n', paths_to_add{i});
            end
        end

        fprintf('\n');
        for i = 1:size(failed_libraries, 1)
            warning('setup:OptionalProblemLibraryFailed', ...
                'The optional problem library %s is not set up: %s', failed_libraries{i, 1:2});
        end
        if ~isempty(s2mpj_failure)
            rethrow(s2mpj_failure);
        end
        return

    end
    
    % setup ends
    return

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function lock = read_matlab_problem_library_lock(setup_dir)
    %READ_MATLAB_PROBLEM_LIBRARY_LOCK reads the setup integration manifest.

    lock_path = fullfile(setup_dir, 'matlab_problem_libraries.lock');
    if exist(lock_path, 'file') ~= 2
        error('setup:ProblemLibraryLockNotFound', ...
            'Cannot find the MATLAB problem-library lock at %s.', lock_path);
    end
    try
        lock = jsondecode(fileread(lock_path));
    catch ME
        error('setup:ProblemLibraryLockInvalid', ...
            'Cannot read the MATLAB problem-library lock: %s', ME.message);
    end
    if ~isstruct(lock) || ~isfield(lock, 'problem_library_api_version') || ...
            lock.problem_library_api_version ~= 1 || ~isfield(lock, 'libraries')
        error('setup:ProblemLibraryLockInvalid', ...
            'The MATLAB problem-library lock must use API version 1.');
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function entry = get_locked_problem_library(lock, name)
    %GET_LOCKED_PROBLEM_LIBRARY returns one named lock entry.

    entries = lock.libraries;
    entry = [];
    for i_entry = 1:numel(entries)
        if iscell(entries)
            candidate = entries{i_entry};
        else
            candidate = entries(i_entry);
        end
        if strcmp(char(candidate.name), name)
            entry = candidate;
            break
        end
    end
    if isempty(entry)
        error('setup:ProblemLibraryLockInvalid', ...
            'The MATLAB problem-library lock has no entry for %s.', name);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function repo_url = locked_repository_url(entry)
    %LOCKED_REPOSITORY_URL returns the HTTPS clone URL for one lock entry.

    repo_url = sprintf('https://github.com/%s.git', char(entry.repository));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function register_locked_problem_library(entry, root)
    %REGISTER_LOCKED_PROBLEM_LIBRARY persists one optional setup result.

    collect_info_function = entry.collect_info_function;
    if isempty(collect_info_function)
        collect_info_function = '';
    else
        collect_info_function = char(collect_info_function);
    end
    registration = struct( ...
        'name', char(entry.name), ...
        'api_version', double(entry.api_version), ...
        'role', char(entry.role), ...
        'root', root, ...
        'select_function', char(entry.select_function), ...
        'load_function', char(entry.load_function), ...
        'collect_info_function', collect_info_function, ...
        'check_available_function', '', ...
        'platforms', {cellstr(entry.platforms)});
    registerProblemLibrary(registration);
    fprintf('Registered problem library "%s" at %s.\n', ...
        registration.name, registration.root);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function failed_libraries = register_optional_problem_library(entry, root, description, failed_libraries)
    %REGISTER_OPTIONAL_PROBLEM_LIBRARY reports a registration that fails instead of raising.

    try
        register_locked_problem_library(entry, root);
    catch failure
        failed_libraries(end + 1, :) = {description, failure.message, char(entry.name), root};
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function message = withdraw_optional_problem_library(message, name, root)
    %WITHDRAW_OPTIONAL_PROBLEM_LIBRARY removes a failed library at ROOT from the registry and the paths.
    %   A registration of the same name at another root is not this library
    %   and stays. MESSAGE is extended if the removal fails.

    try
        [manage_paths, ~, read_registry, registry_file, resolve] = setup_helpers();
        registrations = read_registry(registry_file());
        roots = {registrations.root};
        here = strcmp(roots, root) | strcmp(cellfun(resolve, roots, 'UniformOutput', false), resolve(root));
        if any(strcmp({registrations.name}, name) & here)
            unregisterProblemLibrary(name);
        else
            manage_paths('remove-owner', root);
        end
    catch failure
        message = sprintf('%s It could not be removed from the path or the registry: %s', message, failure.message);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function paths_saved = add_save_path(path_strings, owners)
    % Only explicit additions are recorded; existing caller paths are borrowed.
    [manage_paths, ~] = setup_helpers();
    context = fileparts(mfilename('fullpath'));
    paths_saved = false(numel(path_strings), 1);
    groups = unique(owners, 'stable');
    for k = 1:numel(groups)
        indices = strcmp(owners, groups{k});
        paths_saved(indices) = manage_paths('add', context, groups{k}, path_strings(indices));
    end
end

function [manage_paths, prepare_runtime, read_registry, registry_file, resolve] = setup_helpers()
    % Bind private helpers without adding a private directory to MATLAB path.
    original = pwd;
    cleanup = onCleanup(@() cd(original)); %#ok<NASGU>
    private_dir = fullfile(fileparts(mfilename('fullpath')), ...
        'matlab', 'optiprofiler', 'src', 'private');
    cd(private_dir);
    manage_paths = @setupPathOwnership;
    prepare_runtime = @prepareMatcutestRuntime;
    read_registry = @readProblemLibraryRegistry;
    registry_file = @getProblemLibraryRegistryFile;
    resolve = @resolvedDirectory;
end

function pathdef_file = get_setup_pathdef_file()
    %GET_SETUP_PATHDEF_FILE returns the path persistence target.

    pathdef_file = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_PATHDEF');
    if isempty(pathdef_file)
        pathdef_file = fullfile(matlabroot(), 'toolbox', 'local', 'pathdef.m');
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function startup_file = get_setup_startup_file()
    %GET_SETUP_STARTUP_FILE returns the startup fallback target.

    startup_file = getenv('OPTIPROFILER_MATLAB_PROBLEM_LIBRARY_STARTUP');
    if isempty(startup_file)
        matlab_userpath = userpath;
        if isempty(matlab_userpath)
            startup_file = '';
        else
            startup_file = fullfile(matlab_userpath, 'startup.m');
        end
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function verified = checkout_git_repository_commit_if_clean(repo_dir, repo_url, commit_hash, repo_name)
    %CHECKOUT_GIT_REPOSITORY_COMMIT_IF_CLEAN pins a problem library checkout.
    %   Afterwards the checkout is at the pinned commit or it is a tree of the
    %   user, left alone: a directory that is not a git repository, or one with
    %   local changes. Otherwise this is an error, because a checkout at
    %   another commit must not pass for the locked library. VERIFIED is false
    %   if git cannot tell which of these the checkout is.

    verified = true;
    git_dir = fullfile(repo_dir, '.git');
    if exist(git_dir, 'dir') ~= 7 && exist(git_dir, 'file') ~= 2
        fprintf('%s directory is not a git repository. Using it as-is.\n', repo_name);
        return
    end

    git_cmd = sprintf('-C "%s" ', repo_dir);
    [status, head_output] = run_git([git_cmd, 'rev-parse HEAD']);
    if status == 0 && strcmp(strtrim(head_output), commit_hash)
        fprintf('%s repository is already at pinned commit %s.\n', repo_name, commit_hash);
        return
    end

    [status, status_output] = run_git([git_cmd, 'status --porcelain']);
    if status ~= 0
        fprintf('WARNING: Could not inspect %s repository status. Using it as-is.\n', repo_name);
        verified = false;
        return
    end

    if ~isempty(strtrim(status_output))
        fprintf('%s repository has local changes. Skipping checkout of pinned commit %s.\n', repo_name, commit_hash);
        return
    end

    % Fetching without a refspec brings only what the default branch reaches,
    % so ask for the commit itself. A checkout that already has it stays offline.
    [status, output] = run_git([git_cmd, 'cat-file -e "', commit_hash, '^{commit}"']);
    if status ~= 0
        [status, output] = run_git([git_cmd, 'fetch "', repo_url, '" ', commit_hash]);
    end
    if status == 0
        [status, output] = run_git([git_cmd, 'checkout --detach ', commit_hash]);
    end
    if status ~= 0
        error('setup:PinnedCommitUnavailable', ...
            'Cannot check out the pinned commit %s of %s from %s. The repository at %s stays at its current commit, which is not the locked library.\n%s', ...
            commit_hash, repo_name, repo_url, repo_dir, strtrim(output));
    end

    fprintf('%s repository checked out at pinned commit %s.\n', repo_name, commit_hash);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function clone_optional_problem_library(repo_url, repo_dir, library_root, repo_name)
    %CLONE_OPTIONAL_PROBLEM_LIBRARY clones one optional library under its root.

    ensure_directory(library_root, 'optional problem-library root');
    status = run_git(sprintf('clone "%s" "%s"', repo_url, repo_dir), '-echo');
    if status ~= 0
        error('setup:ProblemLibraryClone', 'Failed to clone the %s repository from %s.', repo_name, repo_url);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [status, output] = run_git(arguments, varargin)
    %RUN_GIT runs git, retrying once without MATLAB's library path.
    %   MATLAB passes its own LD_LIBRARY_PATH to system(). A bundled library
    %   that is older than the one the system git needs makes git fail to
    %   load (for example git-remote-https on Ubuntu 26.04, whose curl
    %   library needs a newer SSH library: "symbol lookup error"). Only such a
    %   loader failure is retried, so a network failure does not clone twice.
    %   Extra arguments (for example '-echo') are passed on to system().
    [status, output] = system(['git ', arguments], varargin{:});
    loader_failure = 'symbol lookup error|error while loading shared libraries|version [`''][^`'']+[`''] not found';
    if status == 0 || ~isunix || ismac || isempty(getenv('LD_LIBRARY_PATH')) || ...
            isempty(regexp(output, loader_failure, 'once'))
        return
    end
    fprintf('git could not load with the libraries of MATLAB; retrying without LD_LIBRARY_PATH.\n');
    [status, retry_output] = system(['/usr/bin/env -u LD_LIBRARY_PATH git ', arguments], varargin{:});
    if status == 0
        output = retry_output;
    else
        output = sprintf('%s\nRetry without LD_LIBRARY_PATH: %s', strtrim(output), retry_output);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function pin_optional_problem_library(repo_dir, repo_url, commit_hash, repo_name)
    %PIN_OPTIONAL_PROBLEM_LIBRARY pins a checkout that setup is going to register.

    if ~checkout_git_repository_commit_if_clean(repo_dir, repo_url, commit_hash, repo_name)
        error('setup:PinnedCommitUnverified', ...
            'Cannot tell whether the %s repository at %s is at the pinned commit %s.', ...
            repo_name, repo_dir, commit_hash);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function user_response = ask_user(question, library, option)
    %ASK_USER asks a question of setup; where MATLAB cannot ask, the answer is no.
    %   A session started with `matlab -batch` has no user input: `input` raises
    %   "Support for user input is required, which is not available on this platform", which
    %   ended setup at its first question. Such a session gets the answer "n" and is told which
    %   option of setup gives the other answer.

    try
        user_response = input(question, 's');
    catch cause
        user_response = 'n';
        fprintf(['%s is not set up: setup cannot ask in this MATLAB session (%s)\n', ...
            'To choose without a question, call setup(struct(''%s'', true)) or setup(struct(''%s'', false)).\n'], ...
            library, strtrim(cause.message), option, option);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [action, options, wrong_input] = parse_input(argin)
    %PARSE_INPUT parses the input to the setup script.
    
    action_list = {'install', 'uninstall'};
    action = 'install';
    option_list = {'install_matcutest', 'install_solar', 'problem_library_root'};
    options = struct(); % Initialize options
    wrong_input = false;
    
    % Start the parsing to set `input_string` and `options`.
    input_string = 'install';  % Default value for `input_string`.
    if length(argin) > 2
        fprintf('\nSetup accepts at most two inputs.\n\n');
        wrong_input = true;
    elseif length(argin) == 1
        if ischarstr(argin{1})
            input_string = argin{1};
        elseif isa(argin{1}, 'struct')
            options = argin{1};
        elseif isempty(argin{1})
            options = struct();
        else
            fprintf('\nThe input to setup should be a string and/or a structure.\n\n');
            wrong_input = true;
        end
    elseif length(argin) == 2
        if (ischarstr(argin{1})) && (isa(argin{2}, 'struct') || isempty(argin{2}))
            input_string = argin{1};
            if isa(argin{2}, 'struct')
                options = argin{2};
            else
                options = struct();
            end
        elseif (ischarstr(argin{2})) && (isa(argin{1}, 'struct') || isempty(argin{1}))
            input_string = argin{2};
            if isa(argin{1}, 'struct')
                options = argin{1};
            else
                options = struct();
            end
        else
            fprintf('\nThe input to setup should be a string and/or a structure.\n\n');
            wrong_input = true;
        end
    end
    
    % Cast input_string to a character array in case it is a MATLAB string.
    input_string = lower(char(input_string));
    
    % Parse `input_string` to set `action`.
    if ismember(input_string, action_list)
        action = input_string;
    else
        fprintf('\nUnknown setup action `%s`. Valid actions are: %s.\n\n', input_string, strjoin(action_list, ', '));
        wrong_input = true;
    end

    % Validate `options` explicitly. Silently ignoring misspelled options is
    % confusing for users because setup may continue while their request has
    % no effect.
    if ~wrong_input
        [options, wrong_options] = validate_options(options, option_list, action);
        wrong_input = wrong_input || wrong_options;
    end
    
    return

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function [options, wrong_options] = validate_options(options, option_list, action)
    %VALIDATE_OPTIONS validates the option structure passed to setup.

    wrong_options = false;

    if isempty(options)
        options = struct();
        return
    end

    if ~isa(options, 'struct') || ~isscalar(options)
        fprintf('\nThe options input to setup should be a scalar structure.\n\n');
        wrong_options = true;
        return
    end

    option_fields = fieldnames(options);
    unknown_fields = setdiff(option_fields, option_list);
    if ~isempty(unknown_fields)
        fprintf('\nUnknown setup option(s): %s.\n', strjoin(unknown_fields, ', '));
        fprintf('Supported setup option(s): %s.\n\n', strjoin(option_list, ', '));
        wrong_options = true;
    end

    if isfield(options, 'install_matcutest')
        if ~(islogical(options.install_matcutest) && isscalar(options.install_matcutest))
            fprintf('\nThe setup option `install_matcutest` must be a scalar logical value: true or false.\n\n');
            wrong_options = true;
        end
    end

    if isfield(options, 'install_solar')
        if ~(islogical(options.install_solar) && isscalar(options.install_solar))
            fprintf('\nThe setup option `install_solar` must be a scalar logical value: true or false.\n\n');
            wrong_options = true;
        end
    end

    if isfield(options, 'problem_library_root')
        root = options.problem_library_root;
        if ~ischarstr(root) || ~isscalar(string(root)) || isempty(strtrim(char(root)))
            fprintf('\nThe setup option `problem_library_root` must be a nonempty char or string scalar.\n\n');
            wrong_options = true;
        end
    end

    install_only_fields = intersect(option_fields, option_list);
    if strcmp(action, 'uninstall') && ~isempty(install_only_fields)
        fprintf('\nThe setup option(s) %s only apply to `install`; they are not used with `uninstall`.\n\n', strjoin(install_only_fields, ', '));
        wrong_options = true;
    end

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function root = get_optional_problem_library_root(options)
    %GET_OPTIONAL_PROBLEM_LIBRARY_ROOT returns an absolute external cache root.

    if isfield(options, 'problem_library_root')
        root = strtrim(char(options.problem_library_root));
    else
        root = fullfile(prefdir, 'optiprofiler', 'problem_libraries');
    end
    if ~is_absolute_path(root)
        root = fullfile(pwd, root);
    end
    [~, ~, ~, ~, resolve] = setup_helpers();
    root = resolve(root);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function tf = is_absolute_path(path_string)
    %IS_ABSOLUTE_PATH checks Unix, drive-letter, and UNC absolute paths.

    if ispc
        tf = ~isempty(regexp(path_string, '^[A-Za-z]:[\\/]', 'once')) || ...
            startsWith(path_string, '\\');
    else
        tf = startsWith(path_string, filesep);
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function ensure_directory(directory, description)
    %ENSURE_DIRECTORY creates a required writable setup directory.

    if exist(directory, 'dir') ~= 7
        [status, message] = mkdir(directory);
        if ~status
            error('setup:ProblemLibraryDirectory', ...
                'Cannot create the %s at %s: %s', description, directory, message);
        end
    end
    probe = [tempname(directory), '.tmp'];
    file_id = fopen(probe, 'w');
    if file_id == -1
        error('setup:ProblemLibraryDirectory', ...
            'The %s is not writable: %s', description, directory);
    end
    fclose(file_id);
    delete(probe);
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function iscs = ischarstr(x)
    %ISCHARSTR checks whether an input is a `char` or `string`
    
    iscs = (isa(x, 'char') || isa(x, 'string'));
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function tf = is_populated_directory(directory)
    %IS_POPULATED_DIRECTORY checks whether a directory exists and is not empty.

    tf = exist(directory, 'dir') == 7 && length(dir(directory)) > 2;
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


function uninstall_optiprofiler(~)
    % Keep registry and all data; remove only setup's recorded exact paths.
    context = fileparts(mfilename('fullpath'));
    [manage_paths, ~] = setup_helpers();
    found = manage_paths('remove-context', context);
    if ~found
        fprintf('No setup ownership record exists. Existing user paths and startup bytes were preserved.\n');
    else
        fprintf('Setup-owned paths removed; borrowed paths, registrations, sources and data preserved.\n');
    end
end
