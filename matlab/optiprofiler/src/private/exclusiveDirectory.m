function created = exclusiveDirectory(directory)
%EXCLUSIVEDIRECTORY Acquire a directory exactly once; never claim an old one.
    if ~startsWith(directory, filesep) && isempty(regexp(directory, '^[A-Za-z]:', 'once'))
        % Java and the shell do not follow the current folder of MATLAB.
        directory = fullfile(pwd, directory);
    end
    if usejava('jvm')
        object = java.io.File(directory);
        created = object.mkdir();
        exists = object.exists();
        message = 'Java File.mkdir failed.';
    elseif isunix
        % POSIX mkdir is the ownership operation; MATLAB mkdir reports success
        % for an existing directory and therefore cannot reserve output safely.
        [status, message] = system(['/bin/mkdir ', quotePosix(directory), ' 2>&1']);
        created = status == 0;
        exists = isfolder(directory) || isfile(directory);
    else
        % Windows without Java: the identifier tells whether the folder was there already.
        [exists, message, identifier] = mkdir(directory);
        created = exists && ~strcmp(identifier, 'MATLAB:MKDIR:DirectoryExists');
    end
    if ~created && ~exists
        error('OptiProfiler:OutputDirectory', 'Cannot create directory ''%s'': %s', directory, strtrim(message));
    end
end
