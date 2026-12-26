function [n_processors, memory] = usableResources(root)
%USABLERESOURCES The processors and the memory in bytes that this process may use; Inf where the system does not tell.
%   A batch system or a container limits a process to a part of the machine. On Linux, the quota of
%   processors and the memory limit of the control group of the process, and of the groups above it,
%   are found in files, for all controllers in one tree (version 2) or in a tree for each controller
%   (version 1). On Windows, `memory` tells the available memory. ROOT is the folder below which
%   the files of Linux are found, for the tests. The same rules as in Python's _resources.py.

    if nargin < 1, root = ''; end
    n_processors = Inf;
    memory = Inf;
    if ispc && isempty(root)
        try
            [~, system_memory] = feval('memory');
            memory = system_memory.PhysicalMemory.Available;
        catch
        end
        return;
    end
    available = numberAfter(readText([root, '/proc/meminfo']), 'MemAvailable:');
    if ~isnan(available)
        memory = 1024 * available;
    end
    membership = strsplit(readText([root, '/proc/self/cgroup']), newline);
    for i = 1:numel(membership)
        parts = regexp(membership{i}, '^\d+:([^:]*):(.*)$', 'tokens', 'once');
        if isempty(parts), continue; end
        controllers = strsplit(parts{1}, ',');
        version_2 = isempty(parts{1});
        if version_2 || any(strcmp(controllers, 'cpu'))
            for folder = controlGroupFolders(root, parts, 'cpu')
                if version_2
                    quota = sscanf(readText([folder{1}, '/cpu.max']), '%f %f');
                else
                    quota = [sscanf(readText([folder{1}, '/cpu.cfs_quota_us']), '%f'); sscanf(readText([folder{1}, '/cpu.cfs_period_us']), '%f')];
                end
                % Without a quota, the entry is "max" (version 2) or -1 (version 1).
                if numel(quota) == 2 && all(quota > 0)
                    n_processors = min(n_processors, max(1, ceil(quota(1) / quota(2))));
                end
            end
        end
        if ~isinf(memory) && (version_2 || any(strcmp(controllers, 'memory')))
            for folder = controlGroupFolders(root, parts, 'memory')
                if version_2
                    limit = min([sscanf(readText([folder{1}, '/memory.max']), '%f'); sscanf(readText([folder{1}, '/memory.high']), '%f')]);
                    used = sscanf(readText([folder{1}, '/memory.current']), '%f');
                    cached = numberAfter(readText([folder{1}, '/memory.stat']), 'inactive_file');
                else
                    limit = sscanf(readText([folder{1}, '/memory.limit_in_bytes']), '%f');
                    used = sscanf(readText([folder{1}, '/memory.usage_in_bytes']), '%f');
                    cached = numberAfter(readText([folder{1}, '/memory.stat']), 'total_inactive_file');
                end
                if isscalar(limit) && isscalar(used)
                    % Files that the system keeps in memory can be given up.
                    if isnan(cached), cached = 0; end
                    memory = min(memory, max(0, limit - (used - cached)));
                end
            end
        end
    end
end

function folders = controlGroupFolders(root, parts, controller)
    % The folder of the group and those above it. A container sees its own group at the root.
    tree = [root, '/sys/fs/cgroup'];
    if ~isempty(parts{1})
        if isfolder([tree, '/', controller]), tree = [tree, '/', controller]; else, tree = [tree, '/', parts{1}]; end
    end
    names = strsplit(strtrim(parts{2}), '/');
    names = names(~ismember(names, {'', '..'}));
    folders = {tree};
    for k = 1:numel(names)
        folders{end + 1} = [folders{end}, '/', names{k}]; %#ok<AGROW>
    end
end

function text = readText(file)
    text = '';
    fid = fopen(file, 'r');
    if fid >= 0
        text = fread(fid, [1, Inf], '*char');
        fclose(fid);
    end
end

function value = numberAfter(text, name)
    value = NaN;
    token = regexp(text, ['(?:^|\n)', name, '\s+(\d+)'], 'tokens', 'once');
    if ~isempty(token), value = str2double(token{1}); end
end
