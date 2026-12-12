function bytes = getPhysicalMemory()
%GETPHYSICALMEMORY gives the number of bytes of physical memory of this machine, or NaN if it cannot be determined.

    bytes = NaN;
    try
        if ispc
            [~, system_view] = memory;
            bytes = double(system_view.PhysicalMemory.Total);
        elseif ismac
            [status, text] = system('sysctl -n hw.memsize');
            if status == 0
                bytes = str2double(strtrim(text));
            end
        else
            token = regexp(fileread('/proc/meminfo'), 'MemTotal:\s*(\d+)\s*kB', 'tokens', 'once');
            if ~isempty(token)
                bytes = 1024 * str2double(token{1});
            end
        end
    catch
        bytes = NaN;
    end
    if ~(isscalar(bytes) && isfinite(bytes) && bytes > 0)
        bytes = NaN;
    end
end
