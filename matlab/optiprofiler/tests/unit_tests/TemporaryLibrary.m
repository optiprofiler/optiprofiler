classdef TemporaryLibrary < handle
%TEMPORARYLIBRARY A problem library for a test. It lies below problem_libs, where this version looks for
%   libraries, and is removed together with the object.
%
%   LIBRARY = TemporaryLibrary(NAMES, CODE) offers the problems NAMES, a cell array. CODE is the
%   body of the loader: it defines `problem` from `name`.
    properties (SetAccess = private)
        Name
        Folder
    end
    methods
        function obj = TemporaryLibrary(names, code)
            [~, unique_part] = fileparts(tempname);
            obj.Name = ['temporary_', regexprep(unique_part, '\W', '_')];
            obj.Folder = fullfile(fileparts(mfilename('fullpath')), '..', '..', 'problem_libs', obj.Name);
            mkdir(obj.Folder);
            quoted = cellfun(@(name) sprintf('char([%s])', num2str(double(name))), names, 'UniformOutput', false);
            obj.write('select', sprintf('function names = %s_select(options) %%#ok<INUSD>\n    names = {%s};\nend\n', obj.Name, strjoin(quoted, ', ')));
            obj.write('load', sprintf('function problem = %s_load(name)\n    %s\nend\n', obj.Name, code));
        end
        function delete(obj)
            rmpath_state = warning('off', 'MATLAB:rmpath:DirNotFound');
            restore = onCleanup(@() warning(rmpath_state));
            rmpath(obj.Folder);
            if isfolder(obj.Folder), rmdir(obj.Folder, 's'); end
        end
    end
    methods (Access = private)
        function write(obj, kind, code)
            fid = fopen(fullfile(obj.Folder, [obj.Name, '_', kind, '.m']), 'w');
            assert(fid >= 0);
            cleanup = onCleanup(@() fclose(fid));
            fprintf(fid, '%s', code);
        end
    end
end
