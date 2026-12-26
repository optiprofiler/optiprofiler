function file_name = historyPdfFileName(problem_name, distinct)
%HISTORYPDFFILENAME File name of the history plots of a problem.
% The same rule as Python's _safe_history_pdf_file_name. A report lists these
% files: a credential in a name must not reach it through the path.
    name = optiprofiler_internal.EvalReport.credentialFreeName(char(problem_name));
    stem = regexprep(regexprep(regexprep(strrep(name,' ','_'),'[^a-zA-Z0-9\-_]',''),'[-_]+','_'),'^[-_]+','');
    if isempty(stem) || (nargin > 1 && distinct)
        % The name is reduced to ASCII letters, digits and underscores. If nothing is left, or if
        % another problem is left with the same name, a checksum of the whole name is added.
        if isempty(stem), stem = 'problem'; end
        stem = sprintf('%s_%08x', stem, crc32(unicode2native(char(problem_name), 'UTF-8')));
    end
    file_name = [stem, '.pdf'];
end

function crc = crc32(bytes)
% The checksum CRC-32 of zlib, which Python uses.
    crc = uint32(4294967295);
    for byte = uint32(bytes)
        crc = bitxor(crc, byte);
        for k = 1:8
            odd = bitand(crc, uint32(1));
            crc = bitshift(crc, -1);
            if odd, crc = bitxor(crc, uint32(3988292384)); end
        end
    end
    crc = bitxor(crc, uint32(4294967295));
end
