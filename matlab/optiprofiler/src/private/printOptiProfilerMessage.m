function printOptiProfilerMessage(level, message)
%PRINTOPTIPROFILERMESSAGE prints a wrapped OptiProfiler log message.

    lines = formatOptiProfilerMessage(level, message);
    for i_line = 1:numel(lines)
        % The spaces of a path were kept together while the message was wrapped (see pathForLog).
        fprintf('%s\n', strrep(lines{i_line}, char(57344), ' '));
    end
end

function lines = formatOptiProfilerMessage(level, message)
%FORMATOPTIPROFILERMESSAGE formats a wrapped OptiProfiler log message.

    width = 104;
    prefix = sprintf('[%-7s] ', upper(char(level)));
    message = strtrim(regexprep(char(message), '[\f\n\r\t\v]+', ' '));
    if isempty(message)
        lines = {};
        return;
    end

    body_width = max(20, width - numel(prefix));
    body_lines = wrapTextForLog(message, body_width);
    continuation_prefix = repmat(' ', 1, numel(prefix));
    lines = cell(size(body_lines));
    lines{1} = [prefix, body_lines{1}];
    for i_line = 2:numel(body_lines)
        lines{i_line} = [continuation_prefix, body_lines{i_line}];
    end
end

function lines = wrapTextForLog(message, width)
    lines = {};
    remaining = message;
    while numel(remaining) > width
        chunk = remaining(1:width);
        break_idx = find(isspace(chunk), 1, 'last');
        if isempty(break_idx) || break_idx < 1
            % A word that is longer than the line (a path, a file name, a URL) is not broken: it
            % takes a line of its own, which is then longer than the others.
            break_idx = find(isspace(remaining), 1, 'first');
            if isempty(break_idx)
                break;
            end
        end
        lines{end + 1} = strtrim(remaining(1:break_idx)); %#ok<AGROW>
        remaining = strtrim(remaining(break_idx + 1:end));
    end
    lines{end + 1} = remaining;
end
