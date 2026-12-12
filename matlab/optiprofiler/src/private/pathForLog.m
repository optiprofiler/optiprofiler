function text = pathForLog(path)
%PATHFORLOG gives the text of a path for a log message: a text that the log does not divide.
%   A log message is wrapped at its spaces. The spaces of the path are replaced by a character of
%   the private use area, which printOptiProfilerMessage turns back into spaces after it has
%   wrapped the message, so that a path copied from the screen or from the log file is the path.

    text = strrep(char(path), ' ', char(57344));
end
