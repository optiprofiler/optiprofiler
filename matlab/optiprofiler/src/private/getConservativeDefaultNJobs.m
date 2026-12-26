function [n_jobs, reason] = getConservativeDefaultNJobs(n_workers, n_processors, memory)
%GETCONSERVATIVEDEFAULTNJOBS Get a conservative default number of workers.
%   It is about half of the workers of the cluster. N_PROCESSORS and MEMORY, in bytes, are what the
%   process may use (see usableResources): a batch system or a container can give it a part of the
%   machine. Each worker takes about 1.7 GB with its helpers, so there is at most one for each
%   2 GB of available memory. REASON says what has made the number smaller, and is '' if nothing.

    if nargin < 2, n_processors = Inf; end
    if nargin < 3, memory = Inf; end
    reasons = {};
    if n_processors < n_workers
        reasons{end + 1} = sprintf('this process may use %d processors', n_processors);
        n_workers = n_processors;
    end
    if n_workers <= 1
        n_jobs = 1;
    else
        n_jobs = max(2, floor(n_workers / 2));
    end
    if floor(memory / 2e9) < n_jobs
        n_jobs = max(1, floor(memory / 2e9));
        reasons{end + 1} = sprintf('%.1f GB of memory are available', memory / 1e9);
    end
    reason = strjoin(reasons, ' and ');
end
