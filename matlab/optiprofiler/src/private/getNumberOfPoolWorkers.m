function [n_workers, pool_error] = getNumberOfPoolWorkers()
%GETNUMBEROFPOOLWORKERS gets the number of workers that a parallel pool can have in this session.
%   N_WORKERS is the size of the current pool if there is one, otherwise the number of workers of
%   the default cluster, and 1 if the Parallel Computing Toolbox is not installed.
%
%   The toolbox can be installed and still not be usable: without a licence, with every seat of
%   the licence in use, or when the licence service cannot be reached, `gcp` and `parcluster` raise
%   an error. N_WORKERS is then 1 and POOL_ERROR is that error (empty otherwise), so that the
%   caller can run sequentially and say why.

    n_workers = 1;
    pool_error = [];
    if exist('parcluster', 'file') ~= 2
        return;
    end
    try
        pool = gcp('nocreate');
        if isempty(pool)
            cluster = parcluster();
            n_workers = cluster.NumWorkers;
        else
            n_workers = pool.NumWorkers;
        end
    catch pool_error
        n_workers = 1;
    end
end
