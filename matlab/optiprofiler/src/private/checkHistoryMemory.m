function checkHistoryMemory(problem, problem_name, n_solvers, n_runs, max_eval, profile_options)
%CHECKHISTORYMEMORY refuses a run whose histories cannot be held in memory, before they are allocated.
%   The objective values and the constraint violations of every evaluation within the budget are
%   kept: two arrays of n_solvers * n_runs * max_eval numbers for a problem, and after the runs the
%   same for all the problems of the library together, padded to the largest budget. A very large
%   `max_eval_factor` or `n_runs` therefore needs more memory than the machine has. Without this
%   check such a run exhausts the memory, or fails with "Requested array exceeds the maximum possible
%   variable size", instead of saying what to change.

    n_problems = 1;
    if isfield(profile_options, 'n_selected_problems')
        n_problems = profile_options.n_selected_problems;
    end
    needed = 16 * n_problems * n_solvers * n_runs * max_eval;
    limit = getPhysicalMemory();
    % No array has more than 2^48 - 1 elements.
    too_large = ~(n_solvers * n_runs * max_eval <= 2 ^ 48 - 1) || (isfinite(limit) && needed > limit);
    if ~too_large
        return;
    end
    if isfinite(limit)
        memory_text = sprintf('the %.1f GiB of memory of this machine', limit / 1024 ^ 3);
    else
        memory_text = 'what an array can hold';
    end
    error('MATLAB:solveOneProblem:HistoriesDoNotFitInMemory', ['The histories of this run do not fit in memory. With `max_eval_factor` = %g, ', ...
        'the problem %s (dimension %d) has a budget of %.17g evaluations, and the histories of %d problem(s), %d solvers and %.17g run(s) ', ...
        'with this budget take about %.3g GiB, more than %s. Reduce the option `max_eval_factor` or `n_runs`, or select fewer or smaller problems.'], ...
        profile_options.(ProfileOptionKey.MAX_EVAL_FACTOR.value), problem_name, problem.n, max_eval, n_problems, n_solvers, n_runs, ...
        needed / 1024 ^ 3, memory_text);
end
