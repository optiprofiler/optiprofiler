function warnUnrecordedEvaluations(refused, unrecorded, where, solver_names)
%WARNUNRECORDEDEVALUATIONS One warning for the runs whose evaluations were refused, one for those without any evaluation.
%   The arrays of flags have the axes (problem, solver, run). `silent` does not suppress the
%   warnings: the message of the single run is not shown then, and the scores would be a riddle.
%   The texts correspond to those of Python's _warn_about_unrecorded_evaluations.

    if any(refused(:))
        printOptiProfilerMessage('WARNING', sprintf(['%d of the %d solver runs on %s called the functions of a problem on a worker of a parallel ', ...
            'pool, or through a copy of them (%s). Such evaluations cannot be recorded, so OptiProfiler refuses them, and these runs count as ', ...
            'failed. Let the solver evaluate in its own process, without parfor, parfeval or an option such as UseParallel, and use the ', ...
            'option n_jobs to use several processors.'], nnz(refused), numel(refused), where, namesOf(refused, solver_names)));
    end
    if any(unrecorded(:))
        printOptiProfilerMessage('WARNING', sprintf(['%d of the %d solver runs on %s returned a point although no evaluation of the objective ', ...
            'function was recorded (%s). The output-based profiles charge such a run a single evaluation. This also happens when a solver ', ...
            'evaluates on the workers of a parallel pool, which OptiProfiler refuses, and catches the error.'], ...
            nnz(unrecorded), numel(unrecorded), where, namesOf(unrecorded, solver_names)));
    end
end

function names = namesOf(flags, solver_names)
    names = strjoin(solver_names(reshape(any(any(flags, 1), 3), 1, [])), ', ');
end
