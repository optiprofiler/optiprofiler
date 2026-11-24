function results_plib = renameLoadedSolvers(results_plib, solver_names)
%RENAMELOADEDSOLVERS Give a loaded record the solver names of the load.
%   When the names differ from those of the loaded experiment, the record keeps the latter as
%   `source_solver_names`, unless an earlier load has already recorded them.

    if ~isfield(results_plib, 'solver_names')
        return;
    end
    saved_names = reshape(cellstr(results_plib.solver_names), 1, []);
    if numel(saved_names) ~= numel(solver_names) || isequal(saved_names, solver_names)
        return;
    end
    if ~isfield(results_plib, 'source_solver_names')
        results_plib.source_solver_names = saved_names;
    end
    results_plib.solver_names = solver_names;
end
