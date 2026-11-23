function own_length = ownHistoryLength(n_columns, max_eval_factor, problem_dim, n_eval)
%OWNHISTORYLENGTH returns the number of leading columns of a padded history that belong to one problem.
%   The histories of a problem library share one array, padded to the budget of its largest problem. A
%   history plot keeps about 1000 interior points of the padded history, so it has to be given the padded
%   length of the problem itself, ceil(max_eval_factor * problem_dim), as when the plot is drawn while the
%   problem is solved. The length is never smaller than the number of evaluations that were made and
%   never larger than the array.

    own_length = min(n_columns, max([ceil(max_eval_factor * problem_dim), max(n_eval(:)), 1]));
end
