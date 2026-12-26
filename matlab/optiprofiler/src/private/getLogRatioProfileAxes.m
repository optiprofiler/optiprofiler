function [x_log_ratio, y_log_ratio, ratio_max, n_solvers_fail, curves] = getLogRatioProfileAxes(work, curves)
%GETLOGRATIOPROFILEAXES computes the axes for the log-ratio profiles.

    [n_problems, n_solvers, n_runs] = size(work);
    work_flat = reshape(permute(work, [1, 3, 2]), n_problems * n_runs, n_solvers);
    y_log_ratio = NaN(n_problems * n_runs, 1);
    log_ratio_finite = isfinite(work_flat(:, 1)) & isfinite(work_flat(:, 2)) & work_flat(:, 1) > 0 & work_flat(:, 2) > 0;
    y_log_ratio(log_ratio_finite) = log2(work_flat(log_ratio_finite, 1)) - log2(work_flat(log_ratio_finite, 2));
    ratio_max = max(abs(y_log_ratio(log_ratio_finite)), [], 'all');
    if isempty(ratio_max) || ~isfinite(ratio_max) || ~(ratio_max > eps)
        % No problem is solved by both solvers, or the two tie on every such problem: no ratio
        % sets the scale. The bars of the problems that one solver alone solves are then drawn
        % on a scale of 1, not of machine epsilon.
        ratio_max = 1;
    end
    fail1 = ~isfinite(work_flat(:, 1)) | work_flat(:, 1) <= 0;
    fail2 = ~isfinite(work_flat(:, 2)) | work_flat(:, 2) <= 0;
    y_log_ratio(fail1 & ~fail2) = 1.1 * ratio_max;
    y_log_ratio(~fail1 & fail2) = -1.1 * ratio_max;

    % If both solvers fail to solve one problem (in this case log-ratio is NaN), we let
    % log-ratio of both solvers to be 1.1 * ratio_max or -1.1 * ratio_max.
    n_solvers_fail = sum(fail1 & fail2);
    y_log_ratio(fail1 & fail2) = 1.1 * ratio_max;
    y_log_ratio = [y_log_ratio; -1.1 * ratio_max * ones(n_solvers_fail, 1)];

    y_log_ratio = sort(y_log_ratio);
    x_log_ratio = (1:length(y_log_ratio))';

    % Store the curves in the `profiles` struct.
    curves.log_ratio{1} = [x_log_ratio(y_log_ratio < 0)'; y_log_ratio(y_log_ratio < 0)'];
    curves.log_ratio{2} = [x_log_ratio(y_log_ratio > 0)'; y_log_ratio(y_log_ratio > 0)'];
end
