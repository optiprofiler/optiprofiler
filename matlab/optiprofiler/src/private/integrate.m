function integral = integrate(curve, profile_type, profile_options)
    % Compute the integral of the curve from different types of profiles.

    if isempty(curve)
        integral = 0;
        return;
    end

    kernel = profile_options.(ProfileOptionKey.SCORE_WEIGHT_FUN.value);
    integral = 0;
    switch profile_type
        case {'perf', 'data'}
            % The curve is a right-continuous step function: on each interval it is constant, so its
            % weighted integral there is that constant times the integral of the weight function.
            integrals = weightIntegrals(kernel, curve(1, 1:end-1), diff(curve(1, :)));
            if isempty(integrals)
                % A constant weight: the arithmetic of the unweighted integral.
                contribution = diff(curve(1, :)) .* curve(2, 1:end-1) .* weightsAt(kernel, curve(1, 1:end-1));
            else
                contribution = curve(2, 1:end-1) .* integrals;
            end
            integral = integral + sum(contribution(isfinite(contribution)));
        case 'log_ratio'
            % We do not modify the integral of log_ratio even a score_weight_fun is provided.
            contribution = abs(curve(2, :));
            integral = integral + sum(contribution(isfinite(contribution)));
    end
end

function integrals = weightIntegrals(kernel, left, width)
    % Integrals of the weight function over the intervals [left, left + width].
    %
    % The result is empty for a weight that takes one value at every node: the caller then multiplies
    % by that value, which is exact and is the arithmetic used before weights were integrated. Any
    % other weight is integrated by the composite Simpson rule. The number of panels is doubled, from
    % 16 up to 4096, until the difference between two successive results, divided by 15 (the usual
    % estimate of the error of the finer one), is below 1e-10 times the integral. A weight that is
    % smooth on an interval reaches this at once; at 4096 panels a jump of the weight inside an
    % interval leaves an error of at most the jump times the length of a panel. Sampling the weight at
    % the left end only, as before, is exact for a constant weight alone: the error grows with the
    % length of the interval, and the last interval of a profile (from the last solved problem to the
    % end of the axis) is often the longest.
    n_panels = 16;
    max_panels = 4096;
    relative_tolerance = 1e-10;
    integrals = [];
    at_left = weightsAt(kernel, left);
    if isscalar(at_left)
        at_left = repmat(at_left, size(left));
    end
    rejectNegativeWeights(left, at_left);
    proper = isfinite(left) & isfinite(width) & (width > 0);
    if ~any(proper)
        return;
    end
    [result, values] = simpson(kernel, left(proper), width(proper), n_panels);
    if all(values(:) == values(1)) && all(at_left == values(1))
        return;
    end
    % Refine the intervals whose estimated error is still too large.
    pending = find(proper);
    position = 1:numel(pending);
    while n_panels < max_panels && ~isempty(pending)
        n_panels = 2 * n_panels;
        finer = simpson(kernel, left(pending), width(pending), n_panels);
        unsettled = abs(finer - result(position)) / 15 > relative_tolerance * abs(finer);
        result(position) = finer;
        pending = pending(unsettled);
        position = position(unsettled);
    end
    integrals = width .* at_left;
    integrals(proper) = result;
end

function [result, values] = simpson(kernel, left, width, n_panels)
    % Composite Simpson rule with n_panels panels on each interval [left, left + width] (row vectors).
    fractions = linspace(0, 1, 2 * n_panels + 1);
    nodes = left' + width' * fractions;
    values = weightsAt(kernel, nodes);
    if isscalar(values)
        values = repmat(values, size(nodes));
    end
    rejectNegativeWeights(nodes, values);
    weights = ones(2 * n_panels + 1, 1);
    weights(2:2:end-1) = 4;
    weights(3:2:end-1) = 2;
    result = width ./ (6 * n_panels) .* (values * weights)';
end

function values = weightsAt(kernel, nodes)
    % The values of the weight function at the nodes: real numbers, one for each node or one for
    % all of them. Anything else (a text, complex numbers, an array of another size) is refused
    % here with the name of the option; it failed in the arithmetic below, or was used as numbers.
    values = kernel(nodes);
    if ~((isnumeric(values) || islogical(values)) && isreal(values) && (isscalar(values) || isequal(size(values), size(nodes))))
        error("MATLAB:integrate:score_weight_funOutputNotValid", ...
            "The option `score_weight_fun` must accept an array and return real numbers, one for each point (or one for all); for an array of size %s it returned %s.", ...
            mat2str(size(nodes)), describeValue(values));
    end
end

function text = describeValue(value)
    % A short description of what a function of the user returned, for an error message.
    kind = class(value);
    if isnumeric(value) && ~isreal(value)
        kind = ['complex ', kind];
    end
    text = sprintf('a value of class %s and size %s', kind, mat2str(size(value)));
end

function rejectNegativeWeights(nodes, values)
    % The weight function has to be nonnegative.
    negative = find(values < 0, 1);
    if ~isempty(negative)
        error("MATLAB:integrate:score_weight_funNegative", ...
            "The option `score_weight_fun` must return nonnegative values, but it returned %g at %g.", values(negative), nodes(negative));
    end
    % NaN and infinity are not weights either: a profile integrated against them has no score.
    % (An end of an interval that is itself infinite is not used and is not checked.)
    invalid = find(~isfinite(values) & isfinite(nodes), 1);
    if ~isempty(invalid)
        error("MATLAB:integrate:score_weight_funNotFinite", ...
            "The option `score_weight_fun` must return finite nonnegative values, but it returned %g at %g.", values(invalid), nodes(invalid));
    end
end
