function ticks = roundTicks(last)
%ROUNDTICKS The multiples of 1, 2 or 5 times a power of ten from 0 to LAST, with at most five steps.
%   LAST is at least 5. The same rule as in Python's _round_ticks.

    power = 1;
    while last > 25 * power
        power = 10 * power;
    end
    steps = [1, 2, 5] * power;
    step = steps(find(last <= 5 * steps, 1));
    ticks = (0:floor(last / step)) * step;
end
