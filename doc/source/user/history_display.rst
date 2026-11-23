History plots with extreme values
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

History plots use a **display copy** of the recorded values. In both Python
and MATLAB, finite values outside ``[-1e100, 1e100]`` are clipped to that
interval **before** calculating the displayed means and error bands. This
large plotting limit leaves room for squared deviations, translations and
axis margins without floating-point overflow. It is not an assumption that
all valid objective values lie in that interval.

Each affected panel states the display limit and the number of clipped input
history entries. NaN and Inf entries are counted separately and displayed
above the finite range of the corresponding run (including its finite
initial value). If that run has no finite history or initial value, their
display placeholder is 1. A constant finite range gets a small positive gap
so its nonfinite placeholders remain distinguishable. These placeholders are
not successful function evaluations.

The clipping occurs before both raw-view and cumulative-minimum-view
statistics. The term "raw" in a plot filename denotes the non-cumulative
view, not an unmodified serialization of the experiment. Original saved
histories, oracle evaluations, output points, merit values and profile scores
are unchanged. For numerical analysis of extreme values, use the saved data
rather than recovering values from a capped plot.

Positive tiny values are not replaced by a fixed display floor. Nonpositive
histories are shifted when a logarithmic view is needed, and the shift is
shown in the axis label. Logarithmic limits and extreme-range ticks are kept
within representable floating-point values, so a finite history cannot be
silently replaced by a default ``[1, 10]`` viewing range.

For ``errorbar_type='meanstd'``, the two interfaces retain their established
standard-deviation conventions across the ``N`` runs: Python divides the
sum of squared deviations by ``N`` (population normalization), while MATLAB
divides by ``N-1`` when ``N > 1`` (sample normalization). With one run,
both use zero standard deviation. The same convention is used to select the
logarithmic shift and to draw the band within each interface. Therefore,
unequal-run ``meanstd`` bands, and sometimes their displayed shifts, are
not expected to match exactly between Python and MATLAB. This compatibility
choice does not change either interface's saved values or profile scores.

History plots of long histories
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A history plot keeps about 1000 interior points of each curve. The rule is
keyed on the *padded* length of the history of the problem,
``ceil(max_eval_factor * n)`` for a problem of ``n`` variables, not on the
number of evaluations that a solver actually made. Up to a padded length of
1002 the plot shows every evaluation. Above it, the evaluations between the
first and the last one are grouped into 1000 blocks and one value per block is
shown (the minimum, the mean or the maximum, as set by ``hist_aggregation``);
the first and the last evaluation are always kept. With the default
``max_eval_factor`` of 500, the history plot of every problem with three or
more variables is therefore reduced in this way, however short the histories
are.

The padded length is that of the problem itself in every drawing mode: when the
plot is drawn while the problem is solved (``draw_hist_plots`` set to
``'parallel'``), after all problems are solved (``'sequential'``), and by a
load, although the saved array of a library is padded to the budget of its
largest problem. A load uses the ``max_eval_factor`` of the saved run, which
the saved data record. For data saved before version 1.3.7 it is the length of
the saved histories divided by the largest dimension of the library, which is
the factor itself when the factor is an integer. A ``max_eval_factor`` given to
a load is not applied.
