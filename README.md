# Before and after pictures of the QA fixes (not for merging)

This branch holds pictures only. They are shown in the descriptions of the pull requests
"QA findings and option checks" to `matlab` and to `python`, and the branch can be deleted
when those pull requests are closed.

Each picture puts the same page of the same experiment side by side: on the left as 2.0.2
writes it (commit `655cf486`), on the right as the head of the pull request writes it.
The pages are the PDF files of the experiments, rendered with `pdftoppm`.

## `matlab/` (R2026a on Linux, without a display)

Two experiments on six problems of S2MPJ with two variables, `max_eval_factor = 150`,
four tolerances: `ordinary_*` with the solver names `cs_fine` and `cs_coarse`, `long_*`
with a solver name of 62 characters.

- `*_history_BEALE.png`, `*_history_ROSENBR.png`: the ticks of the logarithmic axes, the
  labels and the legends of the history plots (Q12 b and c, Q16.5).
- `*_perf_hist_1.png`, `*_data_hist_1.png`: the size of the legend (Q12 b).
- `*_log-ratio_hist_1.png`: the names of the solvers in the corners and the font of the
  page (Q9, Q12 a).
- `*_summary.png`: the summary of the experiment.
- `names_of_300_characters/`: two pages of an experiment whose solvers have names of 300
  characters, before (the legend as MATLAB sized it, the names of the log-ratio profile at
  6 points) and after (names that do not fit at 6 points are shown by their ends).

## `python/`

- `ties_*.png`: two solvers that tie on every problem that both solve: the scale of the
  axes (Q7), the curve that runs along the frame (Q8), the names in the corners (Q9).
- `history_*.png`: the labels and the title of the history plots (Q16.5, Q16.6).
