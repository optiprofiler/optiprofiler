.. _use:

Usage for MATLAB
================

OptiProfiler provides a :ref:`benchmark <matbenchmark>` function. This is the main entry point to the package. It benchmarks given solvers on the selected test suite.

We provide below simple examples on how to use OptiProfiler in MATLAB. For more details on the signature of the :ref:`benchmark <matbenchmark>` function, please refer to the :ref:`MATLAB API documentation <matlabapi>`.

Examples
--------

.. _example1:

Example 1: first example to try out
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example1.m``)

Let us first try to benchmark two callable optimization solvers **solver1** and **solver2** (e.g., **fminsearch** and **fminunc** in MATLAB Optimization Toolbox) on the default test suite.
(Note that each **solver** must accept signatures mentioned in the `Cautions` part of the :ref:`benchmark <matbenchmark>` function according to the type of problems you want to solve.)

To do this, run:

.. code-block:: matlab

    scores = benchmark({@solver1, @solver2})

This will benchmark the two solvers under the default test setting, which means ``'plain'`` feature (see :ref:`Feature <matfeature>`) and unconstrained problems from the default problem library whose dimension is smaller or equal to 2. It will also return the scores of the two solvers based on the profiles.

There will be a new folder named ``out`` in the current working directory, which contains a subfolder with all the detailed results. The subfolder is named after the solvers, the problem selection, the feature and the time of the experiment, here ``solver1_solver2_u_1_2_plain_<timestamp>``.

.. figure:: images/mat_subfolder_structure.png
   :width: 80%
   :align: center
   :alt: Structure of the subfolder of the experiment

   Figure 1: Screenshot of the subfolder containing detailed results of the benchmarking run.

Additionally, a PDF file named ``summary.pdf`` is generated, summarizing all the performance profiles and data profiles.

.. figure:: images/mat_summary_pdf.jpg
   :width: 90%
   :align: center
   :alt: Summary PDF preview

   Figure 2: Screenshot of the summary PDF file summarizing all the performance profiles and data profiles.

The subfolder ``test_log`` contains diagnostic files for the experiment. In
particular, ``test_log/report.txt`` records selected problem names, timing
information, and special cases detected while building the profiles: problems
where ``merit_init = phi(x_0) = Inf`` (valid evaluations pass by convention,
but undefined objective or constraint values do not), solver runs that
terminated abnormally, solver runs stopped by OptiProfiler at two times the
maximum number of evaluations, and solver outputs that
were replaced by the initial point as an output-based penalty. A solver
that never stops by itself is such a case: the budget ``max_eval_factor * n``
does not end a run (later evaluations return the last value within the budget
and are not recorded), and an error raised at twice the budget does. The file
``test_log/log.txt`` contains the messages printed during the run, including
those printed before the folder of the experiment was created (the checks of the
options, the description of a loaded experiment).

If history plots are enabled, each problem library has a subfolder under
``history_plots``. The top-level ``PROBLEM.pdf`` files keep the combined view
with both raw and cumulative-minimum histories. The ``raw`` and ``cummin``
subfolders contain the corresponding single-view PDFs. The merged
``*_history_plots_summary.pdf`` file uses the top-level combined PDFs.

.. include:: history_display.rst

.. include:: matlab_runtime_output.rst

.. _example2:

Example 2: one step further by adding options
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example2.m``)

You can also add options to the benchmark function. For example, if you want to benchmark three solvers **solver1**, **solver2**, and **solver3** on the test suite with the ``'noisy'`` feature and all the unconstrained and bound-constrained problems with dimension between 6 and 10 from the default problem set, you can run:

.. code-block:: matlab

    options.ptype = 'ub';
    options.mindim = 6;
    options.maxdim = 10;
    options.feature_name = 'noisy';
    scores = benchmark({@solver1, @solver2, @solver3}, options)

This will create the corresponding subfolder of ``out``, whose name now ends with the stamp of the feature and the time (``..._noisy_0.001_mixed_gaussian_<timestamp>``), and files as in :ref:`Example 1 <example1>`. More details on the options can be found in the :ref:`benchmark <matbenchmark>` function documentation.

For the deterministic noisy variant from Moré and Wild's benchmarking model,
set ``options.noise_mode = 'deterministic'``. If ``options.n_runs`` is not
provided, OptiProfiler uses one run for this deterministic feature unless
``options.solver_isrand`` marks at least one solver as randomized, in which
case OptiProfiler uses five runs as usual.

.. code-block:: matlab

    options.feature_name = 'noisy';
    options.noise_mode = 'deterministic';
    options.noise_map = 'chebyshev';
    scores = benchmark({@solver1, @solver2, @solver3}, options)

By default, **n_jobs** is set conservatively to about half of the available
workers instead of all workers. For the most reproducible timing experiments,
set ``options.n_jobs`` explicitly, for example ``options.n_jobs = 1`` for
sequential runs.

.. _mat_solver_evaluations:

The evaluations of a solver
^^^^^^^^^^^^^^^^^^^^^^^^^^^

Each evaluation that a solver asks for calls the objective function of the
problem once. The history records the value from which the value for the solver
was made; if your function returns a different value each time, for example
because it runs a simulation, the history therefore holds what the solver saw.
A few things cost more:

- With ``'quantized'`` and ``ground_truth`` false, the solver and the history use
  values at different points, so the function is called twice.
- A nonlinear constraint function is called once when the solver asks for it, and
  once more with each evaluation of the objective, to record the violation.
  ``'unrelaxable_constraints'`` needs one more call to see whether the constraints
  hold.
- In a ``'custom'`` feature, your own functions add the calls that they make.

OptiProfiler counts and records every call of the functions that it gives to a
solver. A solver must therefore call them in the MATLAB process in which it was
called, and not on the workers of a parallel pool: with ``parfor``, ``parfeval``
or an option such as ``UseParallel``. Such a call ends in the error
``OptiProfiler:EvaluationElsewhere``, and the run counts as failed; otherwise the
missing evaluations would make the solver look much better than it is. A
``parfor`` that stays in the process of the solver, because there is no pool or
because the benchmark itself solves the problems in parallel, does no harm. To
use several processors, let the benchmark solve several problems at once with
``options.n_jobs``.


Example 3: useful option **load**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example3.m``)

OptiProfiler provides a practically useful option named **load**. This option allows you to load the results from a previous benchmarking run (without solving all the problems again) and use them to draw new profiles with different options. For example, if you have just run :ref:`Example 2 <example2>` and OptiProfiler has finished the job and successfully created the folder ``out`` in the current working directory, you can run:

.. code-block:: matlab

    options.load = 'latest';
    options.solvers_to_load = [1, 3];
    options.ptype = 'u';
    options.mindim = 7;
    options.maxdim = 9;
    scores = benchmark(options)

This will directly draw the profiles for the **solver1** and **solver3** with the ``'noisy'`` feature and all the unconstrained problems with dimension between 7 and 9 selected from the previous run. The results will also be saved under the current directory, in a new subfolder named in the same way with the new timestamp.


Example 4: testing parametrized solvers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example4.m``)

If you want to benchmark a solver with one variable parameter, you can define function handles by looping over the parameter values. For example, if **solver** accepts the signature ``@(fun, x0, para)``, and you want to benchmark it with the parameter ``para`` taking values from 1 to 3, you can run:

.. code-block:: matlab

    solvers = cell(1, 3);
    options.solver_names = cell(1, 3);
    for i = 1:3
        solvers{i} = @(fun, x0) solver(fun, x0, i);
        options.solver_names{i} = ['solver' num2str(i)];
    end
    scores = benchmark(solvers, options)


Example 5: customizing the test suite
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example5.m``)

OptiProfiler allows you to customize the test suite by creating your own feature and loading your own problem library.
For example, if you want to create a new feature that adds noise to the objective function and perturbs the initial guess at the same time, you can try the following:

.. code-block:: matlab

    options.feature_name = 'custom';
    options.mod_fun = @(x, rand_stream, problem) problem.fun(x) + 1e-3 * rand_stream.randn(1);
    options.mod_x0 = @(rand_stream, problem) problem.x0 + 1e-3 * rand_stream.randn(problem.n, 1);
    scores = benchmark({@solver1, @solver2}, options)

If you want to benchmark solvers based on your own problem library, you should do the following three steps:

1. Create a new subfolder (e.g., ``'myproblems'``) within the ``'problems'`` folder located in the optiprofiler project root directory.

2. Implement two MATLAB functions:

  - **<your_problem_library_name>_load.m**: Define a function that accepts a character or string representing the optimization problem name and returns a Problem class object (see :ref:`Problem <matproblem>`).

  - **<your_problem_library_name>_select.m**: Define a function that accepts a structure to specify desired problem characteristics and returns a cell array containing names of all problems in your library that satisfy the requirements. The structure may include fields such as ``ptype``, ``mindim``, ``maxdim``, ``minb``, ``maxb``, ``minlcon``, ``maxlcon``, ``minnlcon``, ``maxnlcon``, ``mincon``, ``maxcon``, and ``excludelist`` (these fields descriptions can be found in the :ref:`benchmark <matbenchmark>` function documentation in "Options for problems" part).

3. Use the benchmark function as before, but specify your desired problem libraries. For example, to use both the default S2MPJ library and your custom library in the subfolder ``'myproblems'``, you can run:

.. code-block:: matlab

    options.plibs = {'s2mpj', 'myproblems'};
    scores = benchmark({@solver1, @solver2}, options)

You may also refer to the README file in the ``'problems'`` folder for a detailed guide on how to create and use your own problem library via the OptiProfiler package.


Example 6: wrapping solvers with nonlinear constraints
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
(See also the file in the repository: ``matlab/examples/example6.m``)

For nonlinearly constrained problems, OptiProfiler calls each solver with the
signature

.. code-block:: matlab

    x = solver(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq)

where ``cub(x) <= 0`` contains the nonlinear inequality constraints and
``ceq(x) = 0`` contains the nonlinear equality constraints. MATLAB solvers
such as ``fmincon`` instead expect one nonlinear constraint callback
``nonlcon`` returning both values. The small but important adapter is
``deal``: the expression ``@(x) deal(cub(x), ceq(x))`` evaluates
OptiProfiler's two callbacks and returns them as the two outputs expected by
``fmincon``, i.e., ``[c, ceq] = nonlcon(x)``. See the MathWorks
documentation for
`fmincon nonlinear constraints <https://www.mathworks.com/help/optim/ug/nonlinear-constraints.html>`_
and `deal <https://www.mathworks.com/help/matlab/ref/deal.html>`_.

.. code-block:: matlab

    function x = fmincon_short(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq)
        x = fmincon_wrapper(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq, 100);
    end

    function x = fmincon_long(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq)
        x = fmincon_wrapper(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq, 200);
    end

    function x = fmincon_wrapper(fun, x0, xl, xu, aub, bub, aeq, beq, cub, ceq, max_fun_evals)
        % Convert OptiProfiler's separate nonlinear callbacks to fmincon's
        % two-output callback: [c, ceq] = nonlcon(x).
        nonlcon = @(x) deal(cub(x), ceq(x));
        options = optimoptions('fmincon', 'MaxFunctionEvaluations', max_fun_evals);
        x = fmincon(fun, x0, aub, bub, aeq, beq, xl, xu, nonlcon, options);
    end

Then pass the wrappers to ``benchmark`` as ordinary solvers:

.. code-block:: matlab

    options.ptype = 'n';
    options.problem_names = {'HS10', 'HS11', 'HS12'};
    options.plibs = {'s2mpj'};
    options.mindim = 2;
    options.maxdim = 5;
    options.max_eval_factor = 500;
    options.draw_hist_plots = 'none';
    options.n_jobs = 1;
    options.solver_names = {'fmincon short', 'fmincon long'};
    scores = benchmark({@fmincon_short, @fmincon_long}, options)

A few problems of S2MPJ with constraints are not the CUTEst problems of the same names;
see :ref:`s2mpj_differences`.
