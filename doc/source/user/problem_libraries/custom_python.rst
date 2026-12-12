.. _python_custom_problem_libraries:

Custom Python problem libraries
===============================

Local filesystem adapter
------------------------

A local adapter can live outside the OptiProfiler source tree.  Create one
directory per public library name:

.. code-block:: text

    /path/to/my-libraries/
    └── myproblems/
        └── myproblems_tools.py

``myproblems_tools.py`` must define ``myproblems_select`` and
``myproblems_load``.  The selector returns problem-name strings and the loader
returns an :class:`~optiprofiler.Problem`.  A basic local adapter uses the
signatures ``myproblems_select(problem_options)`` and
``myproblems_load(problem_name)``.

The selector makes the selection: ``problem_options`` holds ``ptype``,
``mindim``, ``maxdim``, ``minb``, ``maxb``, ``minlcon``, ``maxlcon``,
``minnlcon``, ``maxnlcon``, ``mincon`` and ``maxcon``, and the selector must
return only the problems that satisfy them. OptiProfiler solves the problems
that the selector returns without removing those that do not satisfy these
options; it applies ``problem_names`` and ``excludelist`` itself, to the
names that the selector returns. When a library that is not bundled returns
problems that do not satisfy the selection options given in the call, the run
prints one warning that names them and the options they do not satisfy. The function
``custom_select`` of the bundled ``custom`` library (below) shows one way,
with a table of the types, dimensions and numbers of constraints of its
problems (``probinfo_python.csv``).

A loader may attach a raw reference fact to the problem it returns
through the optional ``reference`` argument of :class:`~optiprofiler.Problem`:
a :class:`~optiprofiler.ProblemReference` or a dict with the four required fields
``fun``, ``maxcv``, ``kind`` and ``source``, plus optional original-coordinate
``x_ref``, for example a known optimal value read from an
offline catalog.  The record is validated when the problem is built;
validating it evaluates nothing, so it adds no callback call to the load, and
no solver runs.  A malformed record, including one with a reference
``point`` or an unknown legacy mapping token, makes the load
fail and is never repaired.  Problems without a reference load as before, with
an unknown reference. Profiles then use the default empirical target; explicit
references use the current merit function as described in :doc:`../reference_targets`.
New records omit ``mapping``; known old tokens are compatibility inputs only.

To accept library-specific ``plib_options``, also define both
``myproblems_get_default_options()`` and
``myproblems_validate_options(options)``.  In that case the selector receives
``(problem_options, library_options)``, and the loader must accept
``library_options`` as a keyword argument.  Point the benchmark to either the
parent directory or the library directory:

.. code-block:: python

    scores = benchmark(
        [solver1, solver2],
        plibs=['s2mpj', 'myproblems'],
        custom_problem_libs_path='/path/to/my-libraries',
    )

An explicit filesystem adapter applies only to that benchmark run and takes
precedence over a bundled or installed provider with the same public name.
Such a replacement is not silent: the benchmark logs a warning, and a
requested report adds the diagnostic ``problem_library_shadowed`` and lists
the replaced providers in ``problems[].provider.shadows``. A copy of the
bundled ``custom`` template (below) is the intended editing workflow; it is
recorded in ``shadows`` without a warning.

Adapting the bundled example
----------------------------

The bundled ``custom`` library contains four small examples and remains
available as ``plibs=['custom']``.  Keep your own problems outside the installed
package.  You can copy the complete
``python/optiprofiler/problem_libs/custom`` directory to
``/path/to/my-libraries/custom`` and edit that copy.  With
``custom_problem_libs_path='/path/to/my-libraries'``, the external copy takes
precedence, including its problem definitions and ``probinfo_python.csv``.

The template loads problem modules relative to its own package:

.. code-block:: python

    problem_module = importlib.import_module(
        f'.python_problems.{problem_name}', package=__package__
    )

Use relative imports for your own sibling modules too.  Do not import them
through ``optiprofiler.problem_libs.custom``: that would load the installed
examples instead of your external files.  The adapter loader provides an
isolated package context, including when the directory has no ``__init__.py``;
you do not need to modify ``sys.path`` or install the copied library.

After adding or changing problems, regenerate ``probinfo_python.csv`` with the
copied ``custom_get_info`` function.  For an unchanged directory name, run this
from ``/path/to/my-libraries``:

.. code-block:: console

    python -c "from custom.custom_tools import custom_get_info; custom_get_info()"

If you rename the library, also rename its tools file, its public callback
prefixes, and any corresponding imports in ``__init__.py``.  The relative
``python_problems`` import does not need the library name hard-coded into it.

.. _problem_library_plugin_protocol:

Installable provider protocol
-----------------------------

An installable provider registers one entry point for each public name in the
``optiprofiler.problem_libraries`` group:

.. code-block:: toml

    [project.entry-points."optiprofiler.problem_libraries"]
    myproblems = "optiprofiler_myproblems.plugin:get_problem_library"

The entry point resolves to a zero-argument factory returning
:class:`~optiprofiler.ProblemLibraryPlugin`:

.. code-block:: python

    from optiprofiler import ProblemLibraryPlugin

    def get_problem_library():
        return ProblemLibraryPlugin(
            name='myproblems',
            api_version=1,
            select=select_problems,
            load=load_problem,
            check_available=check_available,
        )

``select(problem_options, library_options)`` returns an ordered sequence of
problem names.  ``load(problem_name, library_options)`` returns a
:class:`~optiprofiler.Problem`.  A configurable provider supplies both
``get_default_options`` and ``validate_options``; omitting both defines a
provider with no library-specific settings.

Discovery reads only entry-point metadata.  OptiProfiler loads the factory and
runs ``check_available`` when the provider is selected.  Factories must be
lightweight and safe in spawned workers, and callbacks must not depend on
mutable state stored in one process.  Provider distributions should declare a
core dependency that includes the released OptiProfiler version implementing
their protocol version.

The entry-point name, ``ProblemLibraryPlugin.name``, and the name used in
``plibs`` must be identical.  OptiProfiler rejects duplicate installed names
and conflicts with bundled providers.  Python 3.8 and 3.9 cannot tell two
distributions apart that declare the identical entry point, which therefore
resolves.
