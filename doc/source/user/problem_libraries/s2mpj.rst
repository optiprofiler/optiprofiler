.. _s2mpj_differences:

S2MPJ problems that differ from CUTEst
======================================

`S2MPJ <https://github.com/GrattonToint/S2MPJ>`_ translates the problems of
CUTEst into Python and MATLAB. We compared the bundled problems of dimension at
most 100 with CUTEst wherever it lists a version of the same size (735
problems): the type, the sizes, the starting point, and the values of the
objective and the constraints at three points. We also checked whether the
constraints that S2MPJ lists as linear are linear. The ten problems below are
not the CUTEst problems of the same names, in Python and in MATLAB.

.. list-table::
    :header-rows: 1
    :widths: 30 18 52

    * - Problem
      - Type, dimension
      - Difference
    * - ``ALSOTAME``
      - ``l``, 2
      - The constraint sin(y - x - 1) = 0 is listed as linear, so that its
        linearization at the starting point is used instead.
    * - ``MATRIX2``
      - ``n``, 6
      - The upper bounds 0 of two variables are missing.
    * - ``HAIFAS``
      - ``n``, 13
      - The nonlinear terms of several constraints are all added to the first
        constraint.
    * - ``TAX13322``
      - ``n``, 72
      - As for ``HAIFAS``.
    * - ``VARDIMNE``, ``n10FOLDTR``
      - ``l``, 10
      - One or two nonlinear constraints are listed as linear, as in
        ``ALSOTAME``.
    * - ``VANDERM1``, ``VANDERM2``, ``VANDERM3``, ``VANDERM4``
      - ``n``, 10
      - One nonlinear constraint is listed as linear, as in ``ALSOTAME``.

A benchmark still compares the solvers fairly on such a problem as it is posed,
but the result says nothing about the CUTEst problem.

With its default options, ``benchmark`` selects none of them, because it takes
unconstrained problems. ``ALSOTAME`` is among the problems of type ``l``. Among
those of type ``n`` are ``MATRIX2`` from ``maxdim`` 6 on, ``HAIFAS`` from 13 on, and
``TAX13322`` from 72 on if 72 bounds and 1261 constraints are allowed. The other
six are feasibility problems, which the library does not select by default. To
leave the first four out, use in Python

.. code-block:: python

    excludelist=['ALSOTAME', 'MATRIX2', 'HAIFAS', 'TAX13322']

and in MATLAB

.. code-block:: matlab

    options.excludelist = {'ALSOTAME', 'MATRIX2', 'HAIFAS', 'TAX13322'};

``WACHBIEG`` is another instance of the CUTEst problem: it has the parameter
A = 3, and the CUTEst file has A = -1.

The Hessians of ``GULF``, ``HS70``, ``HIMMELBB``, ``HIMMELBF`` and ``MAXLIKA`` are not
the derivatives of their gradients. ``benchmark`` does not use Hessians, but the
method ``hess`` of these problems returns wrong values.
