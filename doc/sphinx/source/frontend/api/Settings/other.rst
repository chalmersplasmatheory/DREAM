.. _ds-other:

Other quantities
================
While evolving the main unknown quantities of the equation system, DREAM also
calculates a number of help quantities such as collision frequencies, Coulomb
logarithms, runaway rates etc., which we refer to as "*other quantities*" (since
they are not unknowns). In contrast to most unknowns, these quantities can be
directly evaluated, assuming that the unknowns have been calculated. Since these
quantities are often useful when analyzing simulation output, DREAM provides
options for storing them as well during the calculation.

Due to the large number of quantities available, some of which may occupy
significant amounts of memory, the user must select before the simulation which
quantities to save to the output and which to discard. By default, no other
quantities are stored.

Storing other quantities
------------------------
To store a set of other quantities during a DREAM simulation, you must specify
the names of the quantities to store when setting up the simulation:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.other.include('fluid/Eceff', 'fluid/Ecfree', 'fluid/Ectot', 'fluid/EDreic')

A list of available quantities can be found further down on this page.

.. note::

   The reason that we require the user to specify the name of the other
   quantities desired is to reduce the memory consumption during simulations.
   In particular the kinetic quantities (``hottail/...`` and ``runaway/...``)
   can occupy a significant amount of memory during long simulations.


.. _ds-adjoint-diagnostics:

Adjoint diagnostics
-------------------

These optional solves are requested explicitly. The ``all`` and ``hottail``
groups alone do not enable them.

Probability of reaching a target momentum
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

On a single superthermal :math:`(p,\xi_0)` hot grid, choose two absorbing
momenta in units of :math:`m_e c`. Use a fixed magnetic configuration,
``BC_F_0``, no radial transport, no ripple and no separate runaway grid.
For example, on a grid extending from 0 to 128,

.. code-block:: python

   import numpy as np
   from DREAM import runiface

   ds.other.setRunawayProbability(.1, 4.7, timeMoment=True)
   out = runiface(ds, 'probability.h5')
   hot = out.other.hottail
   q = hot.runawayProbability[:]
   m = hot.runawayTimeMoment[:]
   mean = np.divide(m, q, out=np.full_like(m, np.nan), where=q > 1e-8)
   print(out.other.fluid.runawayPLower[:], out.other.fluid.runawayPUpper[:])

The requested boundaries are rounded to the closest momentum faces. Allow
at least one cell below the lower face and one cell between the faces.
The actual faces appear in the two fluid quantities above.

At each saved state, ``runawayProbability`` gives the probability of reaching
the upper face before the lower one with the background held fixed. This is
a single-particle question. Multiplication and seed sources are excluded.
The answer depends on the selected faces. It does not predict first passage
through a future time-dependent plasma. The same calculation is available
for a :ref:`stationary avalanche mode <ds-avalanche-mode>`.

The diagnostic builds a separate upwind transport operator. After eliminating
algebraic copies, let :math:`S` be the positive-loss forward matrix on cell
values and :math:`W` the diagonal matrix of cell volumes. Then the backward
generator is :math:`Q=-(WSW^{-1})^T`. In the transient region :math:`T`,
with the upper target :math:`U`, DREAM solves

.. math::

   -Q_{TT} q_T = Q_{TU}\mathbf{1}, \qquad
   -Q_{TT} m_T = q_T.

The second equation is optional. Its solution is
:math:`m=\mathbb E[\tau\,\mathbf{1}_{\rm success}]` in seconds.
Divide by :math:`q` to obtain the conditional mean time on successful
paths. Avoid the ratio where :math:`q` is tiny. Zero-volume pitch cells
are stored as zero. Mask them for plotting and statistics.

The frozen result is reused when the field, cold density, temperature and
charge-state densities are unchanged. Changing these fields can require a
new factorization at each output time. A non-monotone generator or a
closed class that cannot reach either boundary raises an error.

Value of an avalanche primary
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a stationary mode, request the additional quantity explicitly.

.. code-block:: python

   ds.other.include('hottail/avalancheValue')
   out = runiface(ds, 'mode.h5')
   value = out.other.hottail.avalancheValue[:]
   print(out.solver.leftResidual, out.solver.growthRateDerivative)

This left mode includes offspring. It can exceed one and can have signed
entries. With ``EXTERNAL_RP``, ``other.fluid.avalancheValueExternal``
contains the external primary's value. The average over the unit-density
mode, including that component, is one.

Write :math:`R=(D-K)x`, where :math:`D` includes :math:`\Gamma M`,
:math:`M` is the differential-row mass matrix and :math:`K` is the gain.
The solver iterates with a single sparse factorization of :math:`D^T`
and applies :math:`K^T` using the forward scattering tables. The left
vector :math:`z` satisfies :math:`D^T z=K^T z`. The value in a physical
cell is :math:`z_i/W_i`. The field derivative at fixed plasma state is

.. math::

   \frac{\partial\Gamma}{\partial E}
   = -\frac{z^T \partial_E R}{z^T M x}.

The numerator uses a centered field difference at fixed shape, including
the outgoing flux when the external equation is active. The derivative
uses the configured transport Jacobian. Approximate limiter Jacobians or
a branch change can affect it. Check with nearby fixed-field solves using
the same boundary closure. At marginality this requires ``LOSS``.


Available quantities
--------------------

.. otherquantitylist::
   :source: ../../src/OtherQuantityHandler.cpp


Groups
------
Instead of specifying the name of each quantity separately to the
method ``other.include()``, it is also possible to specify the name of *group*
of quantities. The predefined groups are listed below.

.. otherquantitylist::
   :source: ../../src/OtherQuantityHandler.cpp
   :groups: yes

Time grid
---------
The other quantities use almost exactly the same time grid as regular unknowns,
with the only difference that other quantities are not defined for :math:`t=0`.
This is due to the fact that many quantities are only/can only be calculated
while taking/after the first time step. Consequently, you should remove the
first time point in ``grid.t`` whenever plotting or working with other
quantities.

