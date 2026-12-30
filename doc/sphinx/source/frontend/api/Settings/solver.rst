.. _ds-solver:

Solver
======
DREAM offers two time-advancing solvers and a stationary avalanche solver.
In the discussion that follows, we
let :math:`\boldsymbol{F}(t,\boldsymbol{x(t)}) = 0` represent the non-linear
equation system that must be solved to advance the system in time.

.. contents:: Page overview
   :local:
   :depth: 3

Which solver to use is determined by calling ``setType()`` on the solver object:

.. code-block::

   import DREAM.Settings.Solver as Solver

   ds = DREAMSettings()
   ...
   ds.solver.setType(Solver.NONLINEAR)

The available solver types are

+---------------------+------------------------------+
| Name                | Description                  |
+=====================+==============================+
| ``LINEAR_IMPLICIT`` | The linearly implicit solver |
+---------------------+------------------------------+
| ``NONLINEAR``       | The Newton solver            |
+---------------------+------------------------------+
| ``AVALANCHE``       | Stationary avalanche mode    |
+---------------------+------------------------------+

.. _ds-avalanche-mode:

Stationary avalanche modes
--------------------------

The experimental ``AVALANCHE`` solver finds a normalized distribution on a
frozen plasma background. At fixed field it solves for the growth rate
:math:`\Gamma` in :math:`f(t)=f(0)\exp(\Gamma t)`. At marginality it solves
for the electric field yielding :math:`\Gamma=0`. These are spatial
eigenproblems. Time discretization and the lagged time-step source are absent.

Start from a numerical superthermal hot-tail calculation with one surface,
a :math:`(p,\xi_0)` grid, prescribed temperature, ion charge states and
positive electric field. Disable the runaway grid, additive seeds and radial
transport. Choose Full Møller or Chiu–Harvey Boltzmann gain. A complete
example is in ``examples/avalanche/steady.py``.

.. code-block:: python

   import DREAM.Settings.Solver as Solver
   from DREAM import runiface

   ds.other.clear()
   ds.other.include('hottail/C_boltz')
   ds.solver.setAvalancheMode(Solver.FIXED_FIELD, reservoir=Solver.EXTERNAL_RP)
   ds.solver.tolerance.set(reltol=1e-8)
   mode = runiface(ds, 'mode.h5')
   print(mode.solver.growthRate, mode.solver.meanParallelVelocity())

   ds.solver.setAvalancheMode(Solver.MARGINAL, reservoir=Solver.LOSS)
   ds.eqsys.E_field.setPrescribedData(field_guess)
   root = runiface(ds, 'marginal.h5')
   print(root.solver.criticalField)

The upper-boundary closure must be chosen explicitly.

* ``EXTERNAL_RP`` evolves one external density fed by outgoing flux and
  direct births beyond the grid. It supplies infinite-energy primaries and
  is appropriate only for a growing mode.
* ``LOSS`` discards particles beyond the grid. Use this same closure at and
  on either side of marginality. Refine the upper momentum cutoff until the
  threshold is insensitive to the escaping population.

The solver uses the initial distribution as a shape guess. A zero guess
starts with the upwind response to external primaries. For ``LOSS`` this
auxiliary forcing disappears after the predictor. Each subsequent iteration
evaluates the configured transport discretization and the full gain at the
trial state. A decreasing shift stabilizes a sparse transport correction
with two right-hand sides, one for the residual and one for the unknown
rate or field. A scalar normalization condition determines the update.
Choose PETSc LU or MKL PARDISO. With ``MKL_SCHUR`` the dense external row
is treated separately when present.

For a warm start at marginality, first solve a nearby fixed-field
``LOSS`` problem on the same grid and background. Supply its resolved
shape as the initial guess. A positive birth functional lets the solver
update the field and the shape together from the first correction, using
the configured interpolation. The field guess is still prescribed separately.
This initializes a stationary calculation, with no physical restart.

.. code-block:: python

   # decaying is a converged FIXED_FIELD, LOSS output on this grid.
   init = ds.eqsys.f_hot.init
   ds.eqsys.f_hot.setInitialValue(
       f=decaying.eqsys.f_hot[-1].copy(), r=init['r'], p=init['p'], xi=init['xi']
   )
   ds.solver.setAvalancheMode(Solver.MARGINAL, reservoir=Solver.LOSS)
   ds.eqsys.E_field.setPrescribedData(field_guess)
   root = runiface(ds, 'warm.h5')

Inspect ``out.solver.residual``, ``shapeChange``, ``scalarChange``,
``mirrorResidual``, ``reservoirResidual`` and ``negativeFraction``.
The residual uses phase-space volume weights and the internal production
normalization. A steady scalar alone is insufficient. Convergence identifies
a branch, without certifying spectral dominance or accuracy under mesh
refinement. Check different starting shapes, proximity to the threshold
and sensitivity to the upper boundary. Failed solves return an error and
do not publish a mode.

The accepted output has one reference time. ``eqsys`` contains only
``E_field``, ``f_hot`` and, with ``EXTERNAL_RP``, ``n_re``. Their combined
beam density is normalized to :math:`1\,\mathrm{m}^{-3}`. The velocity in
m/s includes the external contribution at :math:`c` and converts from the
DREAM current convention using :math:`\langle B/B_{\min}\rangle`.
``other.hottail.C_boltz`` and ``C_boltz_external`` are available at this
normalization. ``grid.otherTimeIndex`` maps the diagnostic row to state zero.
Ordinary outputs retain the convention of skipping the initial state.
Use initial-value setters to reuse the shape. A normalized snapshot cannot
serve as a physical restart. See :ref:`ds-adjoint-diagnostics` for
optional first-passage maps, primary values and the field derivative.

Linearly implicit solver
------------------------
The linearly implicit solver linearizes the equation system in time around the
next time, :math:`t_{l+1}`, as

.. math::

   \boldsymbol{F}\left( t_{l+1}, \boldsymbol{x}^{(l+1)} \right) \approx
   \mathsf{M}\left( t_l, \boldsymbol{x}^{(l)} \right) \boldsymbol{x}^{(l+1)} +
   \boldsymbol{S}\left( t_l, \boldsymbol{x}^{(l)} \right),

where :math:`\boldsymbol{x}^{(l)}\equiv\boldsymbol{x}(t_l)`, :math:`\mathsf{M}`
is a matrix and :math:`\boldsymbol{S}` is a vector. Setting both sides to zero
allows us to obtain the solution in the next time step by inverting the matrix
:math:`\mathsf{M}`:

.. math::

   \boldsymbol{x}^{(l+1)} = \mathsf{M}^{-1}\left( \boldsymbol{x}^{(l)} \right)
   \boldsymbol{S}\left( \boldsymbol{x}^{(l)} \right)


Non-linear solver
-----------------
The non-linear solver linearizes the equation system around a point
:math:`\tilde{\boldsymbol{x}}` in the vicinity of the true solution (rather than
around a particular time :math:`t`, as the linearly implicit solver), yielding

.. math::

   \boldsymbol{F}\left(\boldsymbol{x}\right) \approx
   \boldsymbol{F}\left(\tilde{\boldsymbol{x}}\right) +
   \mathsf{J}(\tilde{\boldsymbol{x}})\left( \boldsymbol{x} - \tilde{\boldsymbol{x}} \right)

Setting :math:`\boldsymbol{F}(\boldsymbol{x})` and solving for
:math:`\boldsymbol{x}` then yields the iterative *Newton's method*:

.. math::

   \boldsymbol{x}^{(l+1)}_{i+1} = \boldsymbol{x}^{(l+1)}_i - \mathsf{J}^{-1}\left(
   \boldsymbol{x}^{(l+1)}_i \right)
   \boldsymbol{F}\left( \boldsymbol{x}^{(l+1)}_i \right),

where :math:`\boldsymbol{x}^{(l+1)}_i` denotes the :math:`i` th approximation
to the solution :math:`\boldsymbol{x}(t_{l+1})`.

Tolerance settings
******************
As explained above, the non-linear solver uses a Newton method to iteratively
solve the equation system. To determine when a solution is converged, the solver
checks the obtained solution of each individual unknown quantity in every
iteration and requires that

.. math::

   \left\lVert \boldsymbol{y}^{(n)}_{i+1} - \boldsymbol{y}^{(n)}_{i} \right\rVert \leq
   \epsilon^{(n)}_{\rm abs} + \left\lVert \boldsymbol{y}^{(n)}_{i+1}\right\rVert\epsilon^{(n)}_{\rm rel}

where :math:`\boldsymbol{y}^{(n)}_{i+1}` denotes a subset of the elements in the
full solution vector :math:`\boldsymbol{x}_{i+1}`, corresponding to the
discretized quantity denoted with index :math:`n`, and :math:`\epsilon^{(n)}_{\rm abs}`
and :math:`\epsilon^{(n)}_{\rm rel}` are the absolute and relative tolerances for
the quantity respectively.

The tolerances :math:`\epsilon^{(n)}_{\rm abs}` and :math:`\epsilon^{(n)}_{\rm rel}`
can be specified for each unknown quantity of the equation system using the
method ``tolerance.set()`` of the ``Solver`` object. The method takes as
arguments the name of the quantity to set tolerances for, as well as the
absolute and/or relative tolerance values to apply:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.solver.tolerance.set('n_re', abstol=1e6, reltol=1e-8)

Note that it is possible to specify just one of ``abstol`` and ``reltol``, in
which case the value of the tolerance not specified remains unchanged.

All quantities have default tolerances which are set in the kernel depending
on the typical scales of the quantities. These tolerances are fine in many cases
but may sometimes need to be adjusted.

.. warning::

   Specifying just one of the absolute or relative tolerance in the interface
   will also override any defaults set by the kernel for the other tolerance.
   As such, it is usually a good idea to specify both the absolute and relative
   tolerances when calling ``tolerance.set()``.


Monitoring the residual
***********************
As noted above, the Newton solver uses a condition on the change in the
solution from iteration to iteration in order to determine if it has converged.
In the vast majority of cases, this works well, but in a few outlier cases (when
the jacobian is particularly ill-conditioned) we have found that the solver
stops iterating even though the found solution does not satisfy the system of
equations. To avoid such unphysical solutions, it is possible to let DREAM also
monitor the residual and issue a warning when the solution is diverged. This
functionality is enabled by default, and can be switched on/off using

.. code-block:: python

   ds.solver.setCheckResidual(True)   # Check the residual in each iteration
   ds.solver.setCheckResidual(False)  # Do NOT check the residual in each iteration

If enabled, the solver will also output information about the convergence in
the output file. This information consists of a flag for each time step and
non-trivial unknown quantity in the equation system, indicating whether the
residual was close to zero, as well as the maximum 2-norm of all elements in
the unknown vector, normalized to the scale length used in DREAM to determine
if the residual is close to zero or not.

.. warning::

   Sadly, if the residual is found to be diverging, there is no general
   technique for correcting this problem. One will have to try to figure out
   exactly what is causing the divergence manually and try to work around the
   issue.


Storing iteration progress in output
************************************
In each Newton iteration, the solver will estimate how well converged the
solution is, and decide to either continue iteration or stop. The progress of
the solution can be printed to ``stdout`` by calling
``ds.solver.setVerbose(True)``, but the same information can also be saved to
the output file. To save the iteration progress to the output file, just add
the following line to your settings:

.. code-block:: python

   ds.solver.setSaveConvergenceInfo(True)

By default, this option is disabled.


Disabling solver statistics in output
*************************************
By default, some basic statistics about the solver is stored and saved to the
output file. This includes information about the number of iterations per time
step and whether or not the backup inverter was activated in each time step.
This statistic data is saved for every time step that is taken, not just the
time steps which are saved to the output file. Hence, if a very large number of
time steps are taken in the simulation, the statistics could take up a large
fraction of the space in the output file.

To disable the solver statistics, use

.. code-block:: python

   ds.solver.setSaveStatistics(False)

By default, this option is enabled.


Which solver should I use?
--------------------------
The difference between the two solvers is primarily that the linearly implicit
solver is fast, but potentially inaccurate and prone to crashing if the time
evolution is rapid or highly non-linear, while the non-linear solver is
generally slower but very robust and guarantees a certain accuracy in the
solution. In principle it should be possible to use either solver to solve any
given problem, although certain non-linear systems have proven difficult for
the linearly implicit solver.

.. tip::

   When in doubt, we recommend using the Newton (non-linear) solver. While it is
   generally slower than the linearly implicit solver, we often find that its
   robustness makes up for this.

In practice, one should therefore consider a number of questions when deciding
which solver to use:

- **Is the equation system non-linear?** If it is, the Newton solver will often
  be required to avoid numerical instabilities crashing the linearly implicit
  solver.
- **Does the system involve rapidly time-varying parameters?** If so, the
  linearly implicit solver may require exceedingly short time steps which could
  partly be avoided by the more accurate Newton solver.


Linear solvers
--------------
Both the linearly implicit and non-linear solvers involve solutions of sets of
linear equations. Hence, both solvers utilize third-party linear equation
solvers available through the PETSc library. Both solvers currently support the
use of four different LU factorization algorithms, namely

+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| Name                      | Description                                                                                                                                                                                                                                                                       |
+===========================+===================================================================================================================================================================================================================================================================================+
| ``LINEAR_SOLVER_LU``      | The LU direct solver available in `PETSc <https://www.mcs.anl.gov/petsc/>`_.                                                                                                                                                                                                      |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``LINEAR_SOLVER_MKL``     | The parallel direct solver `PARDISO <https://software.intel.com/content/www/us/en/develop/documentation/onemkl-developer-reference-fortran/top/sparse-solver-routines/onemkl-pardiso-parallel-direct-sparse-solver-interface.html>`_, part of Intel's Math Kernel Library (MKL).  |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``LINEAR_SOLVER_MUMPS``   | The `MUMPS <http://mumps.enseeiht.fr/>`_ parallel sparse direct solver.                                                                                                                                                                                                           |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``LINEAR_SOLVER_SUPERLU`` | The `SuperLU <https://portal.nersc.gov/project/sparse/superlu/>`_ direct LU solver.                                                                                                                                                                                               |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+


PARDISO Schur factorization
***************************
For mixed kinetic and fluid systems, the MKL solver can factor the system
using a Schur complement over the fluid unknowns. The kinetic blocks
(``f_hot`` and ``f_re`` when evolved) are eliminated, and PETSc uses the dense
fluid complement to recover the full correction.

Select the Schur solver in the Python settings:

.. code-block:: python

   import DREAM.Settings.Solver as Solver

   ds.solver.setType(Solver.NONLINEAR)
   ds.solver.setLinearSolver(Solver.LINEAR_SOLVER_MKL_SCHUR)

This mode requires the nonlinear solver, a single MPI rank, and PETSc with
MKL PARDISO support. The system must have at least one evolved kinetic unknown
and one fluid unknown. The complement is dense, so its storage grows with
the square of the number of fluid rows. DREAM uses its usual backup solver
handling when the factorization or solve reports an error.

Backup linear solver
--------------------
Some linear solvers are less robust than others. The less robust solvers however
usually compensate for this by being orders of magnitudes faster. To obtain the
best of both worlds, DREAM provides the ability to specify a "backup" linear
solver which can take over inversions if the ordinary linear solver fails for
some reason. In this way, we can use a fast solver (such as MKL Pardiso) to
advance for as many time steps as possible, while using a more robust solver
(typically PETSc's built-in LU solver) when the ordinary solver is no longer
capable of inverting the system of equations.

The backup linear solver is specified using the ``setBackupSolver()`` as
follows:

.. code-block:: python

   import DREAM.Settings.Solver as Solver

   ds = DREAMSettings()
   ...
   # Use PETSc's built-in LU solver if the main solver fails.
   ds.solver.setBackupSolver(Solver.LINEAR_SOLVER_LU)

.. note::

   ...that the backup linear solver may *not* be the same as the main linear
   solver.

Debug settings
--------------
A number of options are available which can aid in debugging numerical issues
with the solver. The options are enabled/disabled using the ``setDebug()``
method for both solvers, and they apply to one or all time steps, and one or
all iterations of the non-linear Newton solver.

The following example will cause DREAM to print information about the jacobian
matrix of the non-linear Newton solver in *every* iteration of the *first* time
step:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.solver.setDebug(printjacobianinfo=True, timestep=1, iteration=0)

The ``timestep`` and ``iteration`` options should be non-negative integers. If
the integer is ``0``, the requested actions will be taken in *every* time step
and/or iteration. Otherwise, the actions are taken in the specifed time step
and/or iteration.


Linearly implicit solver
************************
The debug options available for the linearly implicit solver are

+---------------------+------------------------------------------------------------------------------+
| Option              | Description                                                                  |
+=====================+==============================================================================+
| ``printmatrixinfo`` | Print information about the linear operator matrix after it has been built.  |
+---------------------+------------------------------------------------------------------------------+
| ``savematrix``      | Save the linear operator matrix using the PETSc MATLAB binary viewer.        |
+---------------------+------------------------------------------------------------------------------+
| ``saverhs``         | Save the right-hand-side vector to a ``.mat`` file.                          |
+---------------------+------------------------------------------------------------------------------+

Example usage:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.solver.setDebug(printmatrixinfo=True, savematrix=True, saverhs=True, timestep=2)

.. note::

   The ``iteration`` parameter of ``setDebug()`` has no effect when the linearly
   implicit solver is used.


Non-linear solver
*****************

+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| Option                    | Description                                                                                                               |
+===========================+===========================================================================================================================+
| ``printjacobianinfo``     | Print information about the jacobian matrix after it has been built.                                                      |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``rescaled``              | Save the rescaled jacobian matrix/residual vector (rescaled before solution to improve condition number).                 |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``savejacobian``          | Save the jacobian matrix using the PETSc MATLAB binary viewer.                                                            |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``savesolution``          | Save the solution vector :math:`\boldsymbol{x}_{i+1}^{(l+1)}-\boldsymbol{x}_i^{(l+1)}` to a ``.mat`` file.                |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``savenumericaljacobian`` | Approximate and save the jacobian matrix numerically. The matrix is saved using the PETSc MATLAB binary viewer.           |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``saveresidual``          | Save the residual vector :math:`\boldsymbol{F}(\boldsymbol{x})` to a ``.mat`` file.                                       |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+
| ``savesystem``            | Generate a regular DREAM output file with the data in the last time step populated from the most recent Newton iteration. |
+---------------------------+---------------------------------------------------------------------------------------------------------------------------+

Example usage:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.solver.setDebug(printjacobianinfo=True, savejacobian=True,
                      savenumericaljacobian=True, saveresidual=True,
                      savesystem=True, rescaled=True, timestep=1, iteration=4)


Class documentation
-------------------

.. autoclass:: DREAM.Settings.Solver.Solver
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__

