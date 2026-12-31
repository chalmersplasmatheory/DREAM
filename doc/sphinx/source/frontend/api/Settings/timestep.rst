.. _ds-timestep:

TimeStepper
===========
The time stepper module is responsible for advancing the system in time. Four
different time steppers are available, namely a fixed length stepper, an
error-estimating adaptive stepper, an adaptive stepper which estimates and
rescales the time step based on the current ionization time, and a stepper
which advances the system at a prescribed set of time points.

.. contents:: Page overview
   :local:
   :depth: 3


.. _ds-timestep-selecting:

Selecting a time stepper
------------------------
The time stepper mode is selected with ``setType()``. The example below
illustrates how to activate the (default) mode with constant time steps.

.. code-block:: python

   from DREAM import DREAMSettings
   from DREAM.Settings import TimeStepper

   ds = DREAMSettings()
   ds.timestep.setType(TimeStepper.TYPE_CONSTANT)
   ...  # further configuration


The supported time stepper types in the Python interface are:

+---------------------+----------------------------+-----------------------------------------------+
| Option              | Description                | Key settings / notes                          |
+=====================+============================+===============================================+
| ``TYPE_CONSTANT``   | Constant step length       | Requires ``tmax`` and exactly one of ``dt``   |
|                     |                            | or ``nt``. Supports ``setNumberOfSaveSteps()``|
+---------------------+----------------------------+-----------------------------------------------+
| ``TYPE_PRESCRIBED`` | Prescribed time points     | Requires ``times`` (1D array). Must start at  |
|                     |                            | 0 and be strictly increasing. ``tmax`` is     |
|                     |                            | taken from ``times[-1]``. Supports            |
|                     |                            | ``setNumberOfSaveSteps()``                    |
+---------------------+----------------------------+-----------------------------------------------+
| ``TYPE_ADAPTIVE``   | Error-based adaptive       | Requires ``tmax``. Uses tolerance settings.   |
|                     |                            | ``nt`` is not used.                           |
+---------------------+----------------------------+-----------------------------------------------+
| ``TYPE_IONIZATION`` | Ionization-based adaptive  | Activated via ``setIonization()``. Uses       |
|                     |                            | ``dt0/dtmax`` or automatic initial step.      |
|                     |                            | Output limiting via ``setMinSaveTimestep()``. |
+---------------------+----------------------------+-----------------------------------------------+

In the following sections, we describe how each mode can be configured.

.. note::

   ``TYPE_IONIZATION`` uses a custom interface, where the type is activated when
   calling the helper ``setIonization()``.



Constant step length
--------------------
The constant time stepper advances the system in time at a fixed rate
:math:`\Delta t` set by the user. The user always needs to specify the maximum
simulation time, :math:`t_{\rm max}`, but can choose to either specify the step
length :math:`\Delta t` or the number of steps to take, :math:`N_t`. The
options are set using the following code in the Python interface:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setTmax(1e-2)
   ds.timestep.setDt(5e-4)

   # or, alternatively...
   ds.timestep.setTmax(1e-2)
   ds.timestep.setNt(20)

.. note::

   The number of stored output time points can be reduced using
   ``setNumberOfSaveSteps()``; see :ref:`ds-timestep-savesteps`.

Prescribed time points
----------------------
The prescribed time stepper advances the system in time according to a user
provided array of time points

.. math::

   t_0, t_1, \ldots, t_{N},

where :math:`t_0=0` and :math:`t_{k} > t_{k-1}`. The stepper advances from
:math:`t_{k-1}` to :math:`t_k` at each time step. The final simulation time
is given by :math:`t_{\rm max}=t_{N}`.

Call ``setTimes()`` with a one-dimensional array of finite, strictly increasing
times starting at zero. This selects the prescribed time stepper and replaces
any previous ``dt`` or ``nt`` setting.

.. code-block:: python

   import numpy as np
   from DREAM import DREAMSettings

   ds = DREAMSettings()
   ...
   times = np.array([0.0, 1e-6, 2e-6, 5e-6, 1e-5])
   ds.timestep.setTimes(times)

This mode is useful when you want to enforce output and solver time points at
specific times (for example to align with external data sampling or to help resolve
rapid initial transients).

The progress bar shows the fraction of simulation time completed, the step
number, the time reached and the step length. With ``ds.solver.setVerbose(True)``,
DREAM prints the target time and step length before each solver iteration
sequence instead.

.. note::

   The final time is set by the last entry in ``times``. If ``tmax`` is set
   separately, it must match ``times[-1]``.

.. note::

   For a grid of :math:`N+1` points, ``setNumberOfSaveSteps()`` accepts
   values from 0 to :math:`N`. Zero saves all steps. The initial state is
   always saved in addition to the selected steps.

.. _ds-timestep-savesteps:

Reducing number of saved steps
------------------------------
By default, every time step taken is saved to the output file. For long
simulations this may require significant memory and disk space. To reduce the
output size, DREAM can be instructed to only store a limited number of time
steps in the final output file. This is achieved using the
``setNumberOfSaveSteps()`` method:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setNumberOfSaveSteps(1000)

For the constant and prescribed time steppers, this causes DREAM to select
approximately evenly spaced steps (in step index, not evenly distributed in time)
from the internally taken steps to store in the output. The solution is unaffected
by this downsampling: the full time resolution is still used for evolving the
system in time, and only the output contains fewer stored time slices.



Error-based adaptive step length
--------------------------------
The adaptive time stepper chooses the time step automatically, so that the
error caused by the finite time step stays within a tolerance set by the user.
It takes short steps where the solution changes quickly, e.g. during a thermal
quench, and long steps where it changes slowly.

How it works
************
DREAM advances the solution in time with the backward Euler method, which is
first order in time. The error made when advancing the solution from :math:`t`
to :math:`t+\Delta t` (an *interval* of length :math:`\Delta t`, the *time
step*) cannot be computed directly, but it can be estimated by advancing the
solution in two different ways (*step doubling*):

1. Starting from the solution at time :math:`t`, take two half steps of length
   :math:`\Delta t/2` to reach :math:`t+\Delta t`.
2. Starting again from time :math:`t`, take a single step of length
   :math:`\Delta t`.
3. The difference between the two solutions at :math:`t+\Delta t` is an
   estimate of the error of the two half steps (which is about half the error
   of the single step).

This is called a *check*. If the estimated error is within the tolerance for
every checked unknown, the interval is *accepted* and the simulation continues
from :math:`t+\Delta t`. Otherwise it is *rejected*, and it is retried from
:math:`t` with a shorter time step. An interval in which the solver fails to
converge is also retried with a shorter time step.

Since the leading errors of the two solutions at :math:`t+\Delta t` are
related in a known way, they can be combined into a second-order solution
(Richardson extrapolation). By default, this combined solution is the one kept
(see :ref:`ds-timestep-adaptive-accept` below).

After each check, the next time step is chosen from the estimated error: it is
increased when the error is well below the tolerance, and decreased when the
error is close to or above it.

Each check costs three solves of the equation system (two half steps and one
full step) instead of one. In return, the time step follows the evolution of the
plasma, and the solution kept is more accurate than that of a single step.

.. note::

   Some models keep information from one time step to the next which is not yet
   restored when an interval is retried. The adaptive time stepper therefore
   stops with an error if it is used together with shattered pellet injection,
   the adaptive MHD-like transport, the adaptive hyperresistivity, prescribed
   distribution functions, or the frozen current mode.

.. note::

   With the linearly implicit solver and the analytic hot-tail generation, the
   time step can be reduced repeatedly while ``n_re`` is formed from zero,
   down to the minimum time step, where the simulation stops. This does not
   happen with the non-linear solver.

Basic usage
***********

.. code-block:: python

   import DREAM.Settings.TimeStepper as TimeStepper

   ds = DREAMSettings()
   ...
   ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
   ds.timestep.setTmax(1e-2)
   ds.timestep.setDt(1e-6)          # First time step attempted
   ds.timestep.setRelTol(1e-2)      # Relative tolerance (default: 1e-2)

The first time step only needs to be roughly right, since the time step is
adjusted after every check. With ``ds.timestep.setVerbose(True)``, the outcome
of every check is printed.

Tolerances
**********
For each checked unknown :math:`x`, the estimated error :math:`\delta x` must
satisfy

.. math::

   \|\delta x\| \le \epsilon_{\rm abs} + \epsilon_{\rm rel}\|x\|,

where :math:`\|\cdot\|` combines all grid points (2-norm), :math:`x` is the
solution after the single step, and :math:`\epsilon_{\rm abs}` and
:math:`\epsilon_{\rm rel}` are the absolute and relative tolerances.

- The *relative tolerance* :math:`\epsilon_{\rm rel}` sets the accuracy compared
  with the size of the unknown. A smaller value gives shorter time steps, a more
  accurate solution and a slower simulation.
- The *absolute tolerance* :math:`\epsilon_{\rm abs}` matters for unknowns which
  can be zero or very small, such as the runaway electron density before any
  runaways have been generated. Without it, the time step would be chosen to
  resolve such a small unknown relative to its own size, which can make the time
  step very short. It should be set to a value which is negligible for the
  simulation.

By default, all unknowns are checked with the same relative tolerance, except
the particle source ``S_particle``, which is not checked. The default absolute
tolerances are zero, apart from :math:`10^{-10}\,{\rm m}^{-3}` for ``n_re`` and
``f_re`` and :math:`ec` times that for ``j_re`` (raised as described below),
which are negligible in any simulation. An absolute tolerance should therefore
be set for unknowns which can be zero or very small. The tolerances can be set
separately for each unknown, and the check of an unknown can be disabled, so
that it does not affect the time step. For example, to let only the error in
:math:`n_{\rm re}` control the time step:

.. code-block:: python

   ds.timestep.tolerance.disable()
   ds.timestep.tolerance.set('n_re', abstol=1e10, reltol=1e-3)   # abstol in m^-3

``setRelTol()`` sets the relative tolerance of all unknowns and removes the
tolerances set for individual unknowns, so it should be called before
``tolerance.set()``. These tolerances only control the time step; the
convergence of the solver in each time step is set by ``ds.solver.tolerance``.
If no unknown is checked, the simulation stops with an error, since the time
step would then not be controlled.

DREAM adjusts the tolerances in two cases, and prints a message when it does:

- The error estimate is the difference between two solutions of the non-linear
  solver, which are themselves only accurate to within the tolerances of the
  solver (``ds.solver.tolerance``). With the non-linear solver, the absolute
  tolerance of each checked unknown is therefore raised to at least 10 times
  that of the solver. A warning is printed if a relative tolerance is less than
  10 times that of the solver, or if an unknown only has an absolute tolerance.
- The absolute tolerances of the current densities ``j_re`` and ``j_hot`` are
  raised to at least :math:`ec` times those of the densities ``n_re`` and
  ``n_hot``, i.e. the current carried by a negligible density at the speed of
  light.

.. _ds-timestep-adaptive-accept:

Solution kept after a check
***************************
After an accepted check, the stepper keeps one of the following solutions,
selected with ``ds.timestep.setAccept()``:

- ``TimeStepper.ACCEPT_EXTRAPOLATED`` (default): the extrapolated solution
  :math:`x = x_{\rm half} + \theta\left(x_{\rm half} - x_{\rm full}\right)`,
  described below.
- ``TimeStepper.ACCEPT_HALF_STEPS``: the solution after the two half steps,
  :math:`x_{\rm half}`.
- ``TimeStepper.ACCEPT_FULL_STEP``: the solution after the single step,
  :math:`x_{\rm full}`.

The time step is controlled by the same error estimate in all three cases, so
the error of each interval is about the tolerance for the half-step solution,
about twice that for the single step, and usually much smaller for the
extrapolated solution. With ``ACCEPT_HALF_STEPS`` and
``ACCEPT_EXTRAPOLATED``, the equation terms and derived quantities (e.g. runaway
rates) are recomputed for the solution kept, so the quantities saved under
``other`` correspond to it.

Extrapolated solution
^^^^^^^^^^^^^^^^^^^^^
For :math:`\theta=1`, the leading errors of the two solutions cancel, and the
solution is second order in :math:`\Delta t` instead of first order. The factor
is reduced where needed to keep the solution physical:

- **Positivity.** :math:`\theta` is reduced below 1 if the correction would make
  a density, temperature, energy or distribution function drop below a tenth of
  its value in :math:`x_{\rm half}`, down to :math:`\theta=0` (the solution
  after the two half steps). A single factor is used for all unknowns, so that
  linear relations between them, such as particle conservation, still hold.
- **Negligible elements** of these quantities do not limit :math:`\theta` and
  keep their value in :math:`x_{\rm half}`:

  - elements smaller than :math:`10^{-10}` times the largest element of the same
    quantity (of the same ion species, for ion densities and energies), such as
    trace charge states or the far tail of a distribution function;
  - elements of fluid quantities that are not larger than the absolute tolerance
    of the quantity, such as a runaway density that has not formed yet. The
    absolute tolerance is not used for distribution functions: it bounds the
    error over all cells, and many cells below it can together hold a
    significant part of the density.

  Linear relations then hold to within the corrections of these elements, which
  are bounded by the relative floor and the absolute tolerances. The same rules
  apply to the other unknowns, such as the electric field and the current
  densities, but these do not limit :math:`\theta`. The absolute tolerance used
  for ``j_re`` and ``j_hot`` is at least :math:`ec` times that of ``n_re`` and
  ``n_hot``, so that e.g. :math:`j_{\rm re} = ec\,n_{\rm re}` holds also where
  ``n_re`` is negligible.
- **Non-linear relations** between the unknowns (e.g.
  :math:`W_{\rm cold} = 3n_{\rm cold}T_{\rm cold}/2`) hold only to within the
  error of the step.
- **Models** which keep information for each interval can prevent the
  extrapolation (:math:`\theta=0`), e.g. when they switch at a different time in
  the single step than in the two half steps.

The extrapolation is only more accurate when the solution changes smoothly in
time. With sources that switch on or off abruptly, for example at a threshold,
it can be less accurate than the single step when the tolerance is loose. The
factor of each interval, and what limited it, are saved in the
:ref:`time step information <ds-timestep-adaptive-info>`.

Other options
*************

.. code-block:: python

   ds.timestep.setDtMax(1e-4)            # Longest time step allowed (0 = no limit)
   ds.timestep.setDtMin(1e-10)           # Shortest time step allowed (0 = no limit)
   ds.timestep.setMinSaveTimestep(1e-5)  # Shortest time between saved solutions (0 = save all)
   ds.timestep.setCheckInterval(0)       # Unchecked intervals after each check (default 0)

- **Maximum time step:** limits the time step, e.g. to resolve a time variation
  which the checked unknowns do not capture.
- **Minimum time step:** if an interval of this length is rejected or the
  solver fails in it, the simulation stops. Without a minimum, a tolerance
  which cannot be reached (e.g. one below the round-off error) makes the time
  step shrink until the time can no longer advance, which also stops the
  simulation, but only after many short intervals.
- **Saved solutions:** by default, the solution after every accepted interval
  is saved. The output is kept in memory until the end of the simulation, so
  for long simulations it can be useful to save fewer: with
  ``setMinSaveTimestep()``, a solution is only saved if at least the given time
  has passed since the previous saved one. This does not change the solution.
  The final solution is always saved, also when a terminate function
  (``setTerminationFunction()``) stops the simulation. The terminate function
  is evaluated once for each accepted interval, and not for the half steps or
  the single step of a check.
- **Unchecked intervals:** with ``setCheckInterval(N)``, each checked interval
  is followed by :math:`N` unchecked intervals with the time step chosen at the
  last check, each costing one solve. These are first-order steps without an
  error check, so they are less accurate than checked intervals, and a sudden
  change between two checks is only detected at the next check. An interval
  which is retried after a rejected check or a solver failure is always
  checked.

Details of the time-step control
********************************
The error :math:`\epsilon` of a check is the largest ratio of the estimated
error to its tolerance over the checked unknowns, so a check is accepted if
:math:`\epsilon \le 1`. The estimated error of a backward Euler step grows as
:math:`\Delta t^2`, so the time step that would give :math:`\epsilon = 1` is
:math:`\Delta t/\sqrt{\epsilon}`. After a rejected check, and after the first
accepted one, the next time step is therefore

.. math::

   \Delta t_{\rm new} = S\,\frac{\Delta t}{\sqrt{\epsilon_n}},

with the safety factor :math:`S=0.9`. After later accepted checks, the error
:math:`\epsilon_{n-1}` of the previous accepted check is also used:

.. math::

   \Delta t_{\rm new} = S\,\Delta t\,\frac{\epsilon_{n-1}^{0.2}}{\epsilon_n^{0.35}}.

The time step then responds more weakly to the error of a single check, and is
reduced further when the error grows from one check to the next. This avoids
repeated cycles of increasing the time step and rejecting the next check, e.g.
when the time step is limited by the numerical stability of a term rather than
by its accuracy. :math:`\epsilon_{n-1}` is taken to be at least
:math:`10^{-4}`, which limits how strongly a very small previous error reduces
the next time step. In addition:

- The time step changes by at most a factor 5 up or down per check, and is not
  increased directly after a rejected check or a solver failure.
- If the solver fails, the interval is retried with a 5 times shorter time step,
  and the length of the failed interval (also when the solver failed in one of
  its half steps) becomes an upper limit: the time step may grow at most to the
  geometric mean of the last accepted time step and this limit, and not at all
  if the limit is less than 1.5 times the last accepted time step. The limit is
  kept fixed for 20 accepted checks, then grows by 2% per accepted check, and is
  removed after 100 accepted checks. If the solver fails more than 5 times
  before an interval is accepted, the simulation stops.

.. _ds-timestep-adaptive-info:

Time step information
*********************
By default, the adaptive time stepper saves information about every interval
it takes to the output file, including rejected intervals and intervals where
the solver failed: the start time and time step, the outcome, the largest
error relative to its tolerance, the unknown with that error and the position
(radius, momentum cell, ion charge state) of its element with the largest
difference between the two solutions, what set the next time step, and, when
the extrapolated solution is kept, the factor :math:`\theta` and the element
which limited it. This shows which quantity, and so which process, limits the
time step. Every interval is recorded, also those whose solution is not saved
because of ``setMinSaveTimestep()``, and the record is written at the end of
the simulation, also when it stops with an error. It is turned off with

.. code-block:: python

   ds.timestep.setSaveInfo(False)

In the output, it is available as ``do.timestepper`` (``timestepper`` in the
interactive CLI ``py/cli/cli.py``), see :ref:`do-timestepperinfo`:

.. code-block:: python

   do.timestepper                 # Summary
   do.timestepper.plot()          # Time step, rejected intervals, error and theta
   do.timestepper.plot(x='logtime', tmax=1e-4)

Ionization-based adaptive step length
-------------------------------------
Instabilities in DREAM primarily arise when the non-linear system of equations
is evolved with too large time steps, so that the initial guess of Newton's
method (which is that the solution is the same as in the previous time step) is
too far from the true solution. These instabilities are therefore caused by
physical processes which cause significant variation on time scales shorter than
the resolved time scale.

One of the shortest time scales usually encountered in DREAM is that of the
ionization of neutral and partially ionized atoms. As greater fractions of the
plasma becomes ionized, however, the ionization time scale increases by several
orders of magnitude. Therefore, if a simulation is started with a time step
that respects the early ionization time scale, it is likely that after a while,
the time step is much smaller than necessary, causing the simulation to take
unnecessarily long time.

With the ionization-based adaptive time stepper, we continuously update the time
step length :math:`\Delta t` as the ionization time scale evolves, by estimating
the current ionization time scale from the variation in the cold electron
density:

.. math::

   \frac{1}{\tau_{\rm ioniz}} \approx \frac{1}{n_{\rm cold}^{(k-1)}}\frac{n_{\rm cold}^{(k)}-n_{\rm cold}^{(k-1)}}{\Delta t}

The user then provides the initial time step :math:`\Delta t_0` at :math:`t=0`,
after which the time stepper automatically rescales the time step throughout the
simulation. A maximum time step can also be selected, since eventually other
physical time scales will be shorter than the ionization time scale, making a
constant time step suitable.

The time stepper can be instructed to automatically determine the first time
step. This is achieved by taking a first very short time step, after which the
ionization time scale can be estimated. Since the required time step length will
depend also on the numerics (e.g. a kinetic simulation could require higher time
resolution than a fluid simulation, since the ionization could induces "greater"
variations in the distribution function), a safety factor can be used to adjust
how the initial time step is determined.

Options
*******
To use the ionization-based adaptive time stepper, one should call the
``setIonization()`` method on the time stepper object. If the user manually
specifies the initial time step length, the method takes the following
arguments:

+------------+----------------------------+
| Option     | Description                |
+============+============================+
| ``dt0``    | Initial time step.         |
+------------+----------------------------+
| ``dtmax``  | Maximum time step allowed. |
+------------+----------------------------+
| ``tmax``   | Final time of simulation.  |
+------------+----------------------------+

If the time stepper should automatically determine the initial time step, the
method takes the following arguments (should be given as keyword arguments):

+-------------------+------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------+
| Option            | Default value                | Description                                                                                                                                                |
+===================+==============================+============================================================================================================================================================+
| ``automaticstep`` | :math:`10^{-12}\,\mathrm{s}` | Time step used first to estimate the initial ionization time scale.                                                                                        |
+-------------------+------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``dtmax``         | None                         | Maximum time step allowed.                                                                                                                                 |
+-------------------+------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``safetyfactor``  | 50                           | Factor giving the relation between the ionization time scale and initial time step. ``dt = dt0 / safetyfactor``, where ``dt0`` is the estimated time step. |
+-------------------+------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``tmax``          | Final time of simulation.    | Final time of simulation.                                                                                                                                  |
+-------------------+------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------+

In situations where material is added to the plasma at :math:`t\neq0`, which
usually is the case in simulations with SPI or MGI where the gas is injected
from the edge, this approach of rescaling the timesteps based on the initial
ionization timescale can lead to extremely short timesteps as the electron
density is suddenly increased. Instead, one could choose to update timesteps
according to:

.. math::

    \Delta t = {\rm min}(\Delta t_{\rm max}, \alpha \tau_{\rm ioniz}),

where :math:`\alpha` is factor between 0 and 1 provided by the user. If the
the time stepper should update the timesteps according to this method, the
method takes the following arguments:

+-------------+------------------------------+
| Option      | Description                  |
+=============+==============================+
| ``dt0``     | Initial time step.           |
+-------------+------------------------------+
| ``dtmax``   | Maximum time step allowed.   |
+-------------+------------------------------+
| ``alpha``   | Ionization timescale factor. |
+-------------+------------------------------+
| ``tmax``    | Final time of simulation.    |
+-------------+------------------------------+


Limit number of saved steps
***************************
The number of time steps which are saved to the output file can also be limited
with the ionization-based adaptive time stepper. However, since the total number
of time steps taken is not known until the simulation is completed, the limit is
based on a minimum requested time resolution instead of a maximum number of
saved steps. The user thus specifies the minimum time duration
:math:`\Delta t_{\mathrm{save}}` between two saved time steps. This is done
using the ``setMinSaveTimestep()`` function:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(dt0=1e-10, dtmax=1e-5, tmax=0.003)
   ds.timestep.setMinSaveTimestep(1e-6)

Examples
********
To manually specify the initial time step, the following call can be made:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(dt0=1e-10, dtmax=1e-5, tmax=0.003)

Alternatively, ``tmax`` can be set separately:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(dt0=1e-10, dtmax=1e-5)
   ds.timestep.setTmax(0.003)

If the time stepper should automatically determine the initial time step, the
following call can be made:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(dtmax=1e-5, tmax=0.003)

Alternatively, if you want to explicitly set the time step used to determine the
ionization time scale, or if you want to change the safety factor used to relate
the ionization time scale to the initial time step, you can make the call:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(automaticstep=1e-12, safetyfactor=50, dtmax=1e-5, tmax=0.003)

To make the time step directly proportional to the estimated ionization time
scale, just provide an additional scaling factor ``alpha`` (between 0 and 1):

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setIonization(dt0=1e-10, dtmax=1e-5, tmax=0.003, alpha=1e-2)

.. note::

   Appropriate values to use for the scaling factor ``alpha`` may vary from
   simulation to simulation. We have found that fluid SPI simulations typically
   work well with ``alpha`` :math:`\leq 10^{-2}`.

Class documentation
-------------------

.. autoclass:: DREAM.Settings.TimeStepper.TimeStepper
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__
