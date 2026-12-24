.. _ds-timestep:

TimeStepper
===========
The time stepper module is responsible for advancing the system in time. Three
different time steppers are available, namely a fixed length stepper, an
error-estimating adaptive stepper, and an adaptive stepper which estimates and
rescales the time step based on the current ionization time.

.. contents:: Page overview
   :local:
   :depth: 3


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


Reducing number of saved steps
******************************
By default, every time step taken is saved to the output file. For long
simulations with fine time resolution this may however require a significant
amount of memory and disk space. To reduce the amount of space needed, the
constant time stepper can instructed to only store a certain number of time
steps in the final output file. This is achieved using the
``setNumberOfSaveSteps()`` method as follows:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.timestep.setNt(6000)
   ds.timestep.setNumberOfSaveSteps(1000)

This will cause the DREAM output file to only contain every 6th time step
taken by the solver. Note that the solutions are unaffected by this
downsampling---the finer time resolution is still used for evolving the
system in time---and the only effect is that the output file contains fewer
of the time steps actually taken.

Error-based adaptive step length
--------------------------------
The adaptive time stepper chooses the time step automatically, so that the
error caused by the finite time step stays within a tolerance set by the user.
It takes short steps where the solution changes quickly, e.g. during a thermal
quench, and long steps where it changes slowly.

How it works
************
DREAM advances the solution in time with the backward Euler method, which is
first order in time. The error made in one time step cannot be computed
directly, but it can be estimated by taking the same step in two different ways
(*step doubling*):

1. Starting from the solution at time :math:`t`, take two steps of length
   :math:`\Delta t/2` to reach :math:`t+\Delta t`.
2. Starting again from time :math:`t`, take a single step of length
   :math:`\Delta t`.
3. The difference between the two solutions at :math:`t+\Delta t` is an
   estimate of the error of the single step.

If the estimated error is within the tolerance for every checked unknown, the
step is *accepted* and the simulation continues from :math:`t+\Delta t`.
Otherwise the step is *rejected*, and it is retried from :math:`t` with a
shorter time step. A step for which the solver fails to converge is also retried
with a shorter time step.

Since the leading errors of the two solutions at :math:`t+\Delta t` are
related in a known way, they can be combined into a second-order solution
(Richardson extrapolation). By default, this combined solution is the one kept (see
:ref:`ds-timestep-adaptive-accept` below).

After each check, the next time step is chosen from the estimated error: it is
increased when the error is well below the tolerance, and decreased when the
error is close to or above it.

Each check costs three solves of the equation system (two half steps and one
full step) instead of one. In return, the time step follows the evolution of the
plasma, and the solution kept is more accurate than that of a single step.

.. note::

   Some models keep information from one time step to the next which is not yet
   restored when a step is retried. The adaptive time stepper therefore stops
   with an error if it is used together with shattered pellet injection, the
   adaptive MHD-like transport, the adaptive hyperresistivity, prescribed
   distribution functions, the frozen current mode, or the analytic hot-tail
   generation.

Basic usage
***********

.. code-block:: python

   import DREAM.Settings.TimeStepper as TimeStepper

   ds = DREAMSettings()
   ...
   ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
   ds.timestep.setTmax(1e-2)
   ds.timestep.setDt(1e-6)          # Length of the first step attempted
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

where :math:`\|\cdot\|` combines all grid points (2-norm), and
:math:`\epsilon_{\rm abs}` and :math:`\epsilon_{\rm rel}` are the absolute and
relative tolerances.

- The *relative tolerance* :math:`\epsilon_{\rm rel}` sets the accuracy compared
  with the size of the unknown. A smaller value gives shorter time steps, a more
  accurate solution and a slower simulation.
- The *absolute tolerance* :math:`\epsilon_{\rm abs}` matters for unknowns which
  can be zero or very small, such as the runaway electron density before any
  runaways have been generated. Without it, the time step would be chosen to
  resolve such a small unknown relative to its own size, which can make the time
  step very short. It should be set to a value which is negligible for the
  simulation.

The tolerances can be set separately for each unknown, and the unknowns which
control the time step can be chosen. By default, all unknowns are checked with
the same relative tolerance. For example, to let only the error in
:math:`n_{\rm re}` control the time step:

.. code-block:: python

   ds.timestep.tolerance.disable()
   ds.timestep.tolerance.disable(['j_re', 'f_re'])    # have default absolute tolerances
   ds.timestep.tolerance.set('n_re', abstol=1e10, reltol=1e-3)   # abstol in m^-3

The unknowns ``n_re``, ``j_re`` and ``f_re`` have default absolute tolerances,
which are kept by ``disable()`` without arguments.

Unknowns which are small compared with the rest of the solution can control the
time step even when their error does not matter. In particular, when the
hot-electron distribution function covers the thermal bulk, ``n_cold`` and
``W_cold`` are small differences between the total free-electron density (and
energy) and those of the distribution function, and they can then require very
short time steps. Their check can be switched off with
``ds.timestep.tolerance.disable(['n_cold', 'W_cold'])``.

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

- ``TimeStepper.ACCEPT_EXTRAPOLATED`` (default): the combination of the two
  solutions,

  .. math::

     x = x_{\rm half} + \theta\left(x_{\rm half} - x_{\rm full}\right),

  where :math:`x_{\rm half}` is the solution after the two half steps and
  :math:`x_{\rm full}` that after the single step. For :math:`\theta=1`, the
  leading errors cancel, and the solution is second order in :math:`\Delta t`
  instead of first order.
- ``TimeStepper.ACCEPT_HALF_STEPS``: the solution after the two half steps,
  :math:`x_{\rm half}`.
- ``TimeStepper.ACCEPT_FULL_STEP``: the solution after the single step,
  :math:`x_{\rm full}`.

The time step is controlled by the estimated error of the single step in all
three cases. The error of the solution kept with ``ACCEPT_HALF_STEPS`` or
``ACCEPT_EXTRAPOLATED`` is therefore usually smaller than the tolerance.

The factor :math:`\theta` is reduced below 1 where the correction would make a
density, temperature, energy or distribution function drop below a tenth of its
value in :math:`x_{\rm half}`. A single factor is used for all unknowns, so
that linear relations between them, such as particle conservation, still hold.
Elements smaller than :math:`10^{-10}` times the largest element of the same
quantity (of the same ion species, for ion densities and energies), such as
trace charge states or the far tail of a distribution function, do not limit
:math:`\theta` and keep their value in :math:`x_{\rm half}`. The same applies to
elements of fluid quantities that are not larger than the absolute tolerance of
the quantity, such as a runaway density that has not formed yet. The absolute
tolerance is not used in this way for distribution functions: it bounds the norm
of the error over all cells, which says little about whether a single cell is
negligible, and many cells below it can together hold a significant part of the
density. Linear relations then hold to within the corrections of these
elements, typically to :math:`10^{-9}` or better relative to the conserved
quantity. Larger elements can still reduce :math:`\theta`, down to
:math:`\theta=0` (the solution after the two half steps). Non-linear relations
between the unknowns (e.g.
:math:`W_{\rm cold} = 3n_{\rm cold}T_{\rm cold}/2`) hold only to within the
error of the step.

The combination is only more accurate when the solution changes smoothly in
time. With sources that switch on or off abruptly, for example at a threshold,
it can be less accurate than the single step when the tolerance is loose.

With ``ACCEPT_HALF_STEPS`` and ``ACCEPT_EXTRAPOLATED``, the equation terms and
derived quantities (e.g. runaway rates) are recomputed for the solution kept,
so the quantities saved under ``other`` correspond to it.

Other options
*************

.. code-block:: python

   ds.timestep.setDtMax(1e-4)            # Longest time step allowed (0 = no limit)
   ds.timestep.setDtMin(1e-10)           # Shortest time step allowed (0 = no limit)
   ds.timestep.setMinSaveTimestep(1e-5)  # Shortest time between saved steps (0 = save all)
   ds.timestep.setCheckInterval(0)       # Unchecked steps after each check (default 0)

- **Maximum time step:** limits the time step, e.g. to resolve a time variation
  which the checked unknowns do not capture.
- **Minimum time step:** if a step of this length is rejected or fails, the
  simulation stops. Without a minimum, a tolerance which cannot be reached (e.g.
  one below the round-off error) makes the time step shrink until the time can
  no longer advance, which also stops the simulation, but only after many short
  steps.
- **Saved steps:** by default, every accepted step is saved. The output is kept
  in memory until the end of the simulation, so for long simulations it can be
  useful to save fewer steps: with ``setMinSaveTimestep()``, a step is only saved
  if at least the given time has passed since the previous saved step. The final
  step is always saved, also when a terminate function stops the simulation.
  This does not change the solution.
- **Unchecked steps:** with ``setCheckInterval(N)``, each check is followed by
  :math:`N` normal steps with the most recent time step, each costing one solve.
  These are first-order steps without an error check, so they are less
  accurate than checked steps, and a sudden change between two checks is only
  detected at the next check.

Details of the time-step control
********************************
The time step is chosen by a PI controller (Gustafsson; Hairer & Wanner,
*Solving Ordinary Differential Equations II*, Sec. IV.2). After an accepted
check with the relative error :math:`\epsilon_n` (the largest ratio of the
estimated error to its tolerance over the checked unknowns), the next time step
is

.. math::

   \Delta t_{\rm new} = S\,\Delta t\,\frac{\epsilon_{n-1}^{0.4/2}}{\epsilon_n^{0.7/2}},

where :math:`\epsilon_{n-1}` is the error of the previous accepted check (at
least :math:`10^{-4}`) and the exponents are divided by 2 since the estimated
error of backward Euler grows as :math:`\Delta t^2`. The previous error damps
the changes of the time step, and so the cycles of increased and rejected steps
near the stability limit of an explicit term. After a rejected check (and the
first accepted one), :math:`\Delta t_{\rm new} = S\Delta t/\sqrt{\epsilon_n}`.
Here :math:`S=0.9` is a safety factor. In addition:

- The time step changes by at most a factor 5 up or down per check, and is not
  increased directly after a rejected step.
- If the solver fails, the step is retried with a 5 times shorter time step, and
  the length of the failed interval (the whole checked step, also when one of
  its half steps failed) becomes an upper limit: the time step may grow at most
  to the geometric mean of the last accepted step and this limit. The limit is
  kept fixed for 20 accepted checks, then grows by 2% per accepted check, and is
  removed after 100 accepted checks. If the solver fails more than 5 times
  before a step is accepted, the simulation stops.

Time step information
*********************
By default, the adaptive time stepper saves information about every interval
it takes to the output file, including rejected intervals and intervals where
the solver failed: the start time and time step, the outcome, the largest
error relative to its tolerance, the unknown with that error (with the radius
and, e.g., the ion charge state of its element with the largest change), and
what set the next time step. This shows which quantity, and so which process,
limits the time step. It is written once at the end of the simulation, so it
also includes the steps which are not saved because of
``setMinSaveTimestep()``. It is turned off with

.. code-block:: python

   ds.timestep.setSaveInfo(False)

In the output, it is available as ``do.timestepper`` (``timestepper`` in the
interactive CLI ``py/cli/cli.py``), see :ref:`do-timestepperinfo`:

.. code-block:: python

   do.timestepper                 # Summary
   do.timestepper.plot()          # Time step, rejected steps and error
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
