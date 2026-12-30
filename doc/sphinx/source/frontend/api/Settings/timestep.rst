.. _ds-timestep:

TimeStepper
===========
The time stepper module is responsible for advancing the system in time. Four
different time steppers are available, namely a fixed length stepper, a simple
error estimating adaptive stepper, an adaptive stepper which estimates and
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
A simple adaptive time stepper has been implemented for DREAM. Since DREAM
uses a backward Euler method for time stepping, the adaptive scheme uses basic
two-point time step refinement to estimate the current error in the solution.
The scheme consists of the following steps:

1. Evaluate the solution :math:`\boldsymbol{x}(t+\Delta t)` from :math:`\boldsymbol{x}(t)`
2. Evaluate the solution :math:`\boldsymbol{x}(t+\Delta t/2)` from :math:`\boldsymbol{x}(t)`,
   and then the solution :math:`\boldsymbol{x}(t+\Delta t)` from :math:`\boldsymbol{x}(t+\Delta t/2)`.
3. Estimate the error in each unknown quantity from the difference between the
   two solutions for :math:`t+\Delta t` obtained in steps 1 and 2.
4. If the errors in all monitored unknown quantities are acceptably low, the
   solution is accepted and the optimal time step length for the next step is
   estimated. If the error in one or more of the monitored quantities is too
   large, however, a new optimal time step is estimated based on the error and
   the scheme is repeated for the same time :math:`t` from step 1 above.

.. warning::

   The adaptive time stepper is currently considered too unstable to be used
   in simulations.

.. todo::

   Provide more details about the adaptive time stepper scheme.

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

Termination conditions
----------------------
With any time stepper, the simulation can be stopped before ``tmax`` once an
unknown crosses a threshold. The condition is checked after each accepted time
step, and the step at which the simulation stops is always saved to the output.
If several conditions are given, the simulation stops when any of them is met.
Only unknowns of the equation system can be used, not other quantities (such
as ``I_re``).

.. code-block:: python

   ds = DREAMSettings()
   ...
   # Stop when the runaway density exceeds 1e17 m^-3 anywhere
   ds.timestep.addTerminationCondition('n_re', above=1e17)
   # Stop when T_cold is below 10 eV everywhere
   ds.timestep.addTerminationCondition('T_cold', below=10, measure='max')
   # Stop when T_cold is below 10 eV in the innermost radial cell
   ds.timestep.addTerminationCondition('T_cold', below=10, index=0)
   # Stop when the volume-averaged T_cold is below 10 eV, but not before 1 ms
   ds.timestep.addTerminationCondition('T_cold', below=10, measure='mean', tmin=1e-3)

The ``measure`` keyword sets which value of the unknown is compared to the
threshold: the largest element (``'max'``), the smallest element (``'min'``) or
the volume average (``'mean'``), weighted with the cell volumes in the same way
as ``integral()`` in the output. By default, ``'max'`` is used with ``above``
and ``'min'`` with ``below``, so that the simulation stops when any element
crosses the threshold. The volume average can be used for scalar quantities and
quantities with one value per radial cell. With ``index``, a single element is
compared; for quantities with several values per radial cell, such as ``n_i``,
the index runs over the elements in the order they are stored. A condition is
not checked before its ``tmin``, which is useful when the unknown starts on the
wrong side of the threshold.

For conditions which cannot be written as thresholds, a Python function can be
given with ``setTerminationFunction()`` when DREAM is run as a Python library
(``dreampyface``). The function takes the simulation object and returns
``True`` to stop. It is called after each accepted time step, also when not all
steps are saved, so it should read the solution of the step just taken with
``getCurrentData()``:

.. code-block:: python

   def terminate(sim):
       T = sim.unknowns.getCurrentData('T_cold')['x']
       return sim.getCurrentTime() > 1e-3 and T.max() < 10

   ds.timestep.setTerminationFunction(terminate)

``getData()`` instead returns the saved steps only, and ``getCurrentTime()``
returns the time of the step just taken. The step at which the function stops
the simulation is always saved.

When a new simulation continues from the output of a previous one, through
``DREAMSettings(ds)`` (or ``DREAMSettings`` with a settings dictionary and
``chain=True``, the default), the termination conditions and the Python
termination function are removed, since the previous simulation usually stopped
because a condition was met. Pass ``keepterminate=True`` to keep them; ``tmin``
is then counted from the start of the new simulation. Copies made with
``chain=False`` keep them, and so do the settings in a ``DREAMOutput`` object,
which show the conditions the simulation was run with.

Class documentation
-------------------

.. autoclass:: DREAM.Settings.TimeStepper.TimeStepper
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__
