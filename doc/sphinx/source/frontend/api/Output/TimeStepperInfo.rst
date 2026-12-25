.. _do-timestepperinfo:

TimeStepperInfo
===============
The ``TimeStepperInfo`` class holds the information about the intervals taken
by the adaptive time stepper (see :ref:`ds-timestep-adaptive-info`), available
as ``do.timestepper`` in a :ref:`DREAMOutput` object. Each array has one element
per interval taken, in order, including rejected intervals and intervals
where the solver failed:

- ``t``, ``dt``: start time and time step of the interval.
- ``dt_next``: time step chosen for the next interval.
- ``outcome``: 0 = accepted without an error check, 1 = accepted,
  2 = rejected, 3 = the solver failed.
- ``error``: largest error relative to its tolerance (-1 if not checked).
- ``unknown``: index, in ``nontrivials``, of the unknown with the largest
  error (-1 if none).
- ``ir``, ``multiple``: radial index (-1 for scalar unknowns) and multiple of
  the element of that unknown with the largest difference between the two
  solutions of the check. The multiple is, e.g., the index over the charge
  states of all ion species for ``n_i``, and the ion species for ``N_i`` and
  ``W_i``. ``getQuantityName()`` converts it to the
  ion name and charge state.
- ``cell``: for a distribution function, the momentum cell of that element on
  the momentum grid of its radius (-1 otherwise). ``getMomentum()`` converts
  it to the momentum coordinates of the cell.
- ``limit``: what set the next time step (see
  ``DREAM.Output.TimeStepperInfo.LIMIT_NAMES``).
- ``theta``: factor of the extrapolated solution kept after the interval (see
  :ref:`ds-timestep-adaptive-accept`; -1 if no extrapolated solution was kept).
- ``theta_unknown``, ``theta_ir``, ``theta_multiple``, ``theta_cell``: the
  element which limited ``theta``, in the same form as ``unknown``, ``ir``,
  ``multiple`` and ``cell``. ``theta_unknown`` is -1 if ``theta`` was not
  limited or not computed, and -2 if a model prevented the extrapolation.

Usage
-----
Printing the object gives a summary of the outcomes, of what set the time step
and of the quantities which most often had the largest error:

.. code-block:: python

   do.timestepper

The ``plot()`` method plots the time step of each interval coloured by the
quantity with the largest error, the error relative to its tolerance, and, when
the extrapolated solution is kept, ``theta`` coloured by the quantity which
limited it. Each panel can also be drawn on its own with ``plotTimeStep()``,
``plotError()`` and ``plotExtrapolation()``. For more than 300 intervals, the
time step is drawn as a line rather than as points (choose with
``style='points'`` or ``style='line'``). With points, rejected and failed
intervals are marked in the time-step panel; with a line, they are shown in a
separate panel (``plotRejected()``). Along the horizontal axis,
``x='logtime'`` or ``x='step'`` spread out the short time steps, and
``tmin``/``tmax`` select a time window:

.. code-block:: python

   do.timestepper.plot()
   do.timestepper.plot(x='logtime')
   do.timestepper.plot(x='step', style='points', tmax=1e-5)
   do.timestepper.plotTimeStep(unit='ms', multiple=True)

Class definition
----------------

.. autoclass:: DREAM.Output.TimeStepperInfo.TimeStepperInfo
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__, __getitem__
