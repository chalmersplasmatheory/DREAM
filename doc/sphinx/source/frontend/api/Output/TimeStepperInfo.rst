.. _do-timestepperinfo:

TimeStepperInfo
===============
The ``TimeStepperInfo`` class holds the information about the intervals taken
by the adaptive time stepper (see :ref:`ds-timestep`), available as
``do.timestepper`` in a :ref:`DREAMOutput` object. Each array has one element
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
  the element of that unknown with the largest change. The multiple is, e.g.,
  the index over the charge states of all ion species for ``n_i``, and the ion
  species for ``N_i`` and ``W_i``. ``getQuantityName()`` converts it to the
  ion name and charge state.
- ``limit``: what set the next time step (see ``LIMIT_NAMES``).

Usage
-----
Printing the object gives a summary of the outcomes, of what set the time step
and of the quantities which most often had the largest error:

.. code-block:: python

   do.timestepper

The ``plot()`` method plots the time step of each interval coloured by the
quantity with the largest error, the rejected and failed intervals, and the
error relative to its tolerance. Each panel can also be drawn on its own with
``plotTimeStep()``, ``plotRejected()`` and ``plotError()``. For many intervals
the time step is drawn as a line rather than as points (``style``). Along the
horizontal axis, ``x='logtime'`` or ``x='step'`` spread out the short time
steps, and ``tmin``/``tmax`` select a time window:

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
