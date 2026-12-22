.. _do-ionhandler:

IonHandler
==========

.. _do-ionhandler-reaction-rates:

Molecular reaction rates
------------------------
When :ref:`molecular reactions<ds-eqsys-molecular-reactions>` are enabled and
``ds.other.include('fluid')`` is set, the reaction rate
:math:`\mathcal{R}_r` (in :math:`\mathrm{m}^{-3}\mathrm{s}^{-1}`) of every
enabled reaction is saved in the output, and can be plotted vs time with
``plotRates()``:

.. code-block:: python

   do = DREAMOutput('output.h5')

   do.eqsys.n_i.plotRates()                       # All enabled reactions
   do.eqsys.n_i.plotRates(log=True)               # Logarithmic y-axis
   do.eqsys.n_i.plotRates(important=5)            # The 5 largest reactions
   do.eqsys.n_i.plotRates(reactant='D2')          # Reactions with D2 as a reactant
   do.eqsys.n_i.plotRates(product='ArD')          # Reactions which produce ArD
   do.eqsys.n_i.plotRates(reactant='D2', product='D3', important=3, log=True)

The options can be combined:

- ``r``: radial grid index (0, 1, ...). If not given, the volume average over
  radius is plotted.
- ``log``: if ``True``, use a logarithmic y-axis, showing ``decades``
  (default 15) decades below the largest rate.
- ``important``: only plot this number of reactions, namely those with the
  largest maximum rate during the simulation (after ``reactant`` and
  ``product`` have been applied).
- ``reactant``: only plot reactions with this ion species as a reactant.
- ``product``: only plot reactions with this ion species as a product.

The species in ``reactant`` and ``product`` are given by the names used in the
simulation, and all their charge states are included, so that
``reactant='D2'`` also includes the reactions of :math:`\mathrm{D}_2^+`.

