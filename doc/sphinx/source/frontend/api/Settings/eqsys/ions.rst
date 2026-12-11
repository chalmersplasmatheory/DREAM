.. _ds-eqsys-ions:

Ions
====
Ions play an important role in runaway electron simulations. They are often the
main source of pitch angle scattering, cause electrons to lose energy through
the production of bremsstrahlung and provide a source of free electrons as they
ionize. The ions also affect the energy balance of the plasma as they further
ionize and recombine, which is particularly important during tokamak
disruptions.

In DREAM, the user can specify an arbitrary number of ions to include in the
simulation. During the simulation DREAM also keeps track of the charge states
of the ions which enters into calculations of the plasma energy balance, as well
as the interaction of electrons with partially ionized atoms.

.. warning::

   Since ions and electrons are specified separately (the latter by prescribing
   either the electron distribution function or cold electron density), it is
   possible to set up a simulation in which ions and electrons are unbalanced,
   **thus breaking quasi-neutrality**.
   In kinetic mode, DREAM will always preserve quasi-neutrality by adding as
   many cold electrons as necessary, which may not be what the user desires.

   To ensure that the number of electrons and ions agree, use the
   ``getFreeElectronDensity()`` method in the ``Ions`` class after specifying
   the ions for the simulation, and use this density to initialize the electrons
   in the simulation.

.. contents:: Page overview
   :local:
   :depth: 3

Ion models
----------
DREAM provides three different modes for evolving ions. It is possible to evolve
different ions species with different modes in the same simulation:

(1) Prescribe the evolution in time and space of the ion densities and charge states.
(2) Assume that ion charge states are distributed as to be in equilibrium in every time step of the simulation.
(3) Evolve the ion charge states using an ion rate equation.

In mode (1) it is up to the user to provide the full evolution of the ions.
Mode (3) evolves the ion charge states by solving the ion rate equation

.. math::

   \frac{\partial n_i^{(j)}}{\partial t} =
       \left( I_i^{(j-1)} n_{\rm cold} + \mathcal{I}_i^{(j-1)} \right) n_i^{(j-1)} -
       \left( I_i^{(j)} n_{\rm cold} + \mathcal{I}_i^{(j)} \right) n_i^{(j)}\\
       + R_i^{(j+1)} n_i^{(j+1)} n_{\rm cold} - R_i^{(j)} n_i^{(j)} n_{\rm cold}

where :math:`n_i^{(j)}` denotes the density of ion species :math:`i` in charge
state :math:`j`, :math:`I_i^{(j)}` is the rate at which ion species :math:`i`
ionizes from charge state :math:`j` to charge state :math:`j+1`,
:math:`R_i^{(j)}` is the rate at which ion species :math:`i` recombines from
charge state :math:`j` to charge state :math:`j-1`, and
:math:`\mathcal{I}_i^{(j)}` is the rate at which ion species :math:`i` in charge
state :math:`j` is ionized due to collisions with fast electrons. The ionization
and recombination rates :math:`I_i^{(j)}` and :math:`R_i^{(j)}` are taken from
the `OPEN-ADAS database <https://open.adas.ac.uk/>`.

In ion mode (2), the above ion rate equation is also solved, but with
:math:`\partial n_i^{(j)} / \partial t = 0` such that the equilibrium solution
is sought. In this case, the ion densities can be controlled (via prescribing
the values or radial transport) by the total ion density :math:`n_i = \sum_j n_i^{(j)}`.

The available ion modes are:

+----------------------+---------------------------------------------------------------------------+
| Name                 | Description                                                               |
+======================+===========================================================================+
| ``IONS_PRESCRIBED``  | The ion densities and charge states are prescribed in time and space.     |
+----------------------+---------------------------------------------------------------------------+
| ``IONS_EQUILIBRIUM`` | Ion charge states are assumed to be in equilibrium (not yet implemented). |
+----------------------+---------------------------------------------------------------------------+
| ``IONS_DYNAMIC``     | Ion charge states are evolved according to an ion rate equation.          |
+----------------------+---------------------------------------------------------------------------+

The above modes are the only three models available for evolving ions in DREAM.
However, to simplify initialization of ion densities, the following pseudo-modes
are also available when adding ions to the simulation:

+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| Name                               | Description                                                                                                                                           |
+====================================+=======================================================================================================================================================+
| ``IONS_DYNAMIC_NEUTRAL``           | Ion densities are evolved dynamically, with all ions located in the neutral charge state initially.                                                   |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``IONS_DYNAMIC_FULLY_IONIZED``     | Ion densities are evolved dynamically, with all ions located in the fully ionized charge state initially.                                             |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``IONS_PRESCRIBED_NEUTRAL``        | Ion densities are prescribed, with all ions located in the neutral charge state.                                                                      |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``IONS_PRESCRIBED_FULL_IONIZED``   | Ion densities are prescribed, with all ions located in the fully ionized charge state.                                                                |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``IONS_EQUILIBRIUM_NEUTRAL``       | Ion densities are assumed in equilibrium at every time step, with all ions located in the neutral charge state initially (not yet implemented).       |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``IONS_EQUILIBRIUM_FULLY_IONIZED`` | Ion densities are evolved in equilibrium at every time step, with all ions located in the fully ionized charge state initially (not yet implemented). |
+------------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+


Adding ions
-----------
Ion species are added to a DREAM simulation one by one using the ``addIon()``
method. When adding a new ion species, one must specify the name of the species
(which must be unique), the atomic charge :math:`Z`, which equation to use for
evolving the ion densities, as well as any initial or prescribed ion densities.
Since DREAM uses a user-specified name parameter to keep track of ion species,
it is possible to add several ion populations of the same species and evolve
them independently of each other.

When initializing ion densities it is also possible to specify which charge
state :math:`Z_0` should have a non-zero density. This is done using the
``adIon()`` input parameter ``Z0``. If ``Z0`` is not specified, and the
``iontype`` parameter does not specify the charge state, the user must provide
the input density ``n`` as an array with each element of the first dimension
representing the density in the corresponding charge state.

When adding a tritium ion species the ``tritium`` parameter should also be set
to ``True``. This allows DREAM to correctly identify the species as tritium and
use its density when calculating the
:ref:`tritium decay runaway rate<ds-eqsys-ions-tritium>`.

.. warning::

   If you would like to add ions to a :ref:`restart<restart>` simulation then
   you will not be able to initialize the ion densities from the previous
   output. Instead you will have to prescribe the initial ion densities again.

   *The reason why ion densities cannot be initialized from a previous DREAM
   output if new ions are added is because DREAM is not able to determine if
   ions are added, removed or renamed. This makes it impossible for DREAM to
   keep track of which ion densities in the previous output map to which ions in
   the new input.*

Example
^^^^^^^
Prescribed ions
...............
The following example illustrates how to prescribe the density to be constant
and uniform for an ion species:

.. code-block:: python

   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...
   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED, Z0=1, n=2e19)

For more advanced use cases, one can also prescribe the ion densities for each
charge state, at a set of radii and at a set of time points.

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...
   # Ion name and atomic charge
   name = 'Ar'
   Z    = 18

   # Define radial and time grids
   r = np.linspace(r0, r1, nr)
   t = np.linspace(t0, t1, nt)

   # Construct ion densities
   n = np.array([...])      # Shape (Z+1, nt, nr)

   # n[0,:] = Neutral charge state
   # ...
   # n[Z,:] = Fully ionized charge state

   ds.eqsys.n_i.addIon(name=name, Z=Z, iontype=Ions.IONS_PRESCRIBED, n=n, r=r, t=t)

.. note::

   All ion densities must be prescribed on the same radial/time grid. Scalar
   ions densities can still be prescribed, must be so *after* prescribing at
   least one ion species with the non-scalar radial/time grid.

Dynamic ions
............
Dynamic ions can be added similarly to prescribed ions, but they are instead
evolved using the ion rate equations. The following example illustrates how to
add an ion species that is evolved using the ion rate equations and is
initialized with a uniform radial density profile with all ions in the fully
ionized charge state:

.. code-block:: python

   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...
   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC, Z0=1, n=2e19)

Alternatively, the ion charge state densities can be directly prescribed. The
following example illustrates how to prescribe the initial ion charge state
density profiles and evolve them using the ion rate equations:

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...
   # Ion name and atomic charge
   name = 'Ar'
   Z    = 18

   # Define radial grid
   r = np.linspace(r0, r1, nr)

   # Construct ion densities
   n = np.array([...])      # Shape (Z+1, nr)

   # n[0,:] = Neutral charge state
   # ...
   # n[Z,:] = Fully ionized charge state

   ds.eqsys.n_i.addIon(name=name, Z=Z, iontype=Ions.IONS_DYNAMIC, n=n, r=r)

.. note::

   All ion densities must be prescribed on the same radial/time grid. Scalar
   ions densities can still be prescribed, must be so *after* prescribing at
   least one ion species with the non-scalar radial/time grid.


.. _ds-eqsys-ions-molecules:

Molecules
---------
In addition to atoms, DREAM can evolve the densities of molecules and molecular
ions, such as :math:`\mathrm{D}_2`, :math:`\mathrm{D}_2^+`,
:math:`\mathrm{D}_3^+`, :math:`\mathrm{ArD}^+` and :math:`\mathrm{HeD}^+`.
Molecules are added with ``addMolecule()``, which takes the same arguments as
``addIon()`` and in addition the composition of the molecule:

.. code-block:: python

   ds.eqsys.n_i.addMolecule(name, species, **kwargs)

- The ``name`` is the name of the species in the simulation (and in the
  output). It can be anything, since species are matched to the
  :ref:`molecular reactions<ds-eqsys-molecular-reactions>` by their
  composition and never by their name.
- The ``species`` is the composition of the molecule, given as a
  ``Species`` object. The molecules in the reactions are defined in
  ``py/DREAM/Settings/MolecularReactionData.py`` and can be imported from
  there, e.g. ``D2``, ``D3``, ``DT``, ``HeD`` and ``ArD``.
- The charge ``Z`` is the *sum of the nuclear charges* of the molecule, e.g.
  ``Z=2`` for :math:`\mathrm{D}_2`, ``Z=3`` for :math:`\mathrm{D}_3` and
  ``Z=19`` for :math:`\mathrm{ArD}`, and the mass is the sum of the masses of
  its nuclei. Both are computed from ``species``. As for atoms, DREAM evolves
  all :math:`Z+1` charge states :math:`Z_0 = 0, 1, \ldots, Z`, where
  :math:`Z_0` is the net charge of the molecule (e.g. :math:`Z_0=1` for
  :math:`\mathrm{D}_2^+`).
- All other arguments (``iontype``, ``n``, ``r``, ``T``, ...) are passed on
  to ``addIon()``.

The following species appear in the molecular reactions:

.. molecularspecieslist::

Species and nuclides
^^^^^^^^^^^^^^^^^^^^
A ``Species`` (defined in ``py/DREAM/Settings/MolecularSpecies.py``) is a
dictionary of nuclides and how many of each the species contains. A
``Nuclide`` is identified by its proton number ``Z`` and mass number ``A``, so
that for example deuterium and tritium are different nuclides. Two species are
equal if they consist of the same nuclides:

.. code-block:: python

   from DREAM.Settings.MolecularReactionData import NUCLIDE_D, NUCLIDE_Ar, D2, ArD
   from DREAM.Settings.MolecularSpecies import Species

   Species({NUCLIDE_D: 2}) == D2                     # True
   Species({NUCLIDE_D: 1, NUCLIDE_Ar: 1}) == ArD     # True (the order does not matter)

Atomic species (e.g. D, He and Ar) are added with ``addIon()`` as usual. Their
species is found from ``Z`` and ``isotope``: for ``Z=1`` without ``isotope``,
the species is hydrogen if ``hydrogen=True``, tritium if ``tritium=True`` and
deuterium otherwise. The species can also be given explicitly with the
``species`` argument of ``addIon()``.

.. note::

   - Molecules must be added with ``addMolecule()``. A molecule added with
     ``addIon()`` is treated as the atom with the same ``Z`` (e.g. a
     "D2" added with ``addIon(Z=2)`` is helium).
   - Each species may only be added once, since the reactions must know which
     ion species to act on.
   - Molecules should be added as ``IONS_DYNAMIC`` species, and cannot be
     initialized in coronal equilibrium.

Example
^^^^^^^
The following example adds neutral and singly ionized molecular deuterium,
together with atomic deuterium which is formed when the molecules break up:

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Equations.IonSpecies as Ions
   from DREAM.Settings.MolecularReactionData import D2

   ds = DREAMSettings()
   ...
   r = np.array([0.0])

   # D2 (Z = 1 + 1 = 2): densities of the charge states Z0 = 0, 1, 2
   nD2 = np.zeros((3, r.size))
   nD2[0,:] = 1e19     # D2
   nD2[1,:] = 1e18     # D2+

   ds.eqsys.n_i.addMolecule(name='D2', species=D2, iontype=Ions.IONS_DYNAMIC, n=nD2, r=r, T=1)
   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC, Z0=1, n=1e18, T=1)

Molecular reactions
^^^^^^^^^^^^^^^^^^^
The reactions between molecules, atoms and electrons are enabled with the
``enableReactions()`` method. All available reactions, together with their
names and classifications, are listed on the page
:ref:`Molecular reactions<ds-eqsys-molecular-reactions>`.

Calling ``enableReactions()`` without arguments enables every reaction for
which all possible reactant species have been added to the simulation:

.. code-block:: python

   ds.eqsys.n_i.enableReactions()

To enable only some reactions, pass a dictionary where each key is a reaction
classification. The value is either ``'all'``, which enables all reactions of
that classification, or a list of reactant selections. A reactant selection
lists the reactants as ``(species, Z0)`` pairs, where the species are the
``Species`` objects from ``MolecularReactionData.py`` and the cold electrons
are denoted ``(ELECTRON, -1)``. All reactions of the classification with exactly these
reactants are enabled, so that for example selecting
:math:`\mathrm{e}^- + \mathrm{D}_2` under ``DISSOCIATION`` enables both
dissociation branches:

.. code-block:: python

   from DREAM.Settings.MolecularReactionData import ELECTRON, D, D2

   ds.eqsys.n_i.enableReactions({
       'IONIZATION': 'all',
       'DISSOCIATION': [
           {'reactants': [(ELECTRON, -1), (D2, 0)]},   # e + D2  -> e + 2D,       e + D2  -> 2e + D + D+
           {'reactants': [(ELECTRON, -1), (D2, 1)]},   # e + D2+ -> e + D + D+,   e + D2+ -> 2e + 2D+
       ],
       'CHARGE_EXCHANGE': [
           {'reactants': [(D2, 1), (D, 0)]},           # D2+ + D -> D2 + D+
       ],
   })

   # Names of the reactions which were enabled
   print(ds.eqsys.n_i.enabled_reaction_names)

.. note::

   A reaction is only enabled if all its reactant species have been added to
   the simulation. Product species which have not been added are added automatically as
   ``IONS_DYNAMIC`` species with zero density, named by their chemical formula
   (e.g. ``D3`` or ``ArD``).

.. note::

   Reactions classified as ``RUNAWAY`` (ionization of molecules by runaway
   electrons) are only included when the ionization mode is set to
   ``IONIZATION_MODE_FLUID_RE`` (see `Ionization models`_).

User-defined reaction rates
^^^^^^^^^^^^^^^^^^^^^^^^^^^
The built-in rate coefficient :math:`\langle\sigma v\rangle` of a reaction can
be replaced with user-supplied data using ``setReactionRate()``. The reaction
is identified by its name, as listed on the
:ref:`Molecular reactions<ds-eqsys-molecular-reactions>` page. The rate is
given in :math:`\mathrm{m}^3/\mathrm{s}` and may be

- a constant (``rate`` scalar),
- a function of temperature :math:`T` in eV (``rate`` with shape ``(nT,)``),
- a function of temperature and density :math:`n` in
  :math:`\mathrm{m}^{-3}` (``rate`` with shape ``(nT, nn)``).

DREAM interpolates linearly in :math:`\log_{10} n`, :math:`\log_{10} T` and
:math:`\log_{10}\langle\sigma v\rangle`, so the grids and the rate must be
strictly positive, and the grids must be strictly increasing.

.. code-block:: python

   T = np.logspace(-1, 3, 50)     # Temperature grid [eV]
   n = np.logspace(17, 21, 20)    # Density grid [m^-3]
   TT, nn = np.meshgrid(T, n, indexing='ij')

   # Constant rate
   ds.eqsys.n_i.setReactionRate('D_2+_D_charge_exchange', rate=1e-15)

   # Temperature-dependent rate
   ds.eqsys.n_i.setReactionRate('D_3+_dissociation', T=T, rate=1e-14*np.exp(-3/T))

   # Temperature- and density-dependent rate
   ds.eqsys.n_i.setReactionRate('D_2_dissociation', T=T, n=n, rate=1e-14*np.exp(-10/TT)*(1 + nn/1e20))

.. note::

   ``setReactionRate()`` only replaces the rate of a reaction. The reaction
   must also be enabled with ``enableReactions()``.

Plotting reaction rates
^^^^^^^^^^^^^^^^^^^^^^^
The reaction rates :math:`\mathcal{R}_r` of the enabled reactions are saved
in the output when ``ds.other.include('fluid')`` is set, and can be plotted
with ``do.eqsys.n_i.plotRates()``. See
:ref:`IonHandler<do-ionhandler-reaction-rates>` for the available options.


Ion temperature
---------------
When the temperature in the plasma is solved for self-consistently, the default 
mode is to model only the electron temperature evolution due to radiation, heating
and transport. It is possible to also include the evolution of the temperature of 
each ion species, where different charge states of the same species are assumed to 
have the same temperature. Ions and electrons exchange energy via elastic collisions,
taking the form of a rate equation

.. math::

   \frac{\partial W_i}{\partial t} = \sum_j Q_{ij} + Q_{ie}, 

where the sum over :math:`j` is taken over all ion species, and :math:`Q_{ij}` 
is the collisional energy transfer integrated over Maxwellians of different 
density :math:`N_i = \sum_j n_i^{(j)}` and heat :math:`W_i = 3 e N_i T_i / 2`,

.. math::

   Q_{ij} = \sqrt{\frac{3}{\pi}} \frac{Z_i^2 Z_j^2 e^4 \ln\Lambda_{ij} N_i N_j\sqrt{m_i N_i m_j N_j} }{4\pi \varepsilon_0^2}
   \frac{N_i W_j - N_j W_i}{(m_j N_j W_i + m_i N_i W_j)^{3/2}}.

In addition, the cold-electron temperature will pick up a similar contribution,

.. math::

   \left( \frac{\partial W_\mathrm{cold}}{\partial t} \right)_Q = \sum_i Q_{ei}

where the anti-symmetry of :math:`Q_{ij} = -Q_{ji}` ensures that the sum of the heat equations
for all ions and electrons exhibits energy conservation by these elastic collisions.

The initialization and behavior of ion temperatures are controlled via the ``T`` argument
in ``Ions::addIon(..., T)``. It behaves as follows:

- If at least one ``T`` is explicitly set, DREAM will add the additional quantities ``N_i`` and ``W_i`` to the equation system and evolve them as ``nontrivial`` unknowns.
- Species which are not explicitly set will be initialized to ``T=0``.
- If the ``type`` for ``T_cold`` is set to ``TYPE_SELFCONSISTENT``, the ion and electron heat ``W_i`` and ``W_cold`` will be evolved according to the equations above. If ``TYPE_PRESCRIBED`` it will be given by its initial value ``W_i=constant``.


Example
^^^^^^^
In the below example, we consider a scenario where a hydrogenic population from before
a disruption has the same initial temperature as the electrons, whereas an injected 
hydrogenic species and Neon impurity is introduced at effectively zero temperature.
The ions and electrons will be allowed to exchange energy via collisions.
All ion and electron initial temperatures are taken to be uniform in radius.

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Equations.IonSpecies as Ions
   import DREAM.Settings.Equations.ColdElectronTemperature as T_cold

   ds = DREAMSettings()

   ...

   T_initial = 4e3 #eV

   ds.eqsys.T_cold.setPrescribedData(T_initial)
   ds.eqsys.n_i.addIon(name='D',     Z=1,  T=T_initial, iontype=Ions.IONS_DYNAMIC_FULLY_IONIZED, n=1e20)
   ds.eqsys.n_i.addIon(name='Ne',    Z=10, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=1e19)
   ds.eqsys.n_i.addIon(name='D_inj', Z=1,  iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=1e21)

   ds.eqsys.T_cold.setType(ttype=T_cold.TYPE_SELFCONSISTENT)


.. _ds-eqsys-ions-neutral-temperature:

Neutral temperature
^^^^^^^^^^^^^^^^^^^
By default, all charge states of an ion species share the same temperature
:math:`T_i`, including the neutral state. It is also possible to evolve a
separate temperature for the neutral charge state of each species, enabled
with ``setNeutralTemperatureEnabled()`` and initialized with the ``Tn``
argument to ``addIon()`` (or ``addMolecule()``). The ion temperature must then
also be evolved (which is the case when ``T`` is given to ``addIon()``), since
energy is moved between the neutral and ion heat.

.. code-block:: python

   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC, n=n0, r=r, T=1, Tn=0.03)
   ds.eqsys.n_i.setNeutralTemperatureEnabled(True)

For each species :math:`i`, two new unknowns are then evolved: the neutral
density :math:`N_{n,i} = n_i^{(0)}` (``N_n``, in m\ :sup:`-3`) and the neutral
heat :math:`W_{n,i}` (``W_n``, in J/m\ :sup:`3`). The neutral temperature
(in eV) is

.. math::

   T_{n,i} = \frac{W_{n,i}}{\tfrac{3}{2} e N_{n,i}},

where :math:`e` converts eV to J. The ion density ``N_i`` and ion heat
``W_i`` then only contain the charged states :math:`Z_0 \geq 1`. The neutral
heat evolves as

.. math::

   \frac{\partial W_{n,i}}{\partial t} = \sum_{j\neq i} Q_{n,ij}
   + Q_{\mathrm{react},i} + Q_{\mathrm{iz},i},

with the terms

- :math:`Q_{n,ij}`: elastic (hard-sphere) collisions between the neutrals of
  species :math:`i` and :math:`j`,

  .. math::

     Q_{n,ij} = \tfrac{3}{2} e\, N_{n,i}\, \nu_{T,ij} \left(T_{n,j} - T_{n,i}\right),
     \qquad
     \nu_{T,ij} = \frac{2 m_i m_j}{(m_i+m_j)^2}\,\frac{8\sqrt{\pi}}{3} N_{n,j} v_{ij} r_{ij}^2,

  where :math:`r_{ij}` is the sum of the hard-sphere radii and
  :math:`v_{ij} = \sqrt{2 e T_{ij}/\mu_{ij}}` is the thermal speed of the
  reduced mass :math:`\mu_{ij}` at the mass-weighted temperature
  :math:`T_{ij} = (m_j T_{n,i} + m_i T_{n,j})/(m_i+m_j)`. The energy is
  exchanged pairwise, so it is conserved among the neutrals.
- :math:`Q_{\mathrm{react},i}`: thermal and released energy carried by the
  neutral reactants and products of the
  :ref:`molecular reactions<ds-eqsys-molecular-reactions>` (if enabled). The
  same term is added to ``W_i`` for the charged reactants and products.
- :math:`Q_{\mathrm{iz},i}`: thermal energy carried between ``W_n`` and
  ``W_i`` by ionization (:math:`Z_0 = 0 \to 1`) and recombination
  (:math:`Z_0 = 1 \to 0`) of atoms, using the ADAS rates :math:`I` and
  :math:`R` (and runaway ionization in ``IONIZATION_MODE_FLUID_RE``),

  .. math::

     Q_{\mathrm{iz},i} = -\tfrac{3}{2} e \left( I\, n_e\, n_i^{(0)} T_{n,i}
     - R\, n_e\, n_i^{(1)} T_i \right),

  with the opposite sign in the ``W_i`` equation.

.. warning::

   The neutral temperature is not yet compatible with a prescribed ``T_cold``.
   ``W_i`` is then held constant, so the energy that ``W_n`` exchanges with the
   ions is not conserved. DREAM prints a warning in this case. Use a
   self-consistent ``T_cold`` together with ``setNeutralTemperatureEnabled()``.


Start from coronal equilibrium
------------------------------
Coronal equilibrium refers to a distribution of charge states of an ion species
such that ionization and recombination exactly balance for all charge states.
It can be shown (see ``doc/notes``) that the density :math:`n_i^{(l)}` of
species :math:`i` in charge state `l` is given by

.. math::

   n_i^{(l)} = n_i\left(
       1 + 
       \sum_{j=0}^{l-1}\prod_{k=j+1}^l \frac{R_i^{(k)}}{I_i^{(k-1)}} +
       \sum_{j=l+1}^Z\prod_{k=l}^{j-1} \frac{I_i^{(k)}}{R_i^{(k+1)}}
   \right)^{-1},

where :math:`n_i=\sum_l n_i^{(l)}`.

DREAM simulations can be launched with ions in coronal equilibrium initially.
This is specified via a flag ``init_equil=True`` to the ``addIon()`` call, along
with the desired species density :math:`n_i`. The code will then automatically
evaluate the equilibrium state at startup, iterating until :math:`n_{\rm free}`
(upon which the ionization/recombination rates depend).

Example
^^^^^^^
To initiate one ion species in coronal equilibrium, the following syntax is used:

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Equations.IonSpecies as Ions
   import DREAM.Settings.Equations.ColdElectronTemperature as T_cold

   ds = DREAMSettings()

   ...

   ds.eqsys.n_i.addIon(name='D',  Z=1,  iontype=Ions.IONS_DYNAMIC_FULLY_IONIZED, n=1e20)
   ds.eqsys.n_i.addIon(name='Ne', Z=10, iontype=Ions.IONS_DYNAMIC, n=1e19, init_equil=True)

.. note::

   Initialization in coronal equilibrium is only possible for dynamically
   evolved ion species.

Atomic data
-----------
Various types of atomic data are downloaded from ADAS and NIST during the
configuration phase of DREAM (prior to compilation). The data is downloaded
using the scripts ``tools/get_adas.py`` and ``tools/get_nist.py``, which should
be automatically invoked by CMake.

ADAS
^^^^
  *The Atomic Data and Analysis Structure (ADAS) is an interconnected set of
  computer codes and data collections for modelling the radiating properties of
  ions and atoms in plasmas. It can address plasmas ranging from the 
  interstellar medium through the solar atmosphere and laboratory thermonuclear
  fusion devices to technological plasmas. ADAS assists in the analysis and
  interpretation of spectral emission and supports detailed plasma models.*

  -- ADAS website, https://www.adas.ac.uk/about.php

DREAM utilizes data for four types of coefficients from the OpenADAS database
(https://open.adas.ac.uk), name ACD (effective recombination coefficients),
SCD (effective ionization coefficients), PLT (line power driven by excitation of
dominant ions) and PRB (continuum and line power driven by recombination and
bremsstrahlung of dominant ions). Data is downloaded for the elements specified
in the file ``tools/elements.json``. The configuration file is given in JSON
format with one entry per element in a key-value format. The key should be the
official name of the element and the value is the year in which the dataset to
use was published.

The ``get_adas.py`` script can also be run manually, separately from the DREAM
CMake script to generate a C/C++ file of ADAS data. The script is then invoked
from the command line and accepts the following arguments:

+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| Name                 | Description                                                                                                                 |
+======================+=============================================================================================================================+
| ``--cachedir DIR``   | Use ``DIR`` to store raw data downloaded from ADAS. This can be re-used later to avoid making an HTTP request to Open-ADAS. |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--elements FILE``  | Load elements to fetch data for from the JSON file ``FILE``.                                                                |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--no-cache``       | Do **not** store raw ADAS data locally.                                                                                     |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--no-compile``     | Do **not** generate C++ source files with the rate coefficients.                                                            |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``-o``, ``--output`` | Name of output C++ source file to generate.                                                                                 |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--type-int``       | C++ type to use for integers.                                                                                               |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--type-real``      | C++ type to use for real numbers.                                                                                           |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+

Opacity and AMJUEL
^^^^^^^^^^^^^^^^^^
The ADAS-coefficients are calculated in the low density limit, corresponding to a completely transparent plasma, an assumption which might not always be valid. At high densities, the plasma can become opaque to line radiation resulting from transistions involving the ground state. For example, this might be the case for the Lyman radiation from hydrogen isotopes after a massive injection of the type planned for ITER disruption mitigation. In that case, it might be more accurate to use coefficients where the bound-bound transitions involving the ground state are removed. For hydrogen isotopes, such coefficients are available in the AMJUEL database. Thus, there are two opacity modes available:

+------------------------------------------+------------------------------------------------------------------------------------------------------------------------------+
| Name                                     | Description                                                                                                                  |
+==========================================+==============================================================================================================================+
| ``ION_OPACITY_MODE_TRANSPARENT``         | Use ADAS coefficients, corresponding to a completely transparent plasma                                                      |
+------------------------------------------+------------------------------------------------------------------------------------------------------------------------------+
| ``ION_OPACITY_MODE_GROUND_STATE_OPAQUE`` | Use coefficients disregarding bound-bound transitions involving the ground state, assuming a complete opacity to those lines |
+------------------------------------------+------------------------------------------------------------------------------------------------------------------------------+

.. note::
   
   The ``ION_OPACITY_MODE_GROUND_STATE_OPAQUE`` is currently only supported for hydrogen species.
   
Example
^^^^^^^
The following example illustrates how to create a deuterium ion species whith radiation, ionization and recombination calculated assuming opacity to Lyman radiation:

.. code-block:: python

   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=40e20, opacity_mode=Ions.ION_OPACITY_MODE_GROUND_STATE_OPAQUE)

NIST
^^^^
DREAM uses ionization and binding energy values tabulated in the database of the
american National Institute of Standards (NIST) database. The values are
downloaded by making a request via the form
https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html and are then embedded
into a C++ source file. The elements to download are specifed by name in an
array in the ``main()`` function of the script ``tools/get_nist.py``.

While the ``tools/get_nist.py`` script should be automatically invoked when
running CMake for DREAM, it can also be run manually. The script accepts the
following command-line arguments:

+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| Name                 | Description                                                                                                                 |
+======================+=============================================================================================================================+
| ``--cachedir DIR``   | Use ``DIR`` to store raw data downloaded from ADAS. This can be re-used later to avoid making an HTTP request to Open-ADAS. |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--ionization``     | Downloads ionization energy data instead of the default binding energy data.                                                |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--no-cache``       | Do **not** store raw ADAS data locally.                                                                                     |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--no-compile``     | Do **not** generate C++ source files with the rate coefficients.                                                            |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``-o``, ``--output`` | Name of output C++ source file to generate.                                                                                 |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--type-int``       | C++ type to use for integers.                                                                                               |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+
| ``--type-real``      | C++ type to use for real numbers.                                                                                           |
+----------------------+-----------------------------------------------------------------------------------------------------------------------------+


Free electron density
---------------------

When running kinetic simulations, ẗhe density of all ion species, as well as of electrons,
are locally conserved. The net charge of the plasma is also strictly conserved. Therefore,
in order to satisfy quasi-charge neutrality, :math:`n_e = \sum_{ij} Z_{0j}n_i^{(j)}`, the initial plasma must do so.

When setting the initial electron distribution, the ions have been equipped with the function
``getFreeElectronDensity()`` to help the user set the correct density value of the electrons.

Example
^^^^^^^

An example of how to initialize the electron distribution to a Maxwellian with the correct value
for the electron density is provided by the following:

.. code-block:: python

   T_initial = 100 # eV
   n0_initial, rn0 = ds.eqsys.n_i.getFreeElectronDensity()

   ds.eqsys.f_hot.setInitialProfiles(n0=n_initial, rn0=rn0, T0=T_initial)

.. warning::

   The method ``getFreeElectronDensity()`` must be called *after* all initial ion densities have been prescribed.

Ionization models
-----------------

When prescribing initial ion densities as ``DYNAMIC``, their charge states will be evolved
via rate equations including the effects of ionization and recombination. In DREAM, `cold`
electrons will contribute ionization via ``ADAS`` rate coefficients which have been averaged
over a Maxwellian distribution. There is also the option to include a kinetic model of ionization 
due to the fast (non-thermal) electrons, valid up to arbitrarily high energies. The kinetic
ionization model is described in `N A Garland et al, Phys Plasmas 27, 040702 (2020) <https://doi.org/10.1063/5.0003638>`_,
but where DREAM has fitted parameters in the model in order to reproduce the ADAS data as 
accurately as possible.

The ionization model to be used is controlled with the help of three settings:

+----------------------------------------+---------------------------------------------------------------------------------------------------------------------------------+
| Name                                   | Description                                                                                                                     |
+----------------------------------------+---------------------------------------------------------------------------------------------------------------------------------+
| ``IONIZATION_MODE_FLUID``              | Only `cold` electrons contribute to ionization, via `ADAS` rate coefficients.                                                   |
+----------------------------------------+---------------------------------------------------------------------------------------------------------------------------------+
| ``IONIZATION_MODE_KINETIC``            | All electrons in the `f_hot` and `f_re` distributions contribute to ionization, employing the full jacobian.                    |
+----------------------------------------+---------------------------------------------------------------------------------------------------------------------------------+
| ``IONIZATION_MODE_KINETIC_APPROX_JAC`` | All electrons in the `f_hot` and `f_re` distributions contribute to ionization, but only the `FLUID` jacobian is used           |
+----------------------------------------+---------------------------------------------------------------------------------------------------------------------------------+

In a simulation with many ion species (for example including one hydrogen species and one argon species, 
yielding N=21), the jacobian matrix in mode `KINETIC` will pick up a large number of non-zero elements,
which will generally make simulations extremely heavy. Therefore, it is recommended to include kinetic 
ionization effects via `KINETIC_APPROX_JAC` unless this clearly leads to convergence issues.

Example
^^^^^^^

Kinetic ionization can be activated in a DREAM simulation as follows:

.. code-block:: python

   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ds.eqsys.n_i.setIonization(Ions.IONIZATION_MODE_KINETIC_APPROX_JAC)


.. _ds-eqsys-ions-tritium:


Particle injection
------------------
Particles can be injected either at the plasma edge or distributed across the radial grid at a specified rate. The user
specifies the *number of particles* per unit time which are to be injected,
which can either be specified as constant in time or as following a specified
time evolution. The user can choose to either inject particles of a specific
charge state, or to inject particles of multiple charge states simultaneously.

Edge Injection Example
^^^^^^^^^^^^^^^^^^^^^^
The ion source is enabled via a single line:

.. code-block:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Equations.IonSpecies as Ions
   import numpy as np

   ds = DREAMSettings()
   ...
   ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC, Z0=1, n=5e19)
   # Enable the ion source for species 'D'
   ds.eqsys.n_i.addIonSource('D', dNdt=1e19)    # Add 1e19 deuterium atoms per second

The **charge state** of the injected particles is :math:`Z_0=0`, but can be
modified with the ``Z0`` argument to ``addIonSource()``:

.. code-block:: python

   ...
   ds.eqsys.n_i.addIonSource('D', dNdt=1e19, Z0=1)  # Add 1e19 deuterium ions per second

The full **time evolution** of the ion source can also be provided:

.. code-block:: python

   ...
   t = np.linspace(0, 1)
   dNdt = 5e18 * ((1-t)**2 + 1)
   ds.eqsys.n_i.addIonSource('D', dNdt=dNdt, t=t, Z0=1)

Finally, particles in **several charge states** may be added simultaneously:

.. code-block:: python

   ...
   Z = 1
   t = np.linspace(0, 1)
   dNdt = np.zeros((Z+1, t.size))
   # D(Z0=0)
   dNdt[0,:] = 5e18 * ((1-t)**2 + 1)
   dNdt[0,:] = 5e18 * (t**2 + 1)

.. note::

   The injection rate specified is the *number of particles* per unit time
   which is to be injected. This means that the number ``dNdt`` specified equals

   .. math::

      dNdt = \frac{1}{\Delta t}\int
      \left[ n_i^{(j)}(r,t+\Delta t) - n_i^{(j)}(r,t) \right]V'\,\mathrm{d}r

   i.e. the change in the volume integral of the ion density per unit time.
   Thus, the unit of ``dNdt`` is simply :math:`\mathrm{s}^{-1}` (or particles
   per second).

Radial Injection Example
^^^^^^^
A volumetric ion source can be prescribed by providing the source on both a
time grid and a radial grid by setting the source type to
``ION_SOURCE_PRESCRIBED_VOLUMETRIC``, like the following example:

.. code-block:: python

   import numpy as np
   from DREAM import DREAMSettings
   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...

   ds.eqsys.n_i.addIon(name='Ne', Z=10, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=n, T=T)

   #Specify the time evolution of the source
   neon_time = np.linspace(0, 0.1, 1000) # Time grid for the source
   neon_stop = 0.05 # Time at which the source is turned off
   total_neon_density = 1e19 # Total number of neon atoms to be injected
   neon_rate = np.zeros_like(neon_time)
   neon_rate[neon_time <= neon_stop] = total_neon_density / neon_stop

   #Create a radial profile for the source
   radial_profile = np.ones_like(r_grid)

   source_3D = np.zeros((11, len(neon_time), len(r_grid)))
   
   #Only inject neutral neon
   for it in range(len(neon_time)):
       source_3D[0, it, :] = neon_rate[it] * radial_profile 

   ds.eqsys.n_i.addIonSource(
       'Ne',
       dNdt=source_3D,
       t=neon_time,
       r=r_grid,
       source_type=Ions.ION_SOURCE_PRESCRIBED_VOLUMETRIC
   )

In this case, ``dNdt`` must be given as a three-dimensional array with shape

.. math::

   (Z+1,\; N_t,\; N_r),

where :math:`Z+1` is the number of charge states, :math:`N_t` is the number of
time points, and :math:`N_r` is the number of radial grid points. Each element
specifies the source strength for a given charge state, time, and radius. For a prescribed volumetric source, 
the quantity ``dNdt`` represents the particle source density distributed over radius and time. Its normalization 
should be chosen such that the intended total particle content is obtained
when integrating over the radial grid and over the relevant time interval.

Ion/neutral transport
---------------------

.. todo::

   Document the ion/neutral transport functionality


Tritium
-------
Runaway electrons can be generated when tritium decays into helium-3 via the
beta decay process

.. math::

   \mathrm{T} \to \ ^3_2\mathrm{He} + \mathrm{e}^- + \bar{\nu}_{\rm e}.

The corresponding runaway rate is given by

.. math::

   \left( \frac{\mathrm{d} n_{\rm RE}}{\mathrm{d} t} \right)_{\rm T} \approx
   \ln 2 \frac{n_{\rm T}}{\tau_{\rm T}} F_\beta\left( \gamma_{\rm c} \right),

where :math:`n_{\rm T}` is the tritium density, :math:`\tau_{\rm T} = 4500\pm 8`
days is the tritium half-life, and :math:`F_\beta(\gamma_{\rm c})` denotes the
fraction of beta electrons generated with an energy above the critical energy
:math:`\gamma_{\rm c}` for runaway to occur.

Tritium runaway generation is enabled with the :ref:`n_re<ds-eqsys-n_re>`
object, but it is necessary to also provide a tritium ion species in the
ions interface. The user must make sure to specify ``tritium=True`` when adding
the tritium ion to the simulation using the ``addIon()`` method, as described
above under `Adding ions`_.

.. note::

   It is possible to include multiple tritium populations in the simulation,
   simply by providing ``tritium=True`` when adding each of them.

Example
^^^^^^^
The following example illustrates how to enable the tritium decay runaway
mechanism in a DREAM simulation:

.. code-block:: python

   import DREAM.Settings.Equations.IonSpecies as Ions

   ds = DREAMSettings()
   ...
   # Include source term in equation for n_re
   ds.eqsys.n_re.setTritium(True)

   # Add tritium ion species to list of ions
   ds.eqsys.n_i.addIon('T', Z=1, iontype=Ions.IONS_DYNAMIC, n=2e19, tritium=True)


Connection to SPI
-----------------
An ion species can be connected to a Shattered Pellet Injection (SPI), so that a specified fraction of the ablated material is added to the density of this species. The newly added material is added with the equilibrium charge state distribution, reflecting the fact that the ionization takes place very rapidly in the usually rather hot plasma into which the pellet is injected. The most general way to connect an ion species to an SPI is to set the argument ``SPIMolarFraction`` to a vector specifying the fraction of the particles in each shard added to the ``ds.eqsys.spi`` object which consists of the ion species being created. By default, ``SPIMolarFraction=-1``, telling DREAM that this species is not part of an SPI. Additionally, if one wants the pellet to consist of a certain isotope of a certain species, this can also be specified by the argument ``isotope`` to the ``addIon()``-method. The default value of ``isotope`` is 0, meaning the naturally occuring mix of isotopes.

Example
^^^^^^^
The following example illustrates how to add ions in a way that makes the injected pellet consist of 95% deuterium and 5% neon.

.. code-block:: python

   ...
   nShardD=1000 # Number of shards
   ...
   
   # Add ions connected to the shards using the SPIMolarFraction argument
   ds.eqsys.n_i.addIon(name='D_inj', Z=1, isotope=2, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=1e0, SPIMolarFraction=0.95*np.ones(nShard))
   ds.eqsys.n_i.addIon(name='Ne', Z=10, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=1e0, SPIMolarFraction=0.05*np.ones(nShard))
   
.. note::

   To avoid numerical errors arrising when the density of an ion species is zero, the initial ion density must be set to a small but finite value also for the species related to an SPI, in this case ``n=1e0``.
   
In some cases, however, it might be more convenient to create the ion species connected to an SPI by passing a pointer to the ``ds.eqsys.n_i``-object to a helper function in the ``ds.eqsys.spi``-class, se the documentation of the :ref:`SPI settings<ds-eqsys-spi>`.

Class documentation
-------------------

.. autoclass:: DREAM.Settings.Equations.Ions.Ions
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__

.. autoclass:: DREAM.Settings.Equations.IonSpecies.IonSpecies
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__

