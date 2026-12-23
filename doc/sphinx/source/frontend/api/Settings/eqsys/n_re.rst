.. _ds-eqsys-n_re:

RunawayElectrons
================
The ``RunawayElectons`` object, located under ``.eqsys.n_re`` in the
:ref:`DREAMSettings` object is used to specify settings for the fluid quantity
``n_re``, representing the density of runaway electrons in simulations. The
quantity is always present in DREAM simulations and is evolved using the
equation

.. math::

   \frac{\mathrm{d} n_{\rm RE}}{\mathrm{d} t} = \Phi^{(p)}_{\rm hot} +
   \Gamma_{\rm Ava}n_{\rm RE} + \gamma_{\rm Dreicer} + \gamma_{\rm hottail} + 
   \gamma_{\rm tritium} + \gamma_{\rm Compton} +
   \frac{1}{V'}\frac{\partial}{\partial r}\left[
       V'\left( An_{\rm RE} +  D\frac{\partial n_{\rm RE}}{\partial r} \right)
   \right]

where

- :math:`\Phi^{(p)}_{\rm hot}` is the flux of particles from the (kinetic) hot-tail grid.
- :math:`\Gamma_{\rm Ava}` is the avalanche growth rate.
- :math:`\gamma_{\rm Dreicer}` is the runaway rate due to the Dreicer mechanism.
- :math:`\gamma_{\rm hottail}` is the runaway rate due to the hottail mechanism.
- :math:`\gamma_{\rm tritium}` is the runaway rate due to tritium decay.
- :math:`\gamma_{\rm Compton}` is the runaway rate due to Compton scattering.

and the last term represents advective-diffusive radial transport. Each term can
be individually enabled/disabled using the methods described further down on
this page.

.. note::

   The Dreicer generation rate :math:`\gamma_{\rm Dreicer}` should typically
   be disabled in simulations including the hot-tail grid where the thermal population 
   is resolved kinetically. This is because the
   Dreicer generation will then be modelled using a kinetic equation and the
   Dreicer generation rate become a part of the hot electron flux
   :math:`\Phi^{(p)}_{\rm hot}`.


.. note::

   Note that the runaway density :math:`n_{\rm RE}` is **never** defined in
   terms of the runaway electron distribution function :math:`f_{\rm RE}` in
   DREAM. The quantities are instead evolved separately and set up in such a
   way that their local densities should agree in the end if the simulation was
   set up in a consistent way.

   *It is possible---and perfectly okay---for* :math:`n_{\rm RE}` *to differ
   from the density moment of* :math:`f_{\rm RE}` *if the latter loses a
   significant number of particles at* :math:`p=p_{\rm max}`.


.. contents:: Page overview
   :local:
   :depth: 3



Initialization
--------------
By default, the runaway density is set to zero at the beginning of a DREAM
simulation. It is however possible to start the simulation with a non-zero
runaway density profile, and this is done using the ``setInitialProfile()``
method.

.. warning::

   If the runaway grid is enabled, one should also make sure to appropriately
   initialize the runaway electron distribution function when setting a non-zero
   initial runaway density. The density moment of the runaway electron
   distribution function :math:`f_{\rm RE}` should always agree with the runaway
   electron density :math:`n_{\rm RE}`.

Example
^^^^^^^
The following example illustrates how to initialize the runaway electron
density:

.. code-block:: python

   import numpy as np

   ds = DREAMSettings()
   ...
   # Define radial grid for the initial profile
   r = np.linspace(r0, r1, nr)

   # Generate the runaway electron density profile
   nre = np.array([...])        # shape (nr,)

   ds.eqsys.n_re.setInitialProfile(density=nre, r=r)

If a uniform initial density profile is desired one can specify the ``density``
parameter as a scalar value instead:

.. code-block:: python

   import numpy as np

   ds = DREAMSettings()
   ...
   ds.eqsys.n_re.setInitialProfile(density=2e16)


Runaway generation rates
------------------------
DREAM includes a number of common runaway electron source terms for use in both
pure fluid as well as combined fluid-kinetic simulations.

Avalanche
^^^^^^^^^
Runaway electrons can produce new runaway electrons by colliding with thermal
electrons and transferring a sufficient amount of energy to these for them to
become runaway electrons, while the original runaway electron remains in the
runaway region. This runaway mechanism is commonly known as the *avalanche
mechanism* and will lead to an exponential growth in the number of runaway
electrons.

DREAM provides two fluid avalanche growth rates, ``FLUID`` and
``FLUID_HESSLOW``, and two kinetic knock-on sources. ``ROSENBLUTH_PUTVINSKI`` uses the
Rosenbluth–Putvinski (RP) approximation with infinitely energetic primaries
aligned with the magnetic field. ``BOLTZMANN`` uses the stationary-target
Møller gain and offers two successive reductions of the resolved primary
distribution, Chiu--Harvey (CH) and Rosenbluth--Putvinski (RP).
All three Boltzmann models use the same cell integration.

.. note::

   Note that also fluid growth rates can be used in simulations involving the
   runaway grid. In these simulations, the runaways produced with the fluid
   source term are added to the :math:`\xi=1` cell on the runaway grid (if
   :math:`E > 0`, otherwise to the :math:`\xi=-1` cell).

   Use one of the fluid growth rates for simulations with both kinetic grids
   disabled.

+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+
| Option                                  | Description                                                                                                     |
+=========================================+=================================================================================================================+
| ``AVALANCHE_MODE_NEGLECT``              | Do **not** include avalanche generation in the simulation.                                                      |
+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+
| ``AVALANCHE_MODE_FLUID``                | Modified ``HESSLOW`` model                                                                                      |
+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+
| ``AVALANCHE_MODE_FLUID_HESSLOW``        | Implements Eq (14) in `Hesslow NF (2019) <https://doi.org/10.1088/1741-4326/ab26c2>`_                           |
+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+
| ``AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI`` | Kinetic source term derived by `Rosenbluth and Putvinski (1997) <https://doi.org/10.1088/0029-5515/37/10/I03>`_ |
+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+
| ``AVALANCHE_MODE_BOLTZMANN``            | Kinetic source term described in `Embreus JPP (2018) <https://doi.org/10.1017/S002237781700099X>`_              |
+-----------------------------------------+-----------------------------------------------------------------------------------------------------------------+


The ``FLUID`` model modifies the ``FLUID_HESSLOW`` model by replacing the denominator 
:math:`\sqrt{4+\bar\nu_s\bar\nu_D}` appearing in (14) of the Hesslow paper by 
:math:`\sqrt{4\bar\nu_s+\bar\nu_s\bar\nu_D}`, which increases the accuracy for 
nearly neutral plasmas dominated by hydrogen collisions.

The kinetic models ``ROSENBLUTH_PUTVINSKI`` and ``BOLTZMANN`` require the ``pCutAvalanche``
setting to be specified, which introduces a model cutoff below which no knock-ons will
be created.
This is required since the knock-on gain rate diverges in the limit :math:`p \to 0`.
To capture the avalanche generation well, it is crucial that this cutoff is smaller
than the minimum effective threshold momentum for runaway generation during the simulation.
This can be validated *a posteriori* by comparing ``pCutAvalanche`` with the ``fluid.pCrit``
OtherQuantity after a simulation.

The kinetic avalanche sources use the following primary populations.

.. list-table::
   :header-rows: 1

   * - Mode
     - Hot-tail grid only
     - Runaway grid only
     - Both grids
   * - ``ROSENBLUTH_PUTVINSKI``
     - :math:`S_\mathrm{RP}(n_\mathrm{re})`
     - :math:`S_\mathrm{RP}(n_\mathrm{re})`
     - :math:`S_\mathrm{RP}(n_\mathrm{re})`
   * - ``BOLTZMANN``
     - :math:`C_\mathrm{boltz}(f_\mathrm{hot}) + S_\mathrm{ext}(n_\mathrm{re})`
     - :math:`C_\mathrm{boltz}(f_\mathrm{re}) + S_\mathrm{ext}(n_\mathrm{ext})`
     - :math:`C_\mathrm{boltz}(f_\mathrm{hot}) + C_\mathrm{boltz}(f_\mathrm{re}) + S_\mathrm{ext}(n_\mathrm{ext})`

Here :math:`S_\mathrm{RP}` denotes the legacy kinetic RP source.
:math:`C_\mathrm{boltz}` uses the specified kinetic distribution, and
:math:`S_\mathrm{ext}` is the infinite-energy, positive-pole gain from
the :ref:`off-grid primary population <ds-eqsys-n_re-boltzmann-external>`.

With ``ROSENBLUTH_PUTVINSKI`` and a hot-tail grid, choose its :math:`p_\mathrm{max}` near
the critical momentum so that most runaways are represented by
:math:`n_\mathrm{re}`. With ``BOLTZMANN`` and a hot-tail grid alone,
choose :math:`p_\mathrm{max}` large enough for the RP approximation to be
appropriate for the external primaries.

To use ``BOLTZMANN`` with the runaway grid alone, disable the
hot-tail grid and enable an evolved :math:`p,\xi` runaway grid. Use
``ds.runawaygrid.setPmin(...)`` to set its lower boundary. Place that boundary
low enough to resolve the secondary electrons that can run away, and choose
:math:`p_\mathrm{max}` high enough to resolve the primary distribution that
drives avalanche. Initialize a seed on the runaway grid. DREAM adds the
gain term to :math:`f_\mathrm{re}` and its momentum integral to the
:math:`n_\mathrm{re}` equation.

.. warning::

   The RP avalanche source, ``AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI``, makes explicit use
   of the runaway density :math:`n_{\rm re}`. Hence, it is not possible to model
   avalanche generation in simulations where the hot-tail grid is intended to
   contain all, or a significant fraction of, the runaway electrons. If the
   runaways should be resolved kinetically, the runaway grid should also be
   enabled.

.. note::

   With the hot-tail grid enabled, Boltzmann mode includes primaries from
   :math:`f_{\rm hot}`, so its source can be nonzero when
   :math:`n_{\rm re}=0`. This is a gain-only model:
   it does not include the complementary recoil loss of the incident electron.
   As discussed in the theory notes, the cutoff must therefore also be large
   enough to keep the added bulk energy and momentum negligible. Check this
   with cutoff scans, in addition to checking the upper bound set by the
   runaway threshold.

.. note::

   Running the ``dream_avalanche`` physics test with the --plot flag 
   compares the ``FLUID`` and ``FLUID_HESSLOW`` models with the 
   kinetic calculation. 

.. note::

   If you use the legacy kinetic RP source and the electric field changes
   sign during the simulation, see :ref:`ds-eqsys-n_re-negativeE` for how to
   enable ``ds.eqsys.n_re.setNegativeRunaways()``. The Boltzmann off-grid source
   uses the fixed positive-pole approximation described below.



Example
*******
The following example illustrates how to enable the kinetic runaway source term:

.. code-block:: python

   import DREAM.Settings.Equations.RunawayElectrons as Runaways

   ds = DREAMSettings()
   ...
   ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI, pCutAvalanche=0.05)

Kinetic knock-on theory
***********************
The local knock-on gain in particle momentum space can be formulated as

.. math::
   C = n_\mathrm{target}\int \mathrm{d}\boldsymbol{p}_1\, v_1\frac{\partial \sigma}{\partial \boldsymbol{p}}(\boldsymbol{p};\,\boldsymbol{p}_1)f(\boldsymbol{p}_1)

where :math:`n_\mathrm{target}` is the effective density of target electrons,
:math:`f` the distribution of incident fast electrons,
:math:`\boldsymbol{p}` the momentum of the (target) knock-on electron after
the collision, and
:math:`\boldsymbol{p}_1` the momentum of the incident electron.
Here, :math:`\partial\sigma/\partial\boldsymbol{p}` represents the differential
cross section for the collision process; in the relativistic electron-electron
case the Møller cross section.

Since, by conservation of 4-momentum, the outgoing electron is constrained to
scattering angles :math:`\theta^\star(p,\,p_1)`, the cross section factorizes to

.. math::
   \frac{\partial \sigma}{\partial \boldsymbol{p}}(\boldsymbol{p};\,\boldsymbol{p}_1)
   = \frac{1}{2\pi p^2} \frac{\partial \sigma}{\partial p} \delta(\xi_s - \xi^\star(p,\,p_1))

where :math:`\xi_s = \boldsymbol{p}_1 \cdot \boldsymbol{p} / p_1 p`, and

.. math::

   \xi^\star=\sqrt{\frac{\gamma_1+1}{\gamma_1-1}\frac{\gamma-1}{\gamma+1}}

In the discretized DREAM kinetic equation, we seek the finite-volume representation
of the bounce averaged collision term. This is formally given by

.. math::
   C_{i_r, i, j} = \frac{1}{\mathcal{V}'_{i_r,i,j}\Delta r_{i_r}\Delta p_i \Delta \xi_j}\int_{r_{i_r-1/2}}^{r_{i_r+1/2}}\mathrm{d}r \int_{p_{i-1/2}}^{p_{i+1/2}}\mathrm{d}p \int_{\xi_{j-1/2}}^{\xi_{j+1/2}}\mathrm{d}\xi_0 \, \mathcal{V}'(r,\,p,\,\xi_0) \{C\}

DREAM evaluates the gain at the radial cell centre and assumes a target
density constant along each orbit. On the primary grid, indexed by
:math:`k,l`, it takes :math:`p_{1,k}` at the cell centre and :math:`f_{kl}`
constant across the stored pitch cell. On the receiving grid, indexed by
:math:`i,j`, the scattering cosine varies **inside** the momentum cell.
This matters especially in a wide cell near the outgoing cutoff.

With momentum in units of :math:`m_e c`, write
:math:`\mathrm{d}S=c\,(\partial\sigma/\partial p)\,\mathrm{d}p`
and :math:`\beta_{1,k}=v_{1,k}/c`. The admitted momentum interval is

.. math::

   I_{ik} = \left[\max(p_{i-1/2},p_\mathrm{cut}),\
   \min\left(p_{i+1/2},\sqrt{[(1+\gamma_{1,k})/2]^2-1}\right)\right].

An empty interval gives zero. Otherwise the cell-averaged energy kernel
and the angular distribution averaged with the same cross section are

.. math::

   S_{ik} = \frac{\beta_{1,k}}{\Delta p_i}\int_{I_{ik}}\mathrm{d}S,\qquad
   \bar D_{ikjl} =
   \frac{\int_{I_{ik}} D_{jl}(\xi^\star(p,p_{1,k}))\,\mathrm{d}S}
        {\int_{I_{ik}}\mathrm{d}S}.

Here :math:`D_{jl}` is the normalized, orbit-averaged pitch density from
primary cell :math:`l` into receiving cell :math:`j`. The resolved gain is

.. math::

   C_{ij}=\frac{n_\mathrm{target}}{\mathcal V'_{ij}}
   \sum_{k,l} S_{ik}\bar D_{ikjl}
   \Delta p_{1,k}\Delta\xi_{01,l}\mathcal V'_{kl}f_{kl}^{\mathrm{prev}}.

On each panel :math:`[a,b]` let :math:`t=(\chi-a)/(b-a)` with
:math:`\chi=\xi^\star`. For resolved primary pitch cells the automatic
table uses the linear combination :math:`(1-t)L+tR` of the two
endpoint columns. For sharp contacts DREAM uses a quadratic,

.. math::

   D(t) \simeq (1-t)^2 L + 2t(1-t)P+t^2 R.

The midpoint column :math:`M` gives :math:`P=2M-(L+R)/2`. DREAM clips
negative entries of :math:`P` and restores its unit pitch integral.
Both reconstructions preserve positivity and normalization. DREAM
integrates the basis functions over the accessible part of each
momentum cell using the zeroth and first moments of the Møller flux
and, for quadratics, the second moment. The kinetic and fluid equations
therefore have the same total births even in a partially accessible
cell. See ``doc/notes/theory.tex`` for the derivation.

Boltzmann angular resolution
****************************

All three models use the magnetic-field distribution on a flux surface.
With :math:`\beta=1-B_\mathrm{min}/B`, define its cumulative distribution

.. math::

   F_r(b) = \frac{\int_{\beta(\theta)\le b}\mathcal J B\,\mathrm{d}\theta}
                  {\int\mathcal J B\,\mathrm{d}\theta}.

The full model integrates over :math:`z=F_r(\beta)` and local primary
pitch. A field-aligned primary has outgoing reference pitch satisfying
:math:`\xi_0^2=\chi^2+(1-\chi^2)\beta` with :math:`\chi=\xi^\star`.
Its probability in a pitch interval is a difference of two CDF values,
after reflecting the negative pole and accounting for trapped orbits.
A constant field gives a step at each pitch face. DREAM integrates
the two sides separately, including on very narrow pitch cells.

The following settings give the defaults, also used for missing entries
in older settings files.

.. code-block:: python

   ds.eqsys.n_re.setBoltzmannQuadrature(poloidal=8, pitch=8, scattering_resolution=40, cdf_nodes=257)

.. list-table::
   :header-rows: 1

   * - Setting
     - Models
     - Meaning
   * - ``cdf_nodes``
     - All
     - Number of samples in the field CDF, including endpoints, at least 2.
       A constant field needs no table.
   * - ``scattering_resolution``
     - All
     - Inverse maximum scattering angle step in radians. A positive integer.
       Start at 40 and double it to check convergence.
   * - ``poloidal``
     - Full
     - Gauss order per panel in cumulative probability, at least 1.
       The setting retains its historical name.
   * - ``pitch``
     - Full
     - Gauss order per panel in local primary pitch, at least 1.
   * - ``linear_pitch``
     - Full
     - Experimental linear reconstruction of the incident distribution
       from pitch cell averages. The default is ``False``.

For a smooth distribution that varies rapidly near a pole, try

.. code-block:: python

   ds.eqsys.n_re.setBoltzmannQuadrature(linear_pitch=True)

Within each passing or trapped branch, DREAM joins reconstructed values
at neighbouring pitch centres and continues the end slopes to the branch
faces. Cells that straddle an orbit boundary and isolated cells keep a
constant distribution. A tridiagonal solve at each primary momentum
preserves the finite-volume inventories. The CDF quadrature accumulates
both slope moments with the constant term during initialization. CH and RP
already prescribe the primary pitch and ignore this setting.

.. warning::

   Linear reconstruction preserves the integrated gain in each secondary
   momentum cell but can produce a negative local gain for narrow beams or
   sharp cutoffs. The default constant scheme is preferable when positivity
   is important. Check the signed source and refine the kinetic pitch grid
   when testing linear reconstruction.

For a convergence test, double ``scattering_resolution`` at fixed kinetic
grids. For example, use the following call for the first refinement.

.. code-block:: python

   ds.eqsys.n_re.setBoltzmannQuadrature(scattering_resolution=80)

The setting :math:`K` controls the spacing in scattering angle
:math:`\alpha=\arccos\chi`. For resolved full Møller primaries, the local
step before accounting for narrow polar cells is

.. math::

   h_\alpha = K^{-1} \max\left(\tfrac14,
       \sqrt{\chi^2 + (1-\chi^2)\beta_{\max}(r)}\right).

It is bounded by :math:`1/K` radian, including on coarse pitch grids.
DREAM constructs each radial table separately. Its spacing approaches
the cylindrical rule as the local field variation goes to zero.
The narrower primary polar cell has angular width :math:`\delta`.
The step is limited to :math:`\delta\min(1,40/K)` to keep neighbouring
cones overlapping. Above the default resolution, doubling :math:`K`
halves this limit too. Reducing :math:`K` below 40 may have little
effect where the polar cell already limits the step.

On a very fine forward pitch grid, a single narrow primary cell can
introduce hundreds of contacts. For :math:`\delta < 1/160` radian,
Full compares the sample counts of the linear and quadratic contact
tables at the default resolution. It uses contacts only when they
require fewer samples. Changing :math:`K` at fixed grids preserves
this choice. For a slow Full table, DREAM reports progress after
about ten seconds and then at one-minute intervals. To see the
interpolation and sample count before each table starts, enable
timing output with ``ds.output.setTiming(stdout=True)``.
The interpolation in scattering angle is independent of the primary
reconstruction selected by ``linear_pitch``.

CH and RP split the table at **every** pitch-face contact at both field
extrema, including contacts at the trapped boundary. In a constant
field one interior sample per interval integrates each step exactly.
In a varying field the contact intervals are further subdivided with
points concentrated near their ends.

A positive legacy ``nxi`` requests the previous quadratic contact mesh
with ``nxi // 2`` base panels. Older files containing ``nxi=0`` use the
new default. Calling ``setBoltzmannQuadrature()`` resets all quadrature
settings. To switch an existing script to the new rule, remove ``nxi``
and pass any other nondefault quadrature settings in the same call.

Check the shape of the source near the runaway boundary as well as a
moment sensitive to the runaway region. The total number of births is
insensitive to redistribution errors. Increasing :math:`K` only refines
the scattering table. Convergence of the field CDF, the two full-model
quadrature orders and the kinetic grids must be checked separately.

Boltzmann gain model
********************

The default is the full Møller gain (``BOLTZMANN_MODEL_FULL_MOLLER``).
To use the finite-energy Chiu--Harvey approximation in Boltzmann avalanche
mode, select

.. code-block:: python

   from DREAM.Settings.Equations.RunawayElectrons import BOLTZMANN_MODEL_CHIU_HARVEY

   ds.eqsys.n_re.setBoltzmannModel(BOLTZMANN_MODEL_CHIU_HARVEY)

The source replaces the incident pitch distribution at each momentum and
radius by two field-aligned populations. Positive and negative passing
primaries are assigned to :math:`\xi_{01}=+1` and :math:`\xi_{01}=-1`,
respectively. The represented trapped population is split equally between
the two poles. A cell containing more than one orbit type is split using
their orbit measures, with the total weight fixed by the stored cell volume.
The signs come from the primary distribution, independently of the electric
field. The kinetic distribution still evolves on its original grid.

CH is the **field-aligned primary limit**. At fixed primary momentum
the two pole weights sum to the original inventory. The energy kernel,
outgoing cutoff, half-energy boundary and flux integration over
the receiving momentum cell are identical to the full calculation.
Consequently the two models agree on the resolved birth rate at fixed
primary distribution, even when their pitch profiles differ.

Rosenbluth--Putvinski gain
**************************

Boltzmann RP takes the **infinite primary energy limit of CH**.
Set :math:`v_1/c=1` and :math:`\chi=p/(\gamma+1)` and remove the
half-energy bound. The pole distribution is integrated with the limiting
flux over each outgoing momentum cell. To select this model, use

.. code-block:: python

   from DREAM.Settings.Equations.RunawayElectrons import BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI

   ds.eqsys.n_re.setBoltzmannModel(BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI)
   ds.eqsys.n_re.setAvalanchePrimaryThreshold(0.8)

Set a finite positive primary threshold, ``p_re``, in units of
:math:`m_e c`. There is no default. Resolved incident electrons contribute
above this threshold, including a fraction of a cell when the threshold
cuts through it. Each counted electron contributes to the full
infinite-energy spectrum. The outgoing cutoff is still ``pCutAvalanche``.

The resolved primary density uses the Chiu--Harvey passing/trapped pole split.
It is added to the common off-grid source described below. The threshold
applies only to resolved primaries; it is neither required nor used by the
full Møller and Chiu--Harvey models.

DREAM tabulates the two resulting spectra on grid rebuilds. Only their
densities change between time steps. To isolate the infinite-energy
approximation, compare identical incident populations above the chosen
threshold and subtract the common off-grid contribution. A threshold
that excludes populated cells changes the primary inventory as well.
The separate ``AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI`` keeps its legacy
source and does not use these Boltzmann settings.

.. _ds-eqsys-n_re-boltzmann-external:

Common off-grid population
**************************

Every Boltzmann model uses the same positive-pole, infinite-energy RP gain
for primaries above the outermost kinetic grid. Its density is

.. math::

   n_{\mathrm{ext}} = \max\!\left(0, n_{\mathrm{re}}^{\mathrm{prev}}
      - \int f_{\mathrm{re}}^{\mathrm{prev}}\,\mathrm{d}^3p\right),

with the integral omitted when the runaway grid is disabled. The full
runaway-grid inventory is subtracted, including electrons below the RP
primary threshold. Both quantities use the previous integration step.
The target density ``n_tot`` is evaluated at the current step.

The entire off-grid population contributes at :math:`\xi_{01}=+1`,
independently of the electric field. This is a fixed forward-beam closure;
changing the sign of the field does not rotate that population. Resolved
CH and RP primaries retain their two-pole split. At least one kinetic
p-xi grid is required, and an enabled runaway grid must evolve its distribution.

The common spectrum supplies births on both kinetic grids and above the
outermost momentum face. Births on the runaway grid and beyond it enter
``n_re`` exactly once. Hot-tail-grid births enter ``n_re`` through the
existing inter-grid or outer-boundary flux. The particle-source balance
includes all of these births with the same primary density and spectrum.

This source is a gain term. The legacy matching to an analytic growth or
decay rate in subcritical fields is no longer used by Boltzmann models.
The upper boundary is unchanged: there is no new two-way transfer or
slowing-down model for the off-grid population. The separate legacy
``AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI`` retains its existing behavior.

Boltzmann diagnostics
*********************

For every Boltzmann model, the optional kinetic quantities are:

* ``hottail/C_boltz`` and ``runaway/C_boltz``: the **total** gain from resolved
  and off-grid primaries.
* ``hottail/C_boltz_external`` and ``runaway/C_boltz_external``: the part
  produced by off-grid primaries alone. Subtract it from ``C_boltz`` to
  recover the resolved-primary gain, including in RP mode.
* ``S_ava``: retained as an alias for ``C_boltz_external`` in Boltzmann mode.
  Its legacy RP meaning is unchanged outside Boltzmann mode.

The fluid quantities ``n_ava_external`` and ``n_ava_external_raw`` record
the previous-step off-grid density used by the source and its value before
the nonnegative floor, respectively. ``n_ava_primary`` is available in RP
mode only and includes its admitted resolved primaries. These are source
weights, not current-time population histories. ``gammaAvaAboveGrid`` is
the direct birth rate above the outermost kinetic face, excluding boundary
flux. For RP it includes both admitted resolved and off-grid parents;
for full Møller and CH, only off-grid parents can produce such births.


Dreicer
^^^^^^^
The first runaway mechanism to be discovered is the so-called *Dreicer runaway
mechanism* which occurs in a plasma as soon as a sufficiently strong electric
is applied. The electric field immediately accelerates all electrons with
momentum :math:`p > p_{\rm c}` to even higher momentum, leaving a "gap" in the
electron distribution function. Since collisions seek to maintain the Maxwellian
form for the distribution, the electrons soon reorganize to replace the
accelerated electrons. However, the new electrons which diffused to fill in the
gap now find themselves with a momentum :math:`p > p_{\rm c}` and are thus also
immediately accelerated to higher energy. This leads to gradual diffusive leak
of particles into the runaway region.

Since the Dreicer mechanism is naturally obtained as the balance between
collisions and electric field acceleration, the mechanism is automatically and
always present in all kinetic simulations. To enable Dreicer generation in pure
fluid simulations, the options described in the table below are available.

+---------------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| Option                                | Description                                                                                                                                                                              |
+=======================================+==========================================================================================================================================================================================+
| ``DREICER_RATE_DISABLED``             | Do not include Dreicer generation in the simulation.                                                                                                                                     |
+---------------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``DREICER_RATE_CONNOR_HASTIE_NOCORR`` | Use the formula derived by `Connor and Hastie (1975) <https://doi.org/10.1088/0029-5515/15/3/007>`_, excluding the relativistic corrections (valid in the limit :math:`E\gg E_{\rm c}`). |
+---------------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``DREICER_RATE_CONNOR_HASTIE``        | Use the full formula derived by `Connor and Hastie (1975) <https://doi.org/10.1088/0029-5515/15/3/007>`_.                                                                                |
+---------------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``DREICER_RATE_NEURAL_NETWORK``       | Use the neural network constructed by `Hesslow et al (2019) <https://doi.org/10.1017/S0022377819000874>`_.                                                                               |
+---------------------------------------+------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+

Example
*******
The following example illustrates how to enable the kinetic runaway source term:

.. code-block:: python

   import DREAM.Settings.Equations.RunawayElectrons as Runaways

   ds = DREAMSettings()
   ...
   ds.eqsys.n_re.setDreicer(Runaways.DREICER_RATE_NEURAL_NETWORK)


Tritium
^^^^^^^
Runaway electrons can be generated when tritium decays into helium-3 via the
beta decay process

.. math::

   \mathrm{T} \to \ ^3_2\mathrm{He} + \mathrm{e}^- + \bar{\nu}_{\rm e}.

The corresponding fluid runaway rate is given by

.. math::

   \left( \frac{\mathrm{d} n_{\rm RE}}{\mathrm{d} t} \right)_{\rm T} \approx
   \ln 2 \frac{n_{\rm T}}{\tau_{\rm T}} F_\beta\left( \gamma_{\rm c} \right),

and the kinetic source rate by

.. math::

   \left( \frac{\mathrm{d} f}{\mathrm{d} t} \right)_{\rm T} \approx
   \frac{\ln 2}{4\pi } \frac{n_{\rm T}}{\tau_{\rm T}}\frac{1}{p^2} f_\beta\left( \gamma \right)m_{\rm e}c^2\frac{p}{\gamma},

where :math:`n_{\rm T}` is the tritium density, :math:`\tau_{\rm T} = 4500\pm 8`
days is the tritium half-life, :math:`f_\beta(\gamma)` is the beta energy spectrum 
and :math:`F_\beta(\gamma_{\rm c})` denotes the fraction of beta electrons generated with 
an energy above the critical energy :math:`\gamma_{\rm c}` for runaway to occur. 

The following settings are used to control the tritium source mode:

+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------+
| Option                    | Description                                                                                                                       |
+===========================+===================================================================================================================================+
| ``TRITIUM_MODE_NEGLECT``  | Do not include generation from tritium beta decay in the simulation.                                                              |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------+
| ``TRITIUM_MODE_FLUID``    | Use the fluid runaway rate, model described in `Martin-Solis NF (2017) <https://doi.org/10.1088/1741-4326/aa6939>`_.              |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------+
| ``TRITIUM_MODE_KINETIC``  | Use the kinetic source rate, model described in `Ekmark JPP (2024) <https://doi.org/10.1017/S0022377824000606>`_.                 |
+---------------------------+-----------------------------------------------------------------------------------------------------------------------------------+

Tritium runaway generation is enabled with the ``setTritium()`` method of the
``RunawayElectrons`` object, but it is necessary to also provide a tritium ion
species in the :ref:`ions interface <ds-eqsys-ions-tritium>`. The user must make
sure to specify ``tritium=True`` when adding the tritium ion to the simulation
using the ``addIon()`` method.


.. note::

   It is possible to include multiple tritium populations in the simulation,
   simply by providing ``tritium=True`` when adding each of them.

Example
*******
The following example illustrates how to enable the tritium decay runaway
mechanism in a DREAM simulation:

.. code-block:: python

   import DREAM.Settings.Equations.IonSpecies as Ions
   import DREAM.Settings.Equations.RunawayElectons as Runaways

   ds = DREAMSettings()
   ...
   # Include source term in equation for n_re
   ds.eqsys.n_re.setTritium(tritium=Runaways.TRITIUM_MODE_FLUID)

   # Add tritium ion species to list of ions
   ds.eqsys.ions.addIon('T', Z=1, iontype=Ions.IONS_DYNAMIC, n=2e19, tritium=True)


Compton
^^^^^^^
Runaway generation by Compton scattering is modelled via the Klein-Nishina differential
cross section :math:`\frac{{\rm d}\sigma}{{\rm d}\Omega}(p,E_\gamma)` depends on the momentum 
and the incident-photon energy :math:`E_\gamma`. Using the fluid Compton generation, 
this source is integrated over the runaway region :math:`p>p_c`, analogous to the tritium 
and avalanche calculations. The integrated cross section is given by Equation (29) in
`Martin-Solis NF (2017) <https://doi.org/10.1088/1741-4326/aa6939>`_
, and this total cross section :math:`\sigma(p_c,\,E_\gamma)` depends on plasma parameters 
through :math:`p_c`. For both the fluid and kinetic Compton generation models, the net 
generation rates are consequently obtained as the integrals of the Klein-Nishina or total 
cross section over the photon energy spectrum :math:`\Phi(E_\gamma)`
(where we assume that bound and free electrons are equally susceptible to 
Compton scattering). 

Accordingly, the fluid runaway rate is given by

.. math::
   \left(\frac{\partial n_\mathrm{RE}}{\partial t}\right)_\mathrm{Compton} 
   = n_\mathrm{tot} \int \Phi \sigma \, \mathrm{d}E_\gamma

and the kinetic source rate by

.. math::
   \left(\frac{\partial f}{\partial t}\right)_\mathrm{Compton} 
   = \frac{n_\mathrm{tot}}{4\pi}\frac{1}{p^2} \int \Phi \frac{{\rm d}\sigma}{{\rm d}\Omega}
   \frac{p/\gamma}{E_\gamma/m_{\rm e} c + 1 - \gamma} \, \mathrm{d}E_\gamma .

Following Martin-Solis Eq (24), we model the photon energy spectrum with 

.. math::
   \Phi = \Phi_0 \frac{\exp[ - \exp(-z) - z + 1 ]}{5.8844 m_{\rm e} c^2} 

where :math:`\Phi_0 = \int \Phi \,\mathrm{d}E_\gamma` is the total photon gamma flux.
For ITER, according to Martin-Solis, this value is :math:`\Phi_0 \approx 10^{18}\,\mathrm{m}^{-2}\mathrm{s}^{-1}`
during the nuclear phase.
We use :math:`z = [C_1 + \ln(E_\gamma\,[\rm{MeV}])]/C_2 + C_3(E_\gamma\,[\rm{MeV}])^2`, where :math:`C_1,\ C_2` and :math:`C_3`
are free positive parameters used to determine the shape of the photon flux spectrum. The Compton fitting tool can
be used to fit these parameters to data of this spectrum, otherwise the default values are the ones used by 
Martin-Solis, i.e. :math:`C_1 = 1.2`, :math:`C_2 = 0.8` and :math:`C_3 = 0`.

Note 
that with the kinetic source rate, the electrons will be added to the kinetic grids, when 
possible. If the runaway grid is not activated, the generation of runaways above the upper
limit of the hot-tail grid will be integrated, as with the fluid runaway rate, from the upper
limit of the hot-tail grid.

The following settings are used to control the Compton source mode:

+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| Option                            | Description                                                                                                                                           |
+===================================+=======================================================================================================================================================+
| ``COMPTON_MODE_NEGLECT``          | Do not include Compton scattering in the simulation.                                                                                                  |
+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COMPTON_MODE_FLUID``            | Use the fluid runaway rate, model described in `Martin-Solis NF (2017) <https://doi.org/10.1088/1741-4326/aa6939>`_, with tuneable total photon flux. |
+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COMPTON_MODE_KINETIC``          | Use the kinetic source rate, model described in `Ekmark JPP (2024) <https://doi.org/10.1017/S0022377824000606>`_, with tuneable total photon flux.    |
+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COMPTON_MODE_ITER_DMS_FLUID``   | Short-hand for ``COMPTON_MODE_FLUID`` with the ITER DMS photon flux density given by Martin-Solis.                                                    |
+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COMPTON_MODE_ITER_DMS_KINETIC`` | Short-hand for ``COMPTON_MODE_KINETIC`` with the ITER DMS photon flux density given by Martin-Solis.                                                  |
+-----------------------------------+-------------------------------------------------------------------------------------------------------------------------------------------------------+

Example
*******

The fluid Compton source can be activated following this example: 

.. code-block:: python 

   import DREAM.Settings.Equations.RunawayElectons as Runaways

   ds = DREAMSettings()

   Phi0 = 1e18 # total photon flux in units of m^-2 s^-1, typical of ITER
   c_1 = 1.2
   c_2 = 0.8
   c_3 = 0.
   ds.eqsys.n_re.setCompton(compton=Runaways.COMPTON_MODE_FLUID, 
                                    photonFlux=Phi0, C1=c_1, C2=c_2, C3=c_3)

If one is simulating ITER specifically, it is possible to instead just do

.. code-block:: python

   import DREAM.Settings.Equations.RunawayElectrons as Runaways

   ds = DREAMSettings()

   # Equivalent to the above example
   ds.eqsys.n_re.setCompton(compton=Runaways.COMPTON_MODE_ITER_DMS_FLUID)

The photon flux can also be specified as a function of time. In this case, the
photon flux should be given as a 1D array along with a equally shaped time
vector:

.. code-block:: python

   import DREAM.Settings.Equations.RunawayElectrons as Runaways

   ds = DREAMSettings()

   Phi0 = 1e18
   Phi = np.ones((4,)) * Phi0
   t = np.zeros(Phi.shape)

   t[1] = 5e-3
   t[2] = 6e-3
   t[3] = 1e3
   
   Phi[2:] /= 1e3

   # Set photon flux density (in units of m^-2 s^-1)
   ds.eqsys.n_re.setCompton(compton=Runaways.COMPTON_MODE_FLUID, photonFlux=Phi, photonFlux_t=t)


Hottail
^^^^^^^
A fluid model for hottail generation is implemented based on the Master's thesis 
of `Ida Svenningsson (2020) <https://odr.chalmers.se/handle/20.500.12380/300899>`_.
DREAM mainly utilizes the theory of Section 4.2 in the thesis, using the same 
approximations as used in 'ISOTROPIC' (Nxi=1) kinetic mode. 

The hottail runaway generation rate is given by

.. math::

   \frac{\partial n_{\rm re}}{\partial t} = - 4 \pi p_c^2 \dot{p}_c f_0(p_c)

where :math:`p_c` is the critical runaway momentum, :math:`\dot{p}_c` its time 
rate of change and :math:`f_0` is the angle-averaged electron distribution 
evaluated at the critical momentum. In this hottail model, the critical momentum 
is found from the angle-averaged kinetic equation in the Lorentz limit of strong 
pitch-angle scattering:

.. math::

   0 = \frac{1}{3}\left(\frac{E}{E_c}\right)^2 \frac{1}{1+Z_{\rm eff}} \frac{p^3}{\gamma} \frac{\partial f_0}{\partial p} + \frac{\gamma^2}{p^2}f_0,

which for a given distribution :math:`f_0` is solved numerically for the critical 
momentum :math:`p=p_c`. Here we assume that only pitch-angle scattering, electric
field acceleration and collisional slowing down contributes to the electron dynamics.
We have taken the non-relativistic limit of the equation, and neglected screening
corrections which requires a high effective charge in order to be accurate (typically
satisfied during the thermal quench with high-Z material injection). 

The distribution function :math:`f_0` is taken as the analytical hot electron 
distribution described in :ref:`HotElectronDistribution<ds-eqsys-fhot>`.

The following hot tail settings are supported:

+----------------------------------+------------------------------------------------------------------+
| Option                           | Description                                                      |
+==================================+==================================================================+
| ``HOTTAIL_MODE_DISABLED``        | Do **not** include hottail generation in the simulation.         |
+----------------------------------+------------------------------------------------------------------+
| ``HOTTAIL_MODE_ANALYTIC``        | TODO (the low-Z limit, Section 4.1.3 in Svenningsson's thesis)   |
+----------------------------------+------------------------------------------------------------------+
| ``HOTTAIL_MODE_ANALYTIC_ALT_PC`` | The high-Z limit from Section 4.2 in Svenningsson's thesis       |
+----------------------------------+------------------------------------------------------------------+


Example
*******
The hottail generation can be activated if and only if ``f_hot`` is in ``analytical`` mode.

.. code-block:: python 

   import DREAM.Settings.Equations.RunawayElectons as Runaways

   ds = DREAMSettings()

   # Set f_hot mode to analytical and provide initial profiles 
   ds.hottailgrid.setEnabled(False)
   # rn, n0, rT, T0 = ...  get profiles of density and temperature
   ds.eqsys.f_hot.setInitialProfiles(rn0=rn, n0=n0, rT0=rT, T0=T0)

   ds.eqsys.n_re.setHottail(Runaways.HOTTAIL_MODE_ANALYTIC_ALT_PC)



.. _ds-eqsys-n_re-Eceff:

Effective critical electric field
-----------------------------------
DREAM allows the effective critical electric field to be calculated following
the method outlined in `Hesslow PPCF (2018) <https://doi.org/10.1088/1361-6587/aac33e>`_,
which has here been generalized to the case of tokamak geometry 
(i.e. inhomogeneous magnetic fields). The algorithm DREAM implements is relatively
involved, and therefore we briefly describe the method here.


Theory
^^^^^^
Following `Hesslow PPCF (2018) <https://doi.org/10.1088/1361-6587/aac33e>`_ an analytical
expression for the runaway pitch distribution can be obtained under the assumption that 
energy fluxes are negligible compared with pitch fluxes, which is expected to be valid 
near the maximum runaway momentum where energy losses balance the electric field acceleration.

This gives

.. math::

   f_\mathrm{RE} \propto \exp \left[ - \int_{\xi_0}^1 \frac{\{A_{\xi_0}\}}{\{ D_{\xi_0\xi_0} \} } \mathrm{d}\xi_0' \right]

where it is assumed that the dominant bounce averaged terms are the pitch component of the electric field term :math:`A_{\xi_0}` and 
the pitch-angle scattering coefficient :math:`D_{\xi_0\xi_0}`. The exponent can be written in the familar form 

.. math::

   \frac{\{A_{\xi_0}\}}{\{ D_{\xi_0\xi_0} \} } = A g(\xi_0)

where in the cylindrical theory :math:`A = 2eE/(p\nu_D)` and :math:`g = 1-\xi_0`, but in the general case we have

.. math::
   
   A = \frac{2 e \left\langle \boldsymbol{E} \cdot \boldsymbol{B} \right\rangle }{ p \nu_D B_\mathrm{min} }

and :math:`1-\xi_0` is replaced by the function

.. math::

   g = \begin{cases}
      H(\xi_0,\,1), & \xi_T < \xi_0 \leq 1 \\
      H(\xi_T,\,1), & -\xi_T \leq \xi_0 \leq \xi_T \\
      H(\xi_T,\,1) + H(\xi_0, -\xi_T), & -1 \leq \xi_0 < -\xi_T
   \end{cases}

where we introduce the auxiliary function

.. math::

   H(\xi_1,\,\xi_2) = \int_{\xi_1}^{\xi_2} \frac{\xi_0}{\langle \xi \rangle} \mathrm{d}\xi_0

By integrating the kinetic equation over :math:`\mathrm{d}\xi_0 \mathcal{V}'/V'`, it takes the form 

.. math::

   \frac{\partial F_0}{\partial t} + \frac{\partial (U(p)F_0)}{\partial p} = 0

where the distribution-bounce averaged momentum flow (i.e. net acceleration) :math:`U(p)` is 

.. math::

   U = \frac{ \int \mathcal{V}' \{A_p\} f_\mathrm{RE} \, \mathrm{d}\xi_0}{\int \mathcal{V}' f_\mathrm{RE} \, \mathrm{d}\xi_0} 
   = \frac{ \int \mathcal{V}' \{A_p\} e^{-A(p)g(\xi_0)} \, \mathrm{d}\xi_0}{\int \mathcal{V}' e^{-A(p)g(\xi_0)} \, \mathrm{d}\xi_0}.

In the DREAM calculation we account for the contributions from electric field acceleration, synchrotron losses
and slowing down (collisional with screening effect plus mean-force bremsstrahlung loss) using the exact 
advection terms that would be included in a regular ``SUPERTHERMAL`` simulation. 

The critical effective field :math:`E_c^\mathrm{eff}` is then defined as the minimum value of the electric field 
for which there exists a real solution to :math:`U(p) = 0`. That is,

.. math::

   E_c^\mathrm{eff} = \mathrm{min}\Biggl( \frac{\left\langle\boldsymbol{E}\cdot\boldsymbol{B}\right\rangle}{\sqrt{\left\langle B^2 \right\rangle}}  ~ \Bigg| ~ U(p) = 0  \Biggr)

Algorithm
^^^^^^^^^
The critical field calculation has two main steps: initialisation of splines (typically once per simulation), 
and solution of the optimization problem for :math:`E_c^\mathrm{eff}` (at each time step or iteration of the solver).

Initialisation of splines
*************************
Since flux surface averages are significantly more expensive to evaluate than splines, and it is typically sufficient 
for us to resolve the critical field with a relative tolerance of approximately :math:`10^{-3}`, it has proven effective
to create 1D splines (one at each radius) over quantities involving flux-surface or bounce averages (where relatively 
sparse splines are sufficient, sampling only tens of points). 

First, we spline the exponent of the pitch distribution :math:`\xi_0 / \langle \xi \rangle` on a uniform :math:`\xi_0` 
grid. This allows the :math:`g` function to be evaluated efficiently using routines for exact integration of a spline.

Secondly, we identify that all advection terms of interest can be factorised on the form :math:`A_p = a_p(p) \hat{A}_p(\xi_0,\,\theta)` 
where the prefactor depends only on momentum and the remainder only on pitch and poloidal angle. Then, the bounce-average 
of the pitch-dependent part of each advection term :math:`\{\hat{A}_p\}` is splined on a uniform pitch grid in the interval 
:math:`\xi_0 \in [0,1]` since all advection terms of interest are either symmetric or anti-symmetric.

Finally, these steps allow rapid calculation of a spline of the distribution-bounce average of :math:`\hat{A}_p` for each
advection term, sampled in the mapped variable :math:`X = A^2/(1+A)^2 \in [0,\,1]` (in which the functions are 
smoothly varying all the way up to the limit of :math:`A=\infty` corresponding to all runaways having :math:`\xi=1`), 
where :math:`A` is the pitch distribution width parameter appearing in the exponent of :math:`f_\mathrm{RE}`.

This procedure allows the geometric part of the acceleration function :math:`U(p)` to be evaluated essentially for free,
with only the momentum (and unknown-quantity) dependent prefactors requiring further computation, most of which is spent 
on the slowing-down frequency :math:`\nu_s`.


Optimization problem
********************
We solve for the critical field as a nested optimization problem, where the outer layer is the 
one-dimensional root finding problem 

.. math::
   U_e\left(\left\langle \boldsymbol{E}\cdot\boldsymbol{B} \right\rangle\right) = 0,

where :math:`U_e` is the extremum of :math:`U(p)` with respect to :math:`p` 
at a given :math:`\left\langle \boldsymbol{E}\cdot\boldsymbol{B} \right\rangle`. This is solved 
with an unbounded secant method (Newton's method with the numerical derivative taken between 
successive iterations), where the initial guess in each solve is that :math:`E_c^\mathrm{eff}/E_c^\mathrm{tot}`
is constant in time.

The inner layer is the minimization problem 

.. math::
   U_e = \mathrm{min}_p (-U(p))

where the electric field is provided from the outer layer. This is solved using the bounded Brent's method
implemented in the ``gsl_root`` library, requiring an interval in :math:`p` to be given which contains the minimum.
This is done by choosing a narrow interval :math:`p_\mathrm{opt} \times (1 \pm 0.02)`, where :math:`p_\mathrm{opt}`
is the optimum from the previous solve. If the interval does not contain the minimum, it is expanded until a minimum 
is enclosed -- this is typically needed less than once in a thousand solves.


Settings
^^^^^^^^
The model used for :math:`E_c^\mathrm{eff}` is controlled with the following settings:

+------------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------+
| Option                             | Description                                                                                                                                       |
+====================================+===================================================================================================================================================+
| ``COLLQTY_ECEFF_MODE_EC_TOT``      | Use the approximation :math:`E_c^\mathrm{eff} = E_c^\mathrm{tot}`                                                                                 |
+------------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COLLQTY_ECEFF_MODE_CYLINDRICAL`` | Uses the analytical model Eq (23-24) in `Hesslow PPCF (2018) <https://doi.org/10.1088/1361-6587/aac33e>`_                                         |
+------------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COLLQTY_ECEFF_MODE_SIMPLE``      | ``FULL`` but replacing :math:`\frac{\xi_0'}{\langle \xi'\rangle} = 1` for passing and :math:`0` for trapped electrons in the pitch distribution.  |
+------------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------+
| ``COLLQTY_ECEFF_MODE_FULL``        | Full model outlined above                                                                                                                         |
+------------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------------+

.. warning::

   The ``FULL`` involves the computation of bounce averages which means that
   this model is not available in magnetic fields with multiple minima/maxima.
   For details regarding why, please see :ref:`radgrid-restrictions`.

.. note::
   In typical scenarios with toroidal geometry, we observe discrepencies 
   of up to 2% between modes ``FULL`` and ``SIMPLE``, less than 10% 
   with ``CYLINDRICAL`` and over 50% with ``EC_TOT``.

.. note::
   ``SIMPLE`` takes essentially the same computation time as ``FULL``,
   and is therefore not recommended except for benchmarking or in magnetic
   fields where bounce averages cannot be performed (i.e. with multiple
   minima/maxima along one or more magnetic field lines). Compared with the
   simpler models ``EC_TOT`` and ``CYLINDRICAL``, ``FULL`` can make especially
   fluid simulations substantially slower.

Example
^^^^^^^
An example of how the mode for the critical effective field can be set to ``CYLINDRICAL`` is given below:


.. code-block:: python 

   import DREAM.Settings.Equations.RunawayElectons as Runaways

   ds = DREAMSettings()

   ds.eqsys.n_re.setEceff(RunawayElectrons.COLLQTY_ECEFF_MODE_CYLINDRICAL)


.. _ds-eqsys-n_re-negativeE:

Negative electric fields
------------------------
Runaway generation is generally treated correctly regardless of the sign of the
sign of the electric field in DREAM. One exception occurs for the avalanche
source when the electric field *changes* sign during the simulation. In this
case, in default mode, the sign change may cause excessive avalanching in the
new direction of the electric field. To resolve this issue, the density of
runaways travelling anti-parallel to the magnetic field (called `n_re_neg` in
the code) can be introduced in the system. When this is done, the kinetic
avalanche source is automatically modified to account for whether runaways are
travelling parallel or anti-parallel to the magnetic field.

.. note::

   Tracking the direction of motion of the runaways requires the runaway grid
   to enabled.

The density of runaway electrons travelling anti-parallel to the magnetic field
is defined as

.. math::

   \left\langle n_{\rm re}^{\rm neg}\right\rangle = 
       \frac{1}{V'}\int_{p_{\rm re}}^{-\infty} \int_{-1}^1 f_{\rm re}
       \mathcal{V}'\,\mathrm{d}\xi_0 \mathrm{d} p.

The avalanche source term in the kinetic equation is then modified to become

.. math::

   S(n_{\rm re}) \to S^{+}(n_{\rm re}) - S^{+}(n_{\rm re}^{\rm neg}) + S^{-}(n_{\rm re}^{\rm neg})

where the superscript sign indicates whether the source creates electrons in the
parallel (+) or anti-parallel (-) direction (corresponding to positive and
negative values of :math:`\xi_0` respectively). In the default source, the
avalanche electrons are created in the direction instantaneously parallel to the
electric field.

Example
^^^^^^^
To include the density of anti-parallel runaways, simply do the following:

.. code-block::

   from DREAM import DREAMSettings

   ds = DREAMSettings()
   ...
   ds.eqsys.n_re.setNegativeRunaways(True)


Transport
---------
DREAM allows the user to prescribe transport in a few different ways to the
runaway density.

.. note::

   When ``f_re`` is solved kinetically, radial transport of runaway electrons
   (including the frozen current mode) must be set for ``f_re``, and the
   corresponding transport of ``n_re`` (the momentum integral of the ``f_re``
   transport) is added automatically. DREAM stops with an error if transport
   is set for ``n_re`` in this case. The transport settings below apply when
   ``n_re`` is solved without ``f_re``.

Arbitrary spatially varying advection/diffusion
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Arbitrary advection and diffusion coefficients :math:`A_{r}=A_{r}(t,r)` and
:math:`D_{rr}=D_{rr}(t,r)` can be provided to DREAM through the regular radial
transport settings interface. Coefficients must obey the same rules as all other
prescribed spatiotemporal quantities in DREAM, i.e. they can either be given as
scalars (assumed constant in time/uniform in radius), as functions of only one
of the time and radius coordinates, or as functions of both coordinates.

.. code-block:: python

   import numpy as np
   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   D0   = 10
   tDrr = np.linspace(0, 1)
   rDrr = np.linspace(0, a)

   # Generate matrix representing diffusion coefficient Drr(t,r)
   T, R = np.meshgrid(tDrr, rDrr)
   Drr  = D0 * np.sin(np.pi*T) * (1-R)

   # Prescribe diffusion coefficient
   ds.eqsys.n_re.transport.prescribeDiffusion(drr=Drr, t=tDrr, r=rDrr)
   # Specify boundary condition (assume n_re=0 outside plasma)
   ds.eqsys.n_re.transport.setBoundaryCondition(Transport.BC_F_0)

.. note::

   A list of available boundary conditions can be found on the page
   :ref:`ds-eqsys-distfunc`.

Rechester-Rosenbluth diffusion
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
The runaway density can be given a Rechester-Rosenbluth diffusion coefficient
for electrons moving at the speed of light,

.. math::

   D_{rr} = \pi qR_0 c\left(\frac{\delta B}{B}\right)^2,

where the magnetic perturbation level :math:`\delta B/B` is prescribed,
:math:`q` is the safety factor and :math:`R_0` the major radius. DREAM does not
calculate :math:`q` from the current profile. The product :math:`qR_0` can be
given (in metres, constant) with the ``qR0`` argument of
``setMagneticPerturbation()``. Otherwise DREAM uses :math:`q=1` and the major
radius of the radial grid, or :math:`qR_0=1\,\mathrm{m}` in cylindrical
geometry, where the grid has no major radius.

.. code-block:: python

   ds.eqsys.n_re.transport.setMagneticPerturbation(dBB=1e-3, qR0=6)
   ds.eqsys.n_re.transport.setBoundaryCondition(Transport.BC_F_0)

Momentum-dependent advection/diffusion (Svensson transport)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
A model accounting for the momentum-dependence of the runaway transport
coefficients during avalanche-dominated runaway generation was developed by
`Svensson et al. (2021) <https://doi.org/10.1017/S0022377820001592>`_. The
model assumes that the distribution function takes the form

.. math::

   2\pi p^2 f(r,p,\xi,t) = \frac{\hat{A}(p)}{2\sinh(\hat{A}(p))}\mathrm{e}^{\hat{A}(p)\xi} F(r,p,t)

with :math:`\hat{A}(p)=2E/(p\nu_D\tau)` and :math:`F(r,p,t)` independent of the
pitch coordinate :math:`\xi`. By integrating the kinetic equation over
:math:`\xi`, an equation for the energy distribution :math:`F` is obtained,
taking the form

.. math::

   \frac{\partial F}{\partial t} + \frac{1}{\tau}\frac{\partial}{\partial p}\left(
       U(p)F
   \right) =
   \frac{1}{r}\frac{\partial}{\partial r}r\left(
       -\left\langle A \right\rangle_\xi F +
       \left\langle D \right\rangle_\xi
       \frac{\partial F}{\partial r}
   \right),

where :math:`U(p)` is the pitch-averaged force felt by the electrons,
:math:`\tau=m_ec/(eE_c)` is the relativistic electron collision time and the
pitch average is given by

.. math::
   
    \left\langle X \right\rangle_\xi(t,r,p) =
    \int_{-1}^1\mathrm{d}\xi\,X(t,r,p,\xi)\frac{\hat{A}\mathrm{e}^{\hat{A}\xi}}{2\sinh{\hat{A}}},\\

The runaway density is then recovered by integrating over the momentum
distribution from the user-specified parameter :math:`p_\star` to :math:`\infty`

.. math::

   n_{\rm re}(t,r) = \int_{p_\star}^\infty\mathrm{d}p\,F(t,r,p).

Integrating the kinetic equation above in the same way yields a rate equation
for the runaway density:

.. math::

   \frac{\partial n_{\rm re}}{\partial t} + \frac{1}{r}\frac{\partial}{\partial r}\left( r\Gamma_0 \right) = \gamma_r n_{\rm re},

where the radial flux of runaways :math:`\Gamma_0` is given by

.. math::

   \Gamma_0 = \int_{p_\star}^\infty\left(
       \left\langle A \right\rangle_\xi F_0 -
       \left\langle D \right\rangle_\xi\frac{\partial}{\partial r}F_0
   \right)\,\mathrm{d} p.

Here, :math:`F_0` is the zeroth-order solution to :math:`F`, given by neglecting
the radial transport, and is

.. math::

   F_0(t,r,p) = n_{\rm re}(t,r)\frac{\gamma_r\tau}{E-E_c^{\rm eff}}
   \exp\left[ -\gamma_r\tau\frac{p-p_\star}{E-E_c^{\rm eff}} \right].

Settings
********
The Svensson transport requires either advection or diffusion coefficients to
be specified (or both) as functions of radius, momentum, pitch and (optionally)
time. In addition to this, the user must also specify the value to use for the
lower momentum cut-off :math:`p_\star`, typically taking to be near the critical
momentum for runaway acceleration :math:`p_c\sim 1/\sqrt{E/E_c-1}`.

.. warning::

   Simulations may be sensitive to the choice of :math:`p_\star` and so the user
   should take care and choose :math:`p_\star` wisely.
 
Coefficients should be provided as four-dimensional arrays with shape
``(nt, nr, nxi, np)``.

The transport coefficients will be interpolated in time during the simulation,
and two different methods for doing this exist: nearest interpolation (taking
the value of the coefficient closest in time to the current time) and linear
interpolation. The interpolation method is set with an argument ``interp1d`` to
the methods :py:meth:`DREAM.Settings.Transport.Transport.setSvenssonAdvection`
and :py:meth:`DREAM.Settings.Transport.Transport.setSvenssonDiffusion`.
The argument should be either ``Transport.INTERP1D_NEAREST`` or
``Transport.INTERP1D_LINEAR``.

It is also possible to interpolate in the transport coefficients using the
total plasma current as the interpolating variable rather than time. This can
be useful in situations where the transport coefficients have been generated by
a separate code (such as a 3D MHD code) and are expected to depend rather on
the plasma current than the actual time.

Example
*******
The following example illustrates how to use the Svensson transport module:

.. code-block:: python

   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   # Load transport coefficients from 3D MHD simulation output
   # (note: 'loadTransportCoefficients()' is NOT provided by the
   # DREAM Python interface)
   t, r, p, xi, A, D = loadTransportCoefficients('3D_MHD_output.h5')

   # Prescribe transport coefficients
   ds.eqsys.n_re.transport.setSvenssonAdvection(ar=A, t=t, r=r, p=p, xi=xi, interp1d=Transport.INTERP1D_LINEAR)
   ds.eqsys.n_re.transport.setSvenssonDiffusion(drr=D, t=t, r=r, p=p, xi=xi, interp1d=Transport.INTERP1D_LINEAR)

   # Specify lower momentum boundary (in units of mc)
   ds.eqsys.n_re.transport.setSvenssonPstar(pstar=0.3)

Optionally, the transport coefficients can be evolved as functions of total
plasma current, rather than time, in the following way:

.. code-block:: python

   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   # Load transport coefficients from 3D MHD simulation output
   # (note: 'loadTransportCoefficients()' is NOT provided by the
   # DREAM Python interface)
   t, r, p, xi, Ip, A, D = loadTransportCoefficients('3D_MHD_output.h5')

   # Consider A & D as functions of Ip rather than t
   # (must be called before 'setSvenssonAdvection()' and 'setSvenssonDiffusion()')
   ds.eqsys.n_re.transport.setSvenssonInterp1dParam(Transport.SVENSSON_INTERP1D_PARAM_IP)

   # Prescribe transport coefficients
   ds.eqsys.n_re.transport.setSvenssonAdvection(ar=A, Ip=Ip, r=r, p=p, xi=xi,  interp1d=Transport.INTERP1D_LINEAR)
   ds.eqsys.n_re.transport.setSvenssonDiffusion(drr=D, Ip=Ip, r=r, p=p, xi=xi,  interp1d=Transport.INTERP1D_LINEAR)

   # Specify lower momentum boundary (in units of mc)
   ds.eqsys.n_re.transport.setSvenssonPstar(pstar=0.3)


Frozen current mode
^^^^^^^^^^^^^^^^^^^
In the frozen current mode, a target plasma current :math:`I_{\rm p}` is
prescribed by the user and an associated diffusive radial transport with
coefficient :math:`D_0` is introduced. In each time step, DREAM will then adjust
:math:`D_0` such that :math:`I_{\rm p}` exactly matches its prescribed value.
This is particularly useful for simulations of experiments, where the plasma
current is often accurately known, while the radial transport is generally
poorly constrained by experimental measurements. This feature is inspired by a
similar feature in the kinetic solver LUKE.

Frozen current mode can be enabled on any transportable (particle) quantity by
calling ``setFrozenCurrentMode()``. The call takes two mandatory parameters:
(i) the type of transport to model, and (ii) the plasma current target.
Additionally, two optional parameters may be specified: (iii) the time vector
corresponding to the prescribed plasma current, if the latter is to vary in
time, and (iv) the maximum permitted value of :math:`D_0` (default: 1000 m/s^2).

If the prescribed plasma current is higher than what can be achieved with a
diffusive transport (i.e. if :math:`I_{\rm p}` is below its prescribed value in
the absence of radial transport), the diffusion coefficient is set to zero and
the target plasma current is ignored.

List of options
***************
The radial diffusion coefficient used in the frozen current mode is generally
written on the form

.. math::
   D_{rr}(r,p,\xi_0) = D_0h(r,p,\xi_0)

where the function :math:`h(r,p,\xi_0)` can take different forms. The following
forms for :math:`h(r,p,\xi_0)` are currently supported in DREAM:

+----------------------------------+-----------------------------------------+
| Name                             | :math:`h(r,p,\xi_0)`                    |
+==================================+=========================================+
| ``FROZEN_CURRENT_MODE_DISABLED`` | :math:`0`                               |
+----------------------------------+-----------------------------------------+
| ``FROZEN_CURRENT_MODE_CONSTANT`` | :math:`1`                               |
+----------------------------------+-----------------------------------------+
| ``FROZEN_CURRENT_MODE_BETAPAR``  | :math:`\beta_\parallel = v_\parallel/c` |
+----------------------------------+-----------------------------------------+

Example
*******
The following example illustrates how to use the frozen current mode:

.. code:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   Ip = 800e3   # Plasma current target (A)
   ds.eqsys.n_re.transport.setFrozenCurrentMode(
       Transport.FROZEN_CURRENT_MODE_BETAPAR,
       Ip_presc=Ip
   )

If one wishes to prescribe a time-evolving plasma current, the following call
can be made instead:

.. code:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   # Time vector
   t  = np.linspace(0, 2, 40)
   # Plasma current target (A)
   Ip = 800e3*np.linspace(0.2, 1, t.size)
   ds.eqsys.n_re.transport.setFrozenCurrentMode(
       Transport.FROZEN_CURRENT_MODE_BETAPAR,
       Ip_presc=Ip, Ip_presc_t=t
   )

In poorly confined plasmas, or situations where strong transport leads to
unstable simulations, one may want to adjust the maximum diffusion coefficient:

.. code:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   Ip = 800e3   # Plasma current target (A)
   ds.eqsys.n_re.transport.setFrozenCurrentMode(
       Transport.FROZEN_CURRENT_MODE_BETAPAR,
       Ip_presc=Ip, D_I_max=200
   )

Adaptive MHD-like transport
^^^^^^^^^^^^^^^^^^^^^^^^^^^
During the current quench of a disruption, ohmic current spikes may arise which
heat the plasma locally and drive further ohmic current (as identified
originally by
`Putvinski et al (1997) <https://doi.org/10.1016/S0022-3115(97)80056-6>`_). Such
solutions are generally undesirable, as in reality they would drive MHD 
instabilities which rapidly destroy them.

To emulate this behaviour also in DREAM, where MHD instabilities are otherwise
not accounted for, a module is available which enables three types of transport
when the total current density gradient :math:`j_{\rm tot}` exceeds a prescribed
value: runaway density (:math:`n_{\rm re}`) transport, heat
(:math:`W_{\rm cold}`) transport, and hyper-resistive diffusion
(:math:`\psi_{\rm p}`). All operators are based on the Rechester-Rosenbluth
transport model, and so the user must specify the desired magnetic perturbation
strength :math:`\delta B/B`.

When the current density gradient exceeds the prescribed value,
``grad_j_tot_max`` or ``grad_j_tot_max_norm``, all transport operators are
enabled until the current gradient is restored to user-prescribed level
(90% of the original value by default). After this, the transport coefficients
are set to zero again. The transport can either be applied to the full radial
extent of the plasma, or just to a small region around the spike. This latter
option is obtained by setting ``localized=True``.

.. note::

   The option ``grad_j_tot_max`` sets the absolute value of the current density
   gradient threshold, while ``grad_j_tot_max_norm`` sets the value normalized
   to the average value of ``j_tot`` and minor radius. Specifically, we have

   .. math::

      \text{grad_j_tot_max_norm} = \frac{a}{\left\langle j_{\rm tot}\right\rangle}\frac{\partial j_{\rm tot}}{\partial r}
   
   where

   .. math::

      \left\langle j_{\rm tot} \right\rangle = \frac{1}{a}\int_0^a \mathrm{d}r\,j_{\rm tot}.

   and :math:`a` is the plasma minor radius.

Example
*******
The adaptive MHD-like transport can either be set using the unified interface:

.. code-block:: python

   from DREAM import DREAMSettings

   ds = DREAMSettings()
   ...
   # Maximum allowed gradient (dj/dr) in j_tot
   grad_j_tot_max = 3e6 # A/m^2
   # ...or
   grad_j_tot_max_norm = 10
   # Fraction of grad_j to reduce gradient to
   suppression_level = 0.92
   # Magnetic perturbation amplitude
   dBB0 = 1e-3
   # Localized transport around the spike?
   localized=False

   ds.eqsys.n_re.setAdaptiveMHDLikeTransport(
       dBB0=dBB0,
       grad_j_tot_max=grad_j_tot_max,
       suppression_level=suppression_level,
       localized=localized
   )

   # ...or with the normalized gradient instead:
   ds.eqsys.n_re.setAdaptiveMHDLikeTransport(
       dBB0=dBB0,
       grad_j_tot_max_norm=grad_j_tot_max_norm,
       suppression_level=suppression_level,
       localized=localized
   )


Alternatively, the transport can be set separately for each quantity:

.. code-block:: python

   ...
   # MHD-like hyper-resistive diffusion
   ds.eqsys.psi_p.setHyperresistivityAdaptive(
       dBB0=dBB0, grad_j_tot_max=grad_j_tot_max,
       suppression_level=suppression_level,
       localized=localized
   )

   # MHD-like RE transport
   ds.eqsys.n_re.transport.setMHDLikeRechesterRosenbluth(
       dBB0=dBB0, grad_j_tot_max=grad_j_tot_max,
       suppression_level=suppression_level,
       localized=localized
   )

   # MHD-like heat transport
   ds.eqsys.T_cold.transport.setMHDLikeRechesterRosenbluth(
       dBB0=dBB0, grad_j_tot_max=grad_j_tot_max,
       suppression_level=suppression_level,
       localized=localized
   )

Class documentation
-------------------
.. autoclass:: DREAM.Settings.Equations.RunawayElectrons.RunawayElectrons
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__


