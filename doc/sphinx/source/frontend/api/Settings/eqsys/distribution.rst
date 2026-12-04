.. _ds-eqsys-distfunc:

DistributionFunction
====================
The ``DistributionFunction`` class contains all shared settings for the hot and runaway
electron distribution functions. The distribution functions are automatically
enabled whenever their corresponding grids (:ref:`hottailgrid<ds-momentumgrid>`
and :ref:`runawaygrid<ds-momentumgrid>`) are enabled.

The distribution functions are solved for using the 3D Fokker-Planck equation

.. math::

   \frac{\partial f}{\partial t} +
   eE\left[
       \frac{1}{p^2}\frac{\partial}{\partial p}\left( p^2\xi f \right) +
       \frac{1}{p}\frac{\partial}{\partial\xi}\left[ \left( 1-\xi^2 \right) f \right]
   \right] =
   C\left\{ f \right\} +
   \frac{1}{\mathcal{V}'}\frac{\partial}{\partial r} \left[
       \mathcal{V}'\left( -Af + D\frac{\partial f}{\partial r} \right)
   \right] + S,

where the second term on the LHS represents electric field acceleration along
magnetic field lines, :math:`C\{f\}` denotes the Fokker-Planck collision
operator, the second term on the RHS represents advective-diffusive radial
transport with arbitrary advection and diffusion coefficients :math:`A` and
:math:`D`, and :math:`S` is a collection of source terms (most notably the
production of secondary runaway electrons through the avalanche mechanism
and the particle source term which ensures quasi-charge neutrality).
Additional terms not shown here can also be added, as described further down on
this page.

For the hot electron distribution function, it is also possible to solve the
pitch angle-averaged 2D Fokker-Planck equation by setting ``nxi=1`` on the
:ref:`hottailgrid<ds-momentumgrid>`. In this case, the equation is reduced
with the ordering :math:`\nu_D \gg eE/p \gg \mathrm{remainder}`, in which case the 
pitch-angle distribution takes an analytic form with which the equation is 
analytically averaged. The approximation becomes increasingly better for higher 
plasma effective charge and lower energy. It is inadequate for describing
Dreicer seed generation or the shape of the runaway tail, but can provide a 
fair approximation for the runaway rate of other mechanisms. 


.. contents:: Page overview
   :local:
   :depth: 3

.. _advection-interpolation:

Advection interpolation
***********************
In the finite volume method, which is used for discretizing most equations in
DREAM (particularly the Fokker-Planck equation), advection terms are discretized
as

.. math::

   \left[ \frac{1}{\mathcal{V}'}\frac{\partial}{\partial z^k}\left( \mathcal{V}' A_k f \right) \right]_i =
   \frac{\mathcal{V}_{i+1/2}' A_{k,i+1/2} f_{i+1/2} - \mathcal{V}_{i-1/2}' A_{k,i-1/2} f_{i-1/2}}
   {\mathcal{V}_i' \Delta z^k}

where half-indices are located on cell faces, while the distribution function
:math:`f` is given at cell centres, corresponding to integer indices. Thus, to
obtain a practical discretization for the advection term it becomes necessary to
interpolate in :math:`f`. This is generally achieved by introducing a set of
interpolation coefficients :math:`\left\{ \delta^{(i)}_j \right\}` and letting

.. math::

   f_{i-1/2} = \sum_{j=-2}^1 \delta^{(i)}_j f_{i+j}.

The interpolation coefficients can be chosen in a number of ways, and one of the
simplest choices imaginable is :math:`\delta^{(i)}_{-2} = \delta^{(i)}_{1} = 0`,
:math:`\delta^{(i)}_{-1} = \delta^{(i)}_{0} = 1/2`. This is the so-called
``CENTRED`` interpolation scheme, which is used by default in DREAM. For
strongly advective problems, however, it is usually desirable to choose these
coefficients more carefully.

Advective problems can famously yield unstable solutions containing spurious,
unphysical oscillations. These oscillations result from the unphysical nature of
the interpolation done with schemes such as the ``CENTRED`` described above and
can in fact be avoided with other interpolation schemes. DREAM provides a number
of such *positivity-preserving* interpolation schemes, which avoid oscillations
and ensure that the resulting distribution function is everywhere positive. The
simplest schemes are the linear first and second-order upwind schemes, which
are computationally cheap but less accurate. For most cases, the non-linear
*flux limiter* schemes are to be preferred.

.. note::

   All flux limiter schemes require the :ref:`non-linear solver<ds-solver>` to
   be used.

List of schemes
---------------

The following interpolation schemes are provided by DREAM:

+--------------------------------+-------------+------------------------------------------------------------------------------------+
| Name                           | Non-linear? | Reference                                                                          |
+================================+=============+====================================================================================+
| ``AD_INTERP_CENTRED``          | No          |                                                                                    |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_UPWIND``           | No          |                                                                                    |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_UPWIND_2ND_ORDER`` | No          |                                                                                    |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_DOWNWIND``         | No          |                                                                                    |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_QUICK``            | No          | `Leonard (1980) <https://ui.adsabs.harvard.edu/abs/1980cmf..book..159L/abstract>`_ |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_MUSCL``            | **Yes**     | `van Leer (1979) <https://doi.org/10.1016/0021-9991(79)90145-1>`_                  |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_SMART``            | **Yes**     | `Gaskell and Lau (1988) <https://doi.org/10.1002/fld.1650080602>`_                 |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_OSPRE``            | **Yes**     | Waterson and Deconinck (1995)                                                      |
+--------------------------------+-------------+------------------------------------------------------------------------------------+
| ``AD_INTERP_TCDF``             | **Yes**     | `Zhang et al (2015) <https://doi.org/10.1016/j.jcp.2015.08.042>`_                  |
+--------------------------------+-------------+------------------------------------------------------------------------------------+

Two useful systematic reviews of advection interpolation schemes and flux limiter methods
are given by `N P Waterson & H Deconinck (2007) <https://doi.org/10.1016/j.jcp.2007.01.021>`_ 
and `Zhang et al (2015) <https://doi.org/10.1016/j.jcp.2015.08.042>`_.

.. note::

   For most applications where flux limiters are desired, we recommend the TCDF
   flux limiter scheme.

For flux limiter schemes, it is also possible to specify a *flux limiter
damping* parameter. This parameter, here denoted :math:`\eta`, is used when
updating the interpolation coefficients in the non-linear iteration process to
under-relax the algorithm as this may accelerate convergence. In each iteration
the new interpolation coefficient is set to

.. math::

   \delta = \delta_{\rm prev} + \eta\left( \delta_{\rm calc} - \delta_{\rm prev} \right),

where :math:`\delta_{\rm prev}` is the old value of the interpolation
coefficient and :math:`\delta_{\rm calc}` is the calculated new value.

Advection jacobian mode
^^^^^^^^^^^^^^^^^^^^^^^
The flux limiter interpolation schemes are non-linear as the coefficients depend 
on the gradients of the unknown in which they interpolate. There are three different
methods of treating the jacobian of the interpolation coefficients:

+-------------------------------+--------------------------------------------------------------------------+
| Name                          | Description                                                              |
+===============================+==========================================================================+
| ``AD_INTERP_JACOBIAN_LINEAR`` | Default. Neglects any contribution from the unknown to the jacobian      |
+-------------------------------+--------------------------------------------------------------------------+
| ``AD_INTERP_JACOBIAN_FULL``   | Fully accounts for the unknown contribution to the jacobian              |
+-------------------------------+--------------------------------------------------------------------------+
| ``AD_INTERP_JACOBIAN_UPWIND`` | Uses the jacobian corresponding to ``UPWIND`` interpolation coefficients |
+-------------------------------+--------------------------------------------------------------------------+

.. note:: 
   ``FULL`` is only active for the smooth ``TCDF`` and ``OSPRE`` flux limiter 
   schemes, for all others it defaults to ``LINEAR``. 
   ``UPWIND`` requires a non-linear solver as the jacobian does not match the
   function vector, and it will sometimes take many iterations to converge,
   but each iteration is faster due to fewer non-zero elements in the matrix. 


Example
-------
The following example illustrates how to use the TCDF flux limiter with full 
jacobian in all dimensions on the hot electron grid:

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   ds.eqsys.f_hot.setAdvectionInterpolationMethod(
      ad_int=DistFunc.AD_INTERP_TCDF,
      ad_jac=DistFunc.AD_INTERP_JACOBIAN_FULL)

It is also possible to specify different interpolation methods in different
dimensions. Using a flux limiter scheme may be more important in the :math:`p`
dimension due to the strong advective flows due to the electric field, whereas
the pitch dimension may be dominated by (diffusive) pitch-angle scattering, and
the radial dimension has no fluxes at all. In this case, it may be sufficient to
apply the flux limiter to the :math:`p` dimension only:

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   ds.eqsys.f_hot.setAdvectionInterpolationMethod(ad_int_p1=DistFunc.AD_INTERP_TCDF)

The other dimensions default to the ``AD_INTERP_CENTRED`` scheme.

.. warning::

   Although flux limiters will generally produce smooth and stable solutions,
   they are **NOT** at all guaranteed to be accurate. You should always verify
   that the results you obtain are correct by varying the various resolution
   parameters of your simulation (usually ``nr``, ``np``, ``nxi`` and ``nt``).
   Convergence of the non-linear solver is not guaranteed with flux limiters,
   as sometimes there may be two valid solutions that the system oscillates 
   between. It can help to increase resolution, try ``fluxlimiterdamping``,
   another jacobian mode or another flux limiter. 

Boundary conditions at pMax
***************************
Numerical solution of the Fokker-Planck equation on a finite momentum grid
requires boundary condition to specified at :math:`p=p_{\rm max}`, the upper
boundary in the momentum dimension. DREAM supports three different forms for
this boundary condition, corresponding to

(1) setting :math:`f(p>p_{\rm max}) = 0` (default)
(2) ensuring that the flux out across :math:`p=p_{\rm max}` is the same as the
    flux into the last cell on the momentum grid.
(3) extrapolating the flux out across :math:`p=p_{\rm max}` based on the flux
    into the two last cells on the momentum grid.

**Which boundary condition should I use?**
You can choose whichever of the boundary conditions you prefer. The conditions
(1) and (2) may be marginally cheaper to use, but all are equally arbitrary. If
the boundary condition appears to affect the result of your simulations, you
should rather increase :math:`p_{\rm max}` so that it is located sufficiently
far from where the interesting physics are happening.

In some cases, the boundary condition may give rise to numerical instabilities
on the boundary. In these cases it is well motivated to try an alternative
boundary condition. If none of the boundary conditions are able to stabilize
the solution near the boundary, you should proceed to applying a
:ref:`flux limiter scheme<advection-interpolation>`.

List of boundary conditions
---------------------------

+-------------------+------------------------------------------------------------------------------------------------------------------+
| Name              | Description                                                                                                      |
+===================+==================================================================================================================+
| ``BC_F_0``        | Assume :math:`f(p>p_{\rm max}) = 0` (default)                                                                    |
+-------------------+------------------------------------------------------------------------------------------------------------------+
| ``BC_PHI_CONST``  | Assume :math:`\Phi^{(p)}_{N_p+1/2} = \Phi^{(p)}_{N_p-1/2}`                                                       |
+-------------------+------------------------------------------------------------------------------------------------------------------+
| ``BC_DPHI_CONST`` | Assume :math:`\Phi^{(p)}_{N_p+1/2} = \left( 1 - \delta \right)\Phi^{(p)}_{N_p-1/2} + \delta\Phi^{(p)}_{N_p-3/2}` |
+-------------------+------------------------------------------------------------------------------------------------------------------+

.. note::

   When using both hot and runaway electron grids, the boundary condition at
   :math:`p_{\rm hot} = p_{\rm hot,max}` is automatically set to allow particles
   to flow freely across the boundary between the grids. It is then only
   necessary to specify the boundary condition at the
   :math:`p_{\rm RE} = p_{\rm RE,max}` boundary on the runaway grid.

.. note::

   All particles leaving the hot electron grid through :math:`p=p_{\rm max}`
   are automatically moved to the runaway density :ref:`n_re<ds-eqsys-n_re>`.
   When particles leave the runaway electron grid through :math:`p=p_{\rm max}`
   they are still counted as part of :ref:`n_re<ds-eqsys-n_re>`, and thus
   this quantity may deviate from the density moment of ``f_re``.

Example
-------
The following example shows how to use the ``BC_PHI_CONST``:

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   ds.eqsys.f_hot.setBoundaryCondition(DistFunc.BC_PHI_CONST)


Two-way external kinetic boundary
---------------------------------
Use ``setExternalKineticBoundary()`` to exchange particles with an external
density at :math:`p_{\rm max}`. Enable it on ``f_re`` when the runaway grid is
present, or on ``f_hot`` in a hot-tail-only simulation.

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as Dist
   import DREAM.Settings.Solver as Solver

   ds.solver.setType(Solver.NONLINEAR)
   ds.eqsys.f_re.setExternalKineticBoundary(
       model=Dist.EXTERNAL_KINETIC_BOUNDARY_EXPONENTIAL_CELL_CENTER
   )

For a hot-tail-only setup, apply the same setting to ``ds.eqsys.f_hot``.
The setting defaults to disabled. Passing ``False`` activates the boundary
previously selected with ``setBoundaryCondition()``.

The solver stores the external densities as ``n_external_pos`` and
``n_external_neg``. Passing particles are tagged by their pitch sign as they
leave the grid, and the trapped contribution is divided equally between the
inventories. Outflow uses the current kinetic distribution. Both return
models use the last accepted distribution and current transport coefficients.

``EXTERNAL_KINETIC_BOUNDARY_FLUX_EXTRAPOLATION`` is the default model. It
estimates inward flux at the face from the last two kinetic momentum cells.

``EXTERNAL_KINETIC_BOUNDARY_EXPONENTIAL_CELL_CENTER`` fits an exponential
density spectrum for each direction :math:`s`. Let :math:`p_c` be the last
momentum cell center, :math:`p_b=p_{\rm max}`, and :math:`h=p_b-p_c`. The
directional share :math:`f_{c,s}(\xi)` of the accepted distribution supplies
the amplitude. The continuation and its normalization are

.. math::

   f_{{\rm ext},s}(p,\xi)
       = f_{c,s}(\xi) \left(\frac{p_c}{p}\right)^2
         \exp\left(-\frac{p-p_c}{p_{0,s}}\right),
   \qquad
   n_s = B_{c,s} p_{0,s} \exp\left(-\frac{h}{p_{0,s}}\right).

Here :math:`B_{c,s}` is the pitch-integrated density per unit momentum at
:math:`p_c` for direction :math:`s`. The :math:`p^{-2}` factor cancels the
momentum measure. The normalization integrates the density spectrum from
:math:`p_b` to infinity and uses the current inventory :math:`n_s`. For
inward advection the boundary evaluates :math:`f_{{\rm ext},s}` at
:math:`p_b`. Momentum diffusion uses a one-sided difference between the
analytic values at :math:`p_b` and :math:`p_b+h`. An empty trace or inventory
supplies zero inflow in that direction.

Both models limit the inward rate independently for each inventory. If
:math:`I_s` is the requested inward rate and :math:`\Delta t` is the time
step, the applied rate is

.. math::

   I_{s,\mathrm{applied}} = \frac{n_s}{n_s+\Delta t I_s} I_s.

An empty inventory gives zero applied inflow. The same limited flux enters
the kinetic and inventory balances with opposite signs. The analytic tail
supplies the outer-face flux. Interior advection
stencils use their own boundary values when they reach outside the grid.
The avalanche relaxation example uses first-order upwind advection, whose
interior faces use only resolved cells.

.. warning::

   A cut through an occupied runaway plateau can give inaccurate return
   rates. Each directional exponential uses the same momentum spectrum
   across its pitch range. This misses the coupled momentum and pitch
   evolution driven by pitch scattering, electric acceleration and
   synchrotron losses. Resolve the relevant momentum range when the
   plateau spectrum or returned population is important to the result.

Each population contributes a current at the speed of light in its stored
direction. With a runaway grid,
``n_re`` includes both the resolved distribution and the external inventory.
With only the hot-tail grid, ``n_re`` equals the external inventory. Any
untagged initial population outside the grid is assigned to the positive
direction.

For cold-electron collisional heating and kinetic impact ionization of the
bulk ions, the exterior contributes as a population at the momentum of the
outer face. Both rates use ``n_external_pos + n_external_neg``. The heating
uses the same superthermal free-electron drag as the kinetic moment, evaluated
at the face. Kinetic ionization likewise uses the local :math:`v\sigma` at the
face, in addition to the impact rates from the resolved distributions. The
``IONIZATION_MODE_FLUID_RE`` option continues to apply its characteristic
momentum model to all of ``n_re``.

``fluid/Tcold_nre_coll`` records the exterior contribution to the cold-energy
residual, with heating entering with a negative sign. In a kinetic ionization
run, ``fluid/reioniz_rate`` records the exterior gain and loss for each ion
charge state.

The boundary requires the non-linear solver and a numerical :math:`(p,\xi)`
distribution with at least two momentum cells. Runaway generation, fluid
runaway radial transport, frozen-current runaway transport, and LCFS losses
require additional signed particle accounting and must be disabled when using
this setting.

Add ``fluid/gammaExternal`` for the net outward rate and
``fluid/gammaExternalOut`` and ``fluid/gammaExternalIn`` for the two gross rates.
``fluid/gammaExternalRequested`` gives the inward rate before limiting.
``fluid/gammaExternalPos`` and ``fluid/gammaExternalNeg`` give the net outward
rates for each pitch sign. The ``examples/external-kinetic-boundary`` examples
compare these budgets and the kinetic distributions with wide-grid references
during a double field reversal and the relaxation of an avalanche tail.


Initialization
**************
An initial condition is required when solving the Fokker-Planck equation and in
DREAM this can be either in the form of a Maxwellian with prescribed density and
temperature profiles, or as an arbitrary prescribed function.

As Maxwellian
-------------
DREAM can initialize the distribution function to a Maxwell-Jüttner distribution
function:

.. math::

   f(r,p,\xi) = \frac{n_0(r)}{4\pi\Theta_0(r) K_2\left(1/\Theta_0(r)\right)} e^{-\gamma/\Theta_0(r)},

where :math:`n_0(r)` is the initial electron density profile,
:math:`\Theta_0(r) = T_0(r)/m_ec^2` is the initial electron temperature profile
normalized to the electron rest mass, :math:`\gamma` is the Lorentz factor and
:math:`K_2(x)` is the second-order modified Bessel function of the second kind.

To prescribe the initial distribution function as a Maxwellian, the user should
call the method ``setInitialProfiles()``, providing the density and temperature
profiles determining the shape of the initial distribution function at every
radius.

Example
^^^^^^^
The following example illustrates how to prescribe the initial hot electron
distribution function as a Maxwellian:

.. code-block:: python

   ds = DREAMSettings()
   ...
   # Radial grid (may be different for n0 and T0)
   r = np.linspace(r0, r1, nr)

   # Density profile
   n0 = np.array([...])     # shape (nr,)  [m^-3]
   # Temperature profile
   T0 = np.array([...])     # shape (nr,)  [eV]

   ds.eqsys.f_hot.setInitialProfiles(n0=n0, T0=T0, rn0=r, rT0=r)

If uniform density and/or temperature profiles are desired, ``n0`` and/or
``T0`` can be given as scalars and their corresponding radial grid parameters
omitted from the call to ``setInitialProfiles()``:

.. code-block:: python

   ds = DREAMSettings()
   ...
   # Uniform density of n=2x10^19 m^-3 and temperature T=1 keV
   ds.eqsys.f_hot.setInitialProfiles(n0=2e19, T0=1000)


Arbitrary distribution function
-------------------------------
Both ``f_hot`` and ``f_re`` can also be initialized with arbitrary distribution
functions. The functions should be represented as 3D arrays with the shape
``(nr, np2, np1)`` (for :math:`p/\xi` coordinates, ``np1=np`` and ``np2=nxi``).
Initialization is done via a call to the method ``setInitialValue()``.

Example
^^^^^^^
The following example illustrates how to prescribe an arbitrary initial hot
electron distribution function:

.. code-block:: python

   ds = DREAMSettings()
   ...
   r  = np.linspace(r0, r1, nr)
   p  = np.linspace(p0, p1, np)
   xi = np.linspace(xi0, xi1, nxi)

   f0 = np.array([...])     # shape (nr, nxi, np)

   ds.eqsys.f_hot.setInitialValue(f=f0, r=r, p=p, xi=xi)


Magnetic ripple
***************
Due to the finite number of toroidal field coils used for tokamaks, the toroidal
symmetry of the devices is somewhat broken. The perturbed magnetic field can
lead to both increased particle transport, as well as increased pitch-angle
scattering.

In DREAM, we can account for the increased pitch-angle scattering using the
diffusion operator derived by
`Kurzan et al (1995) <https://doi.org/10.1103/PhysRevLett.75.4626>`_, which for DREAM
takes the form

.. math::

   D^{\xi_0\xi_0} =
   \frac{\pi}{32}\frac{eB}{m_e}
   \frac{B_{\rm min}}{B}\frac{\xi^2}{\xi_0^2}\frac{1-\xi_0^2}{p^2}
   \frac{v_\parallel}{c}\left( \frac{\delta B_{nm}}{B} \right)^2
   H_{nm}(p\xi),

with

.. math::

   H_{nm}(p\xi) = \begin{cases}
       \frac{1}{\Delta p_{nm}}, \qquad & \left|p_\parallel - p_{nm} \right| < \Delta p_{nm},\\
       0, \qquad & \text{otherwise}
   \end{cases}

and resonant momentum and resonance width

.. math::

   p_{nm} &= \frac{e G(r)}{m_e cn N_{\rm c}},\\
   \Delta p_{nm} &= \sqrt{\frac{\delta B_{nm}}{B} p_\parallel p_\perp}.

where :math:`G(r)` gives the toroidal magnetic field variation and
:math:`N_{\rm c}` denotes the number of toroidal field coils. Since the
derivation assumes small pitch angles and slab geometry, the geometric factor
:math:`\xi^2B_{\rm min}/\xi_0^2B = 1`.

We also allow the user to employ an alternative model for the resonance width,
where instead of a sharp boundary we model the resonance with a smooth Gaussian region 

.. math::
   H_{nm} = \frac{2}{\sqrt{\pi}\Delta p_{nm}} \exp\left[ \frac{(p\xi - p_{nm})^2}{\Delta p_{nm}} \right]

where the characteristic width is evaluated at :math:`p_\parallel=p_{nm}`,

.. math::
   \Delta p_{nm} = p_{nm}\sqrt{\frac{\delta B_{nm}}{B}\sqrt{1-\xi^2}}.

The model used for the resonance can be controlled using the following options:

+--------------------------+-------------------------------------------------------------------------+
| Name                     | Model for the resonance width                                           |
+==========================+=========================================================================+
| ``RIPPLE_MODE_NEGLECT``  | The ripple resonance is ignored altogether.                             |
+--------------------------+-------------------------------------------------------------------------+
| ``RIPPLE_MODE_BOX``      | Constant in :math:`\left|p_\parallel - p_{nm} \right| < \Delta p_{nm}`. |
+--------------------------+-------------------------------------------------------------------------+
| ``RIPPLE_MODE_GAUSSIAN`` | Gaussian envelope function                                              |
+--------------------------+-------------------------------------------------------------------------+



Input data
----------
To include the magnetic ripple pitch scattering in simulation, it is necessary
to provide the number of magnetic field coils :math:`N_{\rm c}`, as well as the
perturbation magnitude :math:`\delta B_{nm}/B` at one or more mode numbers
:math:`(n,m)` (toroidal, poloidal). The magnetic perturbations can be specified
as functions of time and radius, and will be interpolated as necessary.

In cylindrical (radial grid) mode, the function :math:`G(r)` becomes infinite.
However, this is compensated by the fact that a large-aspect ratio tokamak would
have an infinite number of toroidal field coils, :math:`N_{\rm c}`. To still
simulate the ripple in a cylindrical field, we therefore introduce the distance
between magnetic field coils

.. math::

   \Delta_{\rm coils} = \frac{2\pi R_0}{N_{\rm c}}.

The resonant momentum then takes the form

.. math::

   p_{nm} = \frac{e G(r) \Delta_{\rm coils}}{2\pi m_ec n R_0},

with :math:`G(r)/R_0` forming the finite toroidal magnetic field stregth.

Resonant momentum
-----------------
When including the ripple pitch scattering in a simulation, it is possible to
save the resonance momentum :math:`p_{nm}` calculated at each time step, and for
each pair of mode numbers, as an :ref:`other quantity<otherquantity>`. The
available ripple quantities are

+----------------------------+--------------------------------------------------------+
| Name of OtherQuantity      | Description                                            |
+============================+========================================================+
| ``fluid/ripple_m``         | Poloidal mode numbers corresponding to each resonance. |
+----------------------------+--------------------------------------------------------+
| ``fluid/ripple_n``         | Toroidal mode numbers corresponding to each resonance. |
+----------------------------+--------------------------------------------------------+
| ``fluid/f_hot_ripple_pmn`` | Resonant momentum for ``f_hot``.                       |
+----------------------------+--------------------------------------------------------+
| ``fluid/f_re_ripple_pmn``  | Resonant momentum for ``f_re``.                        |
+----------------------------+--------------------------------------------------------+

Example
-------
This example shows how to include the magnetic ripple pitch scattering mechanism
in a simulation of the hot electron distribution function:

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   # Number of toroidal field coils
   nCoils = 16

   # Include three resonances
   dB_B   = [1e-4,5e-5,2e-5]
   m      = [1,1,1]
   n      = [1,2,3]

   # Apply settings
   ds.radialgrid.setRipple(m=m, n=n, dB_B=dB_B, ncoils=nCoils)
   ds.eqsys.f_hot.setRippleMode(DistFunc.RIPPLE_MODE_BOX)


In cylindrical grid mode, the parameter ``deltaCoil`` should be specified
instead of ``ncoils``.

The arrays ``m`` and ``n`` should always have the same number of elements, which
should also be the same number of elements as in the first dimension of ``dB_B``.

To prescribe a set of spatiotemporally varying perturbations, replace the
perturbations in the example above with 2D arrays and specify time and radial
grid vectors:

.. code-block:: python

   import numpy as np

   ds = DREAMSettings()

   t = np.linspace(0, 1, 10)
   r = np.linspace(0, 0.5, 20)

   dB_B_11 = np.array([...])
   dB_B_21 = np.array([...])
   dB_B_31 = np.array([...])

   dB_B = [dB_B_11, dB_B_21, dB_B_31]
   m    = [1,1,1]
   n    = [1,2,3]

   ds.runawaygrid.setRipple(m=m, n=n, dB_B=dB_B, r=r, t=t, ncoils=nCoils)
   ds.eqsys.f_hot.setRippleMode(DistFunc.RIPPLE_MODE_GAUSSIAN)


Approximate ion jacobian
************************
When running DREAM with a self-consistent ion charge state evolution, the 
Newton-solver jacobian of the collision operator with respect to these densities will produce
a large number of non-zero elements due to the sometimes large number of ion states.
For example, with argon impurities in a deuterium plasma there are 21 ion densities,
each giving a full distribution-grid contribution to the jacobian matrix. 

Since the partially screened collision operator depends only logarithmically on ion charge
state in the relativistic limit, a good approximation may often be obtained by neglecting 
the ion contribution to the jacobian. DREAM supports such an approximation using the
``fullIonJacobian`` setting, which can be ``True`` or ``False``. 

Example 
-------
In the below example we disable the ion jacobian only in the runaway distribution.

.. code-block:: python 

   ds = DREAMSettings()
   
   ...
   
   ds.eqsys.f_re.enableIonJacobian(False)

.. note::
   The approximate ion jacobian can reduce the number of non-zero elements in the
   jacobian by more than a factor of two, and produce performance gains of 
   orders-of-magnitude in certain situations. However, as with all approximations 
   to the jacobian, there is a risk of deteriorated stability.

Prescribed distribution function
********************************
It is possible to run DREAM with a prescribed distribution function, which can
be useful for studying the effect of different distribution function moments on
the fluid equations (e.g. the fast electron impact ionization on the ion
densities). The distribution function can be prescribed in time, space, momentum
and pitch. Only one function call is needed to prescribe the distribution
function::

   ds.eqsys.f_re.prescribe(f, t, r, xi, p)

It is also possible to prescribe the distribution function in cylindrical
momentum coordinates, i.e.::

   ds.eqsys.f_re.prescribe(f, t, r, pperp=pperp, ppar=ppar)

.. note::

   Prescribing the distribution function is currently only possible for the
   runaway electron distribution function. The hot electron distribution gives
   rise to additional moments which would require additional care to define
   properly in prescribed mode.

Example
-------

.. code-block:: python

   from DREAM.Formulas.Distribution import getAvalancheDistribution

   ds = DREAMSettings()
   ...
   # Grid definition
   np = 100
   nxi = 40
   pMin, pMax = 1, 100

   ds.runawaygrid.setEnabled(True)
   ds.runawaygrid.setNp(np)
   ds.runawaygrid.setNxi(nxi)
   ds.runawaygrid.setPmin(pMin)
   ds.runawaygrid.setPmax(pMax)

   # Distribution function
   f   = np.zeros((nt, nr, nxi, np))
   pp  = np.linspace(pMin, pMax, np+1)
   xip = np.linspace(-1, 1, nxi+1)
   p   = 0.5 * (pp[1:] + pp[:-1])
   xi  = 0.5 * (xip[1:] + xip[:-1])

   # Avalanche distribution parameters
   E = 2    # E/Ec
   Ztot = 8 # Total plasma charge (c.f. [Embreus JPP 84 (2018)])
   nre = 1e16

   f[0,0,:] = getAvalancheDistribution(p=p, xi=xi, E=E, Z=Ztot, nre=nre)

   ds.eqsys.f_re.prescribe(f=f, t=[0], r=[0], xi=xi, p=p)

Radial Transport
****************
A radial transport term can be added to the Fokker-Planck equation. The general
transport term takes the form

.. math::

   \nabla\cdot\boldsymbol{\Phi}_{\rm transport} = \frac{1}{\mathcal{V}'}\frac{\partial}{\partial r}\left[
       \mathcal{V}'\left( A f + D\frac{\partial f}{\partial r} \right)
   \right],

where :math:`A` and :math:`D` are the advection and diffusion coefficients
respectively. DREAM provides two different ways of prescribing these
coefficients:

(1) Let the user prescribe :math:`A` and/or :math:`D` directly.
(2) Use the model derived by Rechester and Rosenbluth and let the user prescribe
    the magnetic perturbation level :math:`\delta B/B`.


Prescribed coefficients
-----------------------
The user can directly prescribe the coefficients :math:`A=A(t,r,p,\xi)` and
:math:`D=D(t,r,p,\xi)` by calling the methods ``transport.prescribeAdvection()``
and ``transport.prescribeDiffusion()``. The coefficients can be either scalars
(in which case they are assumed to be constant and uniform in all parameters) or
4D arrays, representing the coefficient's dependence on time, radius, momentum
and pitch, in that order.

Example
^^^^^^^
The following example shows how to prescribe advective-diffusive transport for
the hot electron distribution function:

.. code-block:: python

   ds = DREAMSettings()
   ...
   t  = np.linspace(t0, t1, nt)
   r  = np.linspace(r0, r1, nr)
   p  = np.linspace(p0, p1, np)
   xi = np.linspace(xi0, xi1, nxi)

   A = np.array([...])  # shape (nt, nr, np, nxi)
   D = np.array([...])  # shape (nt, nr, np, nxi)

   ds.eqsys.f_hot.transport.prescribeAdvection(ar=A, t=t, r=r, p=p, xi=xi)
   ds.eqsys.f_hot.transport.prescribeDiffusion(drr=D, t=t, r=r, p=p, xi=xi)

Contrary to what the example may seem to suggest, the coefficients do *not* need
to share the same time, radius, momentum and pitch grids. The grids are also
*not* required to be the same as those used internally by DREAM for the
simulation, as the provided coefficients will be interpolated as needed.

If a constant coefficient is desired, the following more compact syntax may be
used:

.. code-block:: python

   ds.eqsys.f_hot.transport.prescribeDiffusion(10)

which will prescribe a constant diffusion coefficient with the value
:math:`10\,\mathrm{m}^2/\mathrm{s}`.

Rechester-Rosenbluth
--------------------
Rechester and Rosenbluth derived a diffusion operator for describing the radial
transport due to turbulent perturbations of the magnetic field. Given a magnetic
field perturbation strength :math:`\delta B/B`, the diffusion coefficient for
the Rechester-Rosenbluth operator takes the form

.. math::

   D = \pi q R_0\left(\frac{\delta B}{B}\right)^2 \left|v_\parallel\right|,

where :math:`q(r)` is the tokamak safety factor, :math:`R_0` is the tokamak
major radius and :math:`v_\parallel` is the particle speed along the magnetic
field line. In DREAM, the user provides the magnetic perturbation
:math:`\delta B/B` as a function of time and radius.

.. note::

   For simplicity in this equation term, DREAM does not calculate the normalized 
   safety factor :math:`q(r)R_0` dynamically from the current profile. Instead, 
   in the implementation of this operator it is set to :math:`qR_0=1\,\mathrm{m}`, 
   effectively requiring the user to provide this dependence in the input
   parameter :math:`\delta B/B`.

Example
^^^^^^^
The following example illustrates how to prescribe a Rechester-Rosenbluth
diffusion coefficient in DREAM:

.. code-block:: python

   ds = DREAMSettings()
   ...
   # Grids on which the perturbation is defined
   t = np.linspace(t0, t1, nt)
   r = np.linspace(r0, r1, nr)

   # Magnetic perturbation
   dB_B = np.array([...])   # shape (nt, nr)

   ds.eqsys.f_hot.transport.setMagneticPerturbation(dBB=dB_B, t=t, r=r)

If a constant and uniform perturbation level is desired, the more compact syntax

.. code-block:: python

   ds.eqsys.f_hot.transport.setMagneticPerturbation(dBB=1e-3)

can also be used. In this example, the magnetic perturbation
:math:`\delta B/B = 10^{-3}` is used in every time step and at all radial
positions.


Frozen current mode
-------------------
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
^^^^^^^^^^^^^^^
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
^^^^^^^
The following example illustrates how to use the frozen current mode:

.. code:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Transport as Transport

   ds = DREAMSettings()
   ...
   Ip = 800e3   # Plasma current target (A)
   ds.eqsys.f_hot.transport.setFrozenCurrentMode(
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
   ds.eqsys.f_hot.transport.setFrozenCurrentMode(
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
   ds.eqsys.f_hot.transport.setFrozenCurrentMode(
       Transport.FROZEN_CURRENT_MODE_BETAPAR,
       Ip_presc=Ip, D_I_max=200
   )


Boundary conditions
-------------------
The general transport term requires a boundary condition to specified at the
plasma boundary :math:`r=a`. DREAM currently supports two different boundary
conditions at this boundary:

(1) Assume that no particles can cross the plasma boundary (default).
(2) Assume that :math:`f(r>a)=0` and that fluxes are set accordingly.

Condition (1) is a reflective boundary condition which naturally conserves the
total number of particles in :math:`f`. It prevents particles from leaving the
plasma.

Condition (2) generally results in a net outflux of particles, and allows
particles to be lost from the system. However, to conserve quasi-neutrality,
DREAM compensates for the lost electrons by adding additional cold electrons.

List of options
^^^^^^^^^^^^^^^
The following boundary conditions can be applied:

+---------------------+------------------------------------------------------------------------------+
| Name                | Description                                                                  |
+=====================+==============================================================================+
| ``BC_CONSERVATIVE`` | Assume that no particles can leave the plasma through :math:`r=a`. (default) |
+---------------------+------------------------------------------------------------------------------+
| ``BC_F_0``          | Assume that :math:`f(r>a) = 0`.                                              |
+---------------------+------------------------------------------------------------------------------+
| ``BC_DF_CONST``     | Assume that :math:`\partial f/\partial r = \mathrm{const.}` on plasma edge.  |
+---------------------+------------------------------------------------------------------------------+

Example
^^^^^^^
The following example illustrates how to apply a lossy boundary condition to
the hot electron distribution function:

.. code-block:: python

   import DREAM.Settings.TransportSettings as Transport

   ds = DREAMSettings()
   ...
   ds.eqsys.f_hot.transport.setBoundaryCondition(Transport.BC_F_0)

Output
^^^^^^
When applying transport to the kinetic equation, two diagnostic quantities are 
saved as an other quantity for each distribution function: 

+-----------------------------+--------------------------------------------------------------------------------+
| Name of OtherQuantity       | Description                                                                    |
+=============================+================================================================================+
| ``scalar/radialloss_f_re``  | Density moment: Rate at which runaways leave the plasma due to transport       |
+-----------------------------+--------------------------------------------------------------------------------+
| ``scalar/energyloss_f_re``  | Energy moment: Rate at which runaway energy leaves the plasma due to transport |
+-----------------------------+--------------------------------------------------------------------------------+
| ``scalar/radialloss_f_hot`` | Density moment: Rate at which hot electrons leave the plasma due to transport  |
+-----------------------------+--------------------------------------------------------------------------------+
| ``scalar/energyloss_f_hot`` | Energy moment: Rate at which hot electrons leave the plasma due to transport   |
+-----------------------------+--------------------------------------------------------------------------------+


Runaway avalanching
*******************
Secondary runaway electrons (produced through the so-called avalanche mechanism)
can be included in the simulation of the distribution function through a
Rosenbluth-Putvinski source term
(`Rosenbluth and Putvinski 1997 <https://doi.org/10.1088/0029-5515/37/10/I03>`_).
This source term is however enabled on the :ref:`n_re <ds-eqsys-n_re>` settings
object using the ``setAvalanche()`` method with the option
``RunawayElectrons.AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI``.

Since the source term diverges in the origin, creating an infinite number of knock-ons,
a cutoff parameter ``pCutAvalanche`` is introduced, defined as the minimum momentum
to which the source is applied. 

.. warning::
   The momentum cutoff must be chosen to be smaller than the critical momentum for 
   runaway generation, otherwise the cutoff will act as the effective critical 
   momentum, thus artificially limiting the avalanche growth rate.
   

Example
-------
Kinetic avalanche runaways can be included in the simulation thusly:

.. code-block:: python

   import DREAM.Settings.Equations.RunawayElectrons as Runaways

   ds = DREAMSettings()
   ...
   ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI, pCutAvalanche=0.1)

This will add the Rosenbluth-Putvinski source term to all kinetic equations
in the simulation.

.. note::
   When activating kinetic avalanche, the source integrated 
   over momenta outside the hottail grid, i.e. for all :math:`p>p_\mathrm{max}`, 
   will be added directly to ``n_re``. This way, the total number of knock-ons 
   created is independent of grid parameters.

Synchrotron losses
******************
Synchrotron radiation provides one of the most important energy loss mechanisms
for runaway electrons. DREAM implements the model of
`Decker et al (2016) <https://doi.org/10.1088/0741-3335/58/2/025016>`_, which
uses the radiation time scale

.. math::

   \tau_{\rm rad}^{-1} = \frac{e^4B^2}{6\pi\epsilon_0 m_e^3c^3}.

Synchrotron losses are disabled by default.

List of options
---------------

+------------------------------+-----------------------------------------------------+
| Name                         | Description                                         |
+==============================+=====================================================+
| ``SYNCHROTRON_MODE_INCLUDE`` | Include synchrotron losses in simulation            |
+------------------------------+-----------------------------------------------------+
| ``SYNCHROTRON_MODE_NEGLECT`` | Do **not** include synchrotron losses in simulation |
+------------------------------+-----------------------------------------------------+

Example
-------
Synchrotron losses can be enabled via a call to ``setSynchrotronMode()``:

.. code-block:: python

   import DREAM.Settings.Equations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   ds.eqsys.f_re.setSynchrotronMode(DistFunc.SYNCHROTRON_MODE_INCLUDE)

   # To explicitly disable, call
   #ds.eqsys.f_re.setSynchrotronMode(DistFunc.SYNCHROTRON_MODE_NEGLECT)

Alternatively, a bool may be used to enable/disable synchrotron losses:

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.eqsys.f_re.setSynchrotronMode(True)

   # To explicitly disable, call
   #ds.eqsys.f_re.setSynchrotronMode(False)


Time-varying magnetic field
***************************
Due to the conservation of magnetic moment, a time-varying magnetic field will
introduce an effective force acting on the electrons which transfers momentum
from the parallel to the perpendicular direction (or oppositie direction,
depending on whether the magnetic field increases or decreases). In terms of
the magnetic moment :math:`\mu=mc^2p_\perp^2/2B`, the normalized momenta are

.. math::

   p_\parallel &= \sqrt{p^2-\left(\frac{2\mu B}{mc^2}\right)^2},\\
   p_\perp &= \sqrt{\frac{2\mu B}{mc^2}},

from which the resulting advection coefficient can be derived:

.. math::
   :label: eq_timevarB_advect

   A^\xi = -\frac{mc}{2B}\frac{1-\xi^2}{\xi}\frac{\mathrm{d}B}{\mathrm{d}t}.

Since, at the time of writing (and implementing this term), DREAM does not
support actual time-varying magnetic fields, this term only emulates the effect
of having a time-varying magnetic field. As such, we replace
:math:`\mathrm{d}B/\mathrm{d}t` with the simpler parameter
:math:`\mathrm{d}B_0/\mathrm{d}t`, which corresponds to the time variation of
the on-axis magnetic field strength and is exact in cylindrical geometry where
:math:`B(R)=B_0R_0/R` holds. The bounce-averaged form of
:eq:`eq_timevarB_advect` can then be written

.. math::

   \left\{ A^\xi \right\} = -\frac{mc}{2B}\frac{\mathrm{d}B_0}{\mathrm{d}t}
    \left\{\frac{1-\xi^2}{\xi}\right\},

where curly braces denote a bounce-average.


.. warning::

   This operator will **not** actually change the magnetic field strength used
   by DREAM --- it only emulates the effective force felt by electrons due to
   the time-varying magnetic field.

Example
-------

.. code-block:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Eqyations.DistributionFunction as DistFunc

   ds = DREAMSettings()
   ...
   # On-axis magnetic field strength (T)
   B0 = 5.2
   # Time-derivative of magnetic field strength (T/s)
   dB0dt = 3.0

   ds.eqsys.f_hot.setTimeVaryingB(True)
   ds.radialgrid.setTimeVaryingB(dB0dt_B0=dB0dt/B0)

Alternatively, the time-derivative can be made to vary in time itself:

.. code-block:: python

   from DREAM import DREAMSettings
   import DREAM.Settings.Eqyations.DistributionFunction as DistFunc
   import numpy as np

   ds = DREAMSettings()
   ...
   # Maximum time to give dB/dt for (s)
   tMax = 2.0
   # On-axis magnetic field strength (T)
   B0 = 5.2
   # Time-derivative of magnetic field strength (T/s)
   dB0dt = lambda t : 3.0  + 0.5*tMax
   # Time points to give dB/dt in
   t = np.linspace(0, tMax)

   ds.eqsys.f_hot.setTimeVaryingB(True)
   ds.radialgrid.setTimeVaryingB(dB0dt_B0=dB0dt(t)/B0)


Analytical distribution
***********************
DREAM supports the option of replacing the numerical kinetic description
of the hot and runaway electrons by an approximate analytical model for 
their distribution functions. This is controlled by the setting 

+----------------------------------+----------------------------------------------------------------+
| Name                             | Description                                                    |
+==================================+================================================================+
| ``DISTRIBUTION_MODE_NUMERICAL``  | The distribution is resolved on a kinetic (finite-volume) grid |
+----------------------------------+----------------------------------------------------------------+
| ``DISTRIBUTION_MODE_ANALYTICAL`` | The distribution is modelled with an analytical function       |
+----------------------------------+----------------------------------------------------------------+

Typically, in the analytical mode, ``f_hot`` is described by a hot-tail 
slowing-down distribution and ``f_re`` by a quasi-steady state avalanche
distribution.  

Example 
-------

.. code-block:: python 

   ds = DREAMSettings()

   # disable kinetic grid 
   ds.hottailgrid.setEnabled(False)

   # enable the analytical distribution function
   ds.f_hot.enableAnalyticalDistribution()

   ...



Tips
****
.. note::

   Are you experiencing unstable solutions? Try to apply one of the
   alternative :ref:`advection term interpolation<advection-interpolation>`
   schemes available in DREAM. These can efficiently suppress numerical
   oscillations and stabilize solutions.
   If the non-linear solver fails to converge, increasing resolution 
   sometimes helps, in particular decreasing the time step.
   If a floating-point exception is thrown, the matrix may have become
   singular to working precision, which is often resolved by using a 
   different linear solver, or increasing grid and/or time resolution.



Class documentation
*******************

.. autoclass:: DREAM.Settings.Equations.DistributionFunction.DistributionFunction
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__


.. _ds-eqsys-fhot:

HotElectronDistribution
=======================

The ``HotElectronDistribution`` class contains settings specific to the hot electron 
distribution, ``f_hot``. It contains the following methods:



Momentum threshold
******************

When resolving the thermal population on the grid, the question arises how
to split the electron population into ``cold`` (which enter into the temperature evolution)
and ``hot`` electrons (corresponding to the remainder). This is relevant to the
split of current into ``j_ohm`` and ``j_hot``, density into ``n_cold`` and ``n_hot``,
and also in kinetic equation terms where the contribution from hot electrons are added
as an integral moment of the distribution.

In DREAM, this is handled using the ``pThreshold`` parameter, which can be set using 
three different modes:

+--------------------------------------+--------------------------------------------------------------------------------------------+
| Name                                 | Definition of hot electrons                                                                |
+======================================+============================================================================================+
| ``HOT_REGION_P_MODE_MC``             | :math:`\int_\mathrm{pCutoff}^\mathrm{pMax} \mathrm{d}p`                                    |
+--------------------------------------+--------------------------------------------------------------------------------------------+
| ``HOT_REGION_P_MODE_THERMAL``        | :math:`\int_{\mathrm{pCutoff}\sqrt{2T_\mathrm{cold}/m_e c^2}}^\mathrm{pMax} \mathrm{d}p`   |
+--------------------------------------+--------------------------------------------------------------------------------------------+
| ``HOT_REGION_P_MODE_THERMAL_SMOOTH`` | :math:`\int_0^\mathrm{pMax} \mathrm{d}p ~h(p,\,T_\mathrm{cold})`                           |
+--------------------------------------+--------------------------------------------------------------------------------------------+

.. note::
   The default settings are ``HOT_REGION_P_MODE_THERMAL`` with ``pCutoff = 10``, corresponding to a sharp cutoff
   at ten thermal momenta.

All modes assume an isotropic definition of the hot electrons, where the hot region is independent of angle.
Mode ``MC`` corresponds to a sharp cutoff with ``pThreshold`` the momentum cutoff in units of :math:`m_e c`,
and ``THERMAL`` gives it in units of the thermal momentum. In ``SMOOTH`` mode, the envelope function is defined as:

.. math::
   
   h(p,\,T_\mathrm{cold}) = \tanh\left[\left(p-\mathrm{pCutoff}\sqrt{2T_\mathrm{cold}/m_e c^2}\right)/\Delta p\right]

This smooth envelope function allows the jacobian of the momentum region with respect to the cold electron temperature
to be evaluated, which may improve the rate of convergence in the non-linear solver.

.. warning::
   The step width :math:`\Delta p` in ``SMOOTH`` mode is currently defined as the momentum width of the cell containing the cutoff.
   It is due for a rework, as a failure mode presently occurs when using non-uniform momentum grids with a large jump in step width
   near to the thermal population, in which case a significant fraction of thermal electrons will be counted as `hot`.

Example
-------
The following example shows how to change hot-electron definition to a smooth envelope function located at an elevated cutoff momentum:

.. code-block:: python

   import DREAM.Settings.Equations.HotElectronDistribution as FHot

   ds = DREAMSettings()
   ds.eqsys.f_hot.setHotRegionThreshold(pThreshold=20, pMode=FHot.HOT_REGION_P_MODE_THERMAL_SMOOTH)

This could for example be employed in an attempt to stabilize a hypothetical unstable self-consistent
simulation with a rapid temperature drop when the thermal Maxwellian is resolved on-grid.


Particle source
***************

When running with ``COLLISION_FREQUENCY_MODE_FULL``, the entire electron population is followed on the
kinetic grid. A particle source term :math:`S = \mathrm{S\_particle} * S_0(p)` is added to the ``hottail`` kinetic equation which 
ensures that the correct density evolution is followed; although the kinetic equation is locally density 
conserving, such a source term is needed in order to compensate for changes in the ion charge states by 
ionization and recombination, and also for the radial transport term which is typically constructed such
that it causes a net flow of charge which must be compensated for. 

Currently, the source function shape :math:`S_0(p)` is chosen as the Maxwell-Jüttner distribution evaluated
at the instantaneous cold-electron temperature. It is normalized such that its density moment equals unity, 
so that the unknown quantity ``S_particle`` represents the net rate at which density is added to (or removed from) 
the distribution.

The particle source is controlled by the following settings:

+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+
| Name                         | Model for ``S_particle``                                                                                                                    |
+==============================+=============================================================================================================================================+
| ``PARTICLE_SOURCE_ZERO``     | :math:`\mathrm{S\_particle} = 0` (the particle source is neglected)                                                                         |
+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+
| ``PARTICLE_SOURCE_IMPLICIT`` | :math:`\int f_\mathrm{hot} \mathrm{d}p = n_\mathrm{cold} + n_\mathrm{hot}` (`S_particle` is such that f_hot has the correct density moment) |
+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+
| ``PARTICLE_SOURCE_EXPLICIT`` | :math:`\mathrm{S\_particle} = \Big(\mathrm{d}n_\mathrm{free}/\mathrm{d}t\Big)_\mathrm{ions} + \text{[other sources of density]}`            |
+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+

Here, ``ZERO`` deactivates the particle source and allows the density of the hot distribution function
to deviate from `n_cold` + `n_hot`. ``IMPLICIT`` and ``EXPLICIT`` yield exactly the same behaviour, but due
to the different formulations yield different condition numbers for the matrix. 

Example
-------

The model used for the particle source can be set by:

.. code-block:: python 

   import DREAM.Settings.Equations.HotElectronDistribution as FHot

   ds = DREAMSettings()

   ds.eqsys.f_hot.setParticleSource(particleSource=FHot.PARTICLE_SOURCE_IMPLICIT):

.. note::
   If the equation system becomes ill-conditioned when running a self-consistent simulation 
   with ``COLLISION_FREQUENCY_MODE_FULL``, try changing particle source mode, which may make the equation
   system more well-conditioned.


Analytical distribution type
****************************

Different models may be implemented to describe the hot-electron distribution.
These are controlled via the following options:

+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+
| Name                         | Model for ``f_hot`` distribution                                                                                                            |
+==============================+=============================================================================================================================================+
| ``F_HOT_DIST_MODE_NONREL``   | The isotropic non-relativistic slowing-down distribution of Eq (9) in Smith (2008)                                                          |
+------------------------------+---------------------------------------------------------------------------------------------------------------------------------------------+

Presently, only one model is implemented which is used by default, so this setting 
does not need to be manually set. Note, that ``F_HOT_DIST_MODE_NONREL``
depends on a normalized-time parameter ``tau_coll``, which is added to the equation system
as a new UnknownQuantity whenever the ``ANALYTIC`` mode is used for ``f_hot`` combined 
with this distribution type. 


Class documentation
*******************

.. autoclass:: DREAM.Settings.Equations.HotElectronDistribution.HotElectronDistribution
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__

.. autoclass:: DREAM.Settings.Equations.RunawayElectronDistribution.RunawayElectronDistribution
   :members:
   :undoc-members:
   :show-inheritance:
   :special-members: __init__

