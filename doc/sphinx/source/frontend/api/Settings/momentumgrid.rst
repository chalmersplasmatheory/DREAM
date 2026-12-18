.. _ds-momentumgrid:

MomentumGrid
=============
The ``hottailgrid`` and ``runawaygrid`` sections of a ``DREAMSettings`` object
specify settings for the hot-tail and runaway momentum grids. Both grids are of
the type ``MomentumGrid``, have the same options and grid types. The only
difference between the grids appears in the kernel where the runaway grid has
:math:`p^{\rm RE}_{1/2}=0` if the hot-tail grid is *disabled*, and
:math:`p^{\rm RE}_{1/2}=p^{\rm HT}_{\rm max}` if *enabled* (where
:math:`p^{\rm HT}_{\rm max}` is the maximum momentum on the hot-tail grid).

.. note::

   Since DREAM uses the finite-volume method, each momentum grid consists of
   two shifted momentum grids referred to as the *flux* and *distribution*
   grids.

   The **flux grid** is indexed with half-indices, starting with :math:`1/2`
   which denotes the point on the lower boundary, and ending with :math:`N+1/2`
   or :math:`\rm max`, denoting the point on the upper boundary. The flux grid
   is so called because it is where particle fluxes are evaluated.

   The points of the **distribution grid** are situated in between the points
   of the flux grid. They denote the points in which the distribution function
   is calculated.

Momentum coordinates
--------------------
As of this writing, DREAM can only use spherical coordinates (i.e. momentum
magnitude :math:`p` and cosine of pitch angle :math:`\xi`). The code has however
been designed with the intention of allowing the use of cylindrical coordinates
at some point in the future (i.e. momentum parallel :math:`p_\parallel` and
perpendicular :math:`p_\perp` to the magnetic field).

Enabling and disabling the grids
--------------------------------
Both momentum grids are enabled by default, but without resolution settings. A grid
that is not used must therefore be disabled explicitly, or the settings cannot
be saved:

.. code-block:: python

   ds = DREAMSettings()
   ...
   # Fluid simulation: no kinetic grids
   ds.hottailgrid.setEnabled(False)
   ds.runawaygrid.setEnabled(False)

The settings of a disabled grid are not checked. When only the runaway grid
is enabled, its lower boundary is ``pmin`` (0 by default, set with
``setPmin``) instead of the maximum momentum of the hot-tail grid.

Uniform grids
-------------
By default, both grids are uniform: :math:`p` is split into ``np`` equal cells
between the lower boundary of the grid and ``pmax``, and :math:`\xi` into
``nxi`` equal cells between :math:`-1` and :math:`1`. The lower boundary is
:math:`p=0` on the hot-tail grid, and on the runaway grid as described above
(``pmin`` if the hot-tail grid is disabled). With
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setXiType`
and the type ``XiGrid.TYPE_UNIFORM_THETA``, the pitch grid is instead uniform
in the pitch angle :math:`\theta = \arccos\xi`, which gives narrower cells in
:math:`\xi` close to :math:`\xi = \pm 1`.

.. code-block:: python

   from DREAM.DREAMSettings import DREAMSettings
   import DREAM.Settings.XiGrid as XiGrid

   ds = DREAMSettings()
   ...
   ds.hottailgrid.setNp(200)
   ds.hottailgrid.setPmax(1.5)
   ds.hottailgrid.setNxi(20)

   # Pitch grid uniform in theta instead of xi
   ds.hottailgrid.setXiType(XiGrid.TYPE_UNIFORM_THETA)

Bi-uniform grids
----------------
The method :py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setBiuniformGrid`
splits a grid into two uniform regions with different cell widths:

* ``psep``: ``npsep`` cells between the lower boundary and ``psep``, and
  ``np - npsep`` cells between ``psep`` and ``pmax``.
* ``xisep``: ``nxisep`` cells in :math:`-1 < \xi <` ``xisep``, and
  ``nxi - nxisep`` cells in ``xisep`` :math:`< \xi < 1`.
* ``thetasep``: a pitch grid uniform in :math:`\theta` in each region, with
  ``nthetasep`` cells in :math:`0 < \theta <` ``thetasep`` (i.e. close to
  :math:`\xi = 1`) and ``nxi - nthetasep`` cells in ``thetasep``
  :math:`< \theta < \pi`.

Instead of the number of cells in the first region, its fraction of the total
number of cells can be given (``npsep_frac``, ``nxisep_frac`` or
``nthetasep_frac``). The total numbers of cells are set with ``setNp`` and
``setNxi``, and the momentum and pitch grids can be bi-uniform independently.
Bi-uniform grids can be a useful tool to e.g. refine the thermal region of the
hot-tail grid in fully kinetic simulations, or increase the resolution near
:math:`\xi = 1`.

.. code-block:: python

   from DREAM.DREAMSettings import DREAMSettings

   ds = DREAMSettings()
   ...
   ds.hottailgrid.setNp(200)
   ds.hottailgrid.setPmax(1.5)
   # 100 cells in p < 0.1, and 100 cells in 0.1 < p < 1.5
   ds.hottailgrid.setBiuniformGrid(psep=0.1, npsep=100)

Custom grids
------------
The method :py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setCustomGrid`
sets the faces of the cells directly, as the increasing arrays ``p_f`` and
``xi_f``. The number of cells is then given by the arrays, and ``pmax`` is the
last element of ``p_f``. The first element of ``p_f`` is replaced by the lower
boundary of the grid, with a warning if they differ. ``xi_f`` must start at
:math:`-1` and end at :math:`1`. Either array may be omitted, in which case
that coordinate keeps its other settings.

.. code-block:: python

   import numpy as np
   from DREAM.DREAMSettings import DREAMSettings

   ds = DREAMSettings()
   ...
   # Hot-tail grid: 200 uniform cells up to p = 1.5
   ds.hottailgrid.setNp(200)
   ds.hottailgrid.setPmax(1.5)

   # Runaway grid: 200 cells from p = 1.5 to 200, whose width increases
   # quadratically from that of the last hot-tail cell
   p0, pmax, n = 1.5, 200, 200
   dp0 = 1.5/200
   i = np.arange(n)
   dp = dp0 + (pmax - p0 - n*dp0) * i**2 / np.sum(i**2)
   p_f = p0 + np.concatenate(([0], np.cumsum(dp)))
   xi_f = np.linspace(-1, 1, 41)
   ds.runawaygrid.setCustomGrid(p_f=p_f, xi_f=xi_f)

Refinement towards :math:`\xi_0=1`
----------------------------------
Runaway electrons are often concentrated very close to :math:`\xi_0=1`, in a
beam that becomes narrower in pitch as the momentum increases. A uniform pitch
grid can only resolve this with very many cells. The function
:py:func:`DREAM.Settings.XiGrid.refinePitchGridAtXi1` takes the faces
``xi_f`` of a pitch grid, and returns the faces of a grid refined towards
:math:`\xi_0=1`, which can then be passed to
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setCustomGrid`. The cells
of the given grid near :math:`\xi_0=1` are replaced by cells that start
with the width ``dxiAtXi1`` at :math:`\xi_0=1` and grow by the factor
``growthFactor`` (default 1.2), until they are as wide as the cells of the
given grid. The faces of the given grid next to the refined cells may be
moved, so that the cell widths keep increasing, and the rest of the input grid
is kept. With ``refineXiMinus1=True``, the grid is also refined towards
:math:`\xi_0=-1`.

If the beam width is not known in advance, ``NxiInvGammaMax`` and ``pmax``
can be given instead of ``dxiAtXi1``. They set ``dxiAtXi1`` so that
``NxiInvGammaMax`` cells cover :math:`1-\xi_0 < 1/\gamma_{\rm max}`, where
:math:`\gamma_{\rm max}` is the Lorentz factor at the maximum momentum
``pmax`` of the grid. This scale follows from the kinematics of large-angle
collisions: a knock-on electron of momentum :math:`p` created by a primary
moving along the magnetic field, as in the Rosenbluth-Putvinski source, has
:math:`\xi_0 = p/(\gamma+1)`, i.e. :math:`1-\xi_0 \approx 1/\gamma` for
:math:`p \gg 1`. Since it depends only on ``pmax``, the same
``NxiInvGammaMax`` gives a similar resolution of the beam when ``pmax`` is
changed. Note that the width of the runaway beam in practice often is smaller
than :math:`1/\gamma`, depending on the electric field, the plasma composition,
and which avalanche model is used.

.. code-block:: python

   import numpy as np
   from DREAM.DREAMSettings import DREAMSettings
   from DREAM.Settings.XiGrid import refinePitchGridAtXi1

   ds = DREAMSettings()
   ...
   ds.runawaygrid.setEnabled(True)
   ds.runawaygrid.setNp(200)
   ds.runawaygrid.setPmax(300)

   # Refine a uniform grid, putting 8 pitch cells in 1 - xi0 < 1/gamma_max
   # (gamma_max = sqrt(1+300^2))
   xi_f = np.linspace(-1, 1, 101)
   xi_f = refinePitchGridAtXi1(xi_f, NxiInvGammaMax=8, pmax=300)
   ds.runawaygrid.setCustomGrid(xi_f=xi_f)

   # Alternatively, give the width of the cell at xi0 = 1, and refine
   # towards xi0 = -1 as well
   xi_f = np.linspace(-1, 1, 101)
   xi_f = refinePitchGridAtXi1(xi_f, dxiAtXi1=2e-4, growthFactor=1.1, refineXiMinus1=True)
   ds.runawaygrid.setCustomGrid(xi_f=xi_f)

.. _ds-momentumgrid-trapped:

Trapped/passing boundary
------------------------
.. note::

   For kinetic simulations, the magnetic geometry used must be such that every
   magnetic field line has exactly one minimum and one maximum. For more details
   about this restriction, please see :ref:`radgrid-restrictions`.

In toroidal geometry, particles with
:math:`|\xi_0| < \sqrt{1-B_{\rm min}/B_{\rm max}}` will be trapped and bounce
back and forth in the magnetic field. Here, :math:`B_{\rm max}` is the maximum
magnetic field strength experienced along the flux surface/orbit, and
:math:`B_{\rm min}` is the minimum magnetic field strength, at which point the
particle instantaneously has :math:`\xi = \xi_0`.

To accurately resolve a distribution function in a toroidal magnetic field, the
set of points :math:`\xi_{0,{\rm T}}` referred to as the trapped-passing
boundary---which separates the particles which are trapped from those that are
passing in momentum space. Each radial point has its own boundary. DREAM
calculates these boundaries during initialization. The pitch grid is shared
by all radii, so its final size depends on the radial grid.

Exact trapped-passing faces
***************************

On a pitch-resolved grid, one can place a pitch face on each boundary and
balance the two passing fluxes and the trapped flux through a common
distribution value there. This value is eliminated locally. The option
is experimental and mutually exclusive with both boundary layer methods
below. Select a base grid first.

.. code-block:: python

   ds.hottailgrid.setNxi(32)
   ds.hottailgrid.setTrappedPassingFaces(radial=True)

With the default ``radial=False``, only the radial cell centres determine
the targets. With ``radial=True``, DREAM also inserts the boundaries on
the radial flux grid, including at the plasma edge. This resolves the
passing part of the Rechester--Rosenbluth (RR) diffusion weight on each
radial face. The grid generator mirrors the pitch faces in the trapped
region, inserts zero when trapping is present and may move nearby faces.
Check the final pitch grid in the output. If inserting faces turns a
single pitch cell into a resolved grid, DREAM warns and solves the
pitch-resolved equation. The arrays ``tpface_minus`` and
``tpface_plus`` give the local face indices, both zero for an untrapped
surface. The singular point metric ``Vprime_f2`` is set to zero there.

Centred, upwind, TCDF and OSPRE pitch advection are supported. Both
limiters use upwind at the junction and when the second upstream cell
would lie across it. Other directions retain their own settings. Ripple
scattering and time-dependent magnetic pitch advection are unsupported.
For initial data specified as a distribution, give each trapped orbit
the same initial value at both pitch signs.

For weak-field response studies, compare with centred pitch interpolation.
Upwinding can introduce numerical diffusion proportional to :math:`|E|`,
even when the solution is symmetric under field reversal. This can mask
the quadratic response of the even part of the distribution.

For prescribed kinetic radial advection or diffusion, use ``radial=True``.
At a trapped radial face, including the wall, each pitch sign then
carries half the folded orbit weight. DREAM evaluates each radial
stencil with the coefficient at that sign and adds the two fluxes in
the trapped equation. If the coefficient describes a whole trapped
orbit, give it the same value at both signs. With centre alignment
alone, a trapped face can sample only one of two passing populations.
Prescribed coefficients use the ordinary radial stencil without the RR
reconstruction described below.

When prescribing kinetic RR transport with the Python interface,
the grid above enables flux reconstruction at the end of each passing
interval by default. For example, with a constant magnetic perturbation,

.. code-block:: python

   ds.eqsys.f_hot.transport.setMagneticPerturbation(0.004)

This keeps :math:`p,\xi_0` fixed during radial diffusion. The two passing
directions exchange particles at the crossing. Transmission into a
neighbouring trapped cell depends on the pitch scattering frequency.
The coefficient ``Drr`` includes the transmitted flux coefficient. The
local exchange between the two passing directions is assembled separately.
Use ``reconstructTP=False`` for a comparison on the same grid.
With reconstruction disabled, passing directions can remain disconnected
under radial diffusion even when they meet before the next radial face.
This can affect the current at large diffusivity.

The default is resolved when writing the settings. Files with no
``reconstructtp`` entry retain their original behaviour (off).
Neither option changes the radial wall condition. For the runaway grid,
use ``ds.runawaygrid`` and ``ds.eqsys.f_re.transport``.

Trapped-passing boundary layers
*******************************
Boundary layers are inserted into any of the pitch grids above (uniform,
bi-uniform, or custom) by calling
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayers`.
DREAM then places each :math:`\pm\xi_{0,{\rm T}}` in the middle of a narrow
cell, of width about ``boundaryLayerWidth`` (boundaries that are very close
may share a cell). Adding boundary layers changes the pitch grid as follows:

* In the trapped region at :math:`\xi_0<0`, the faces are replaced by the
  mirror image of those at :math:`\xi_0>0`.
* Faces that end up inside boundary layer cells are removed, and faces located
  very close to the boundary layer cells may be moved or removed to avoid
  excessively narrow pitch cells.

By adding trapped-passing boundary layers, a (symmetric) grid grows by at most
four cells per radial grid point compared with the original grid. The boundary layer
cells should be narrow enough to have a negligible volume; a width of about
:math:`10^{-4}` (the default) is typically sufficient.

.. code-block:: python

   from DREAM.DREAMSettings import DREAMSettings

   ds = DREAMSettings()
   ...
   ds.hottailgrid.setNxi(40)
   ds.hottailgrid.setTrappedPassingBoundaryLayers(insert=True, boundaryLayerWidth=1e-4)

Trapped-passing boundary layer grid
***********************************
The method
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayerGrid`
instead generates a complete pitch grid with boundary layers. Each
:math:`\pm\xi_{0,{\rm T}}` lies in the middle of a cell of width
``boundaryLayerWidth``, the passing regions are split into ``NxiPass`` uniform
cells each, the deeply trapped region into ``NxiTrap`` uniform cells on each
side of :math:`\xi_0=0`, and every cell wider than ``dxiMax`` is split into
uniform cells. (The trapped-passing boundaries can also be given explicitly,
with ``xi0Trapped``, which is rarely needed.)

.. code-block:: python

   ds.hottailgrid.setTrappedPassingBoundaryLayerGrid(dxiMax=0.05, boundaryLayerWidth=1e-4)

Object documentation
--------------------

.. autoclass:: DREAM.Settings.MomentumGrid.MomentumGrid
   :members:
   :undoc-members:
   :special-members: __init__, __contains__, __getitem__

.. autofunction:: DREAM.Settings.XiGrid.refinePitchGridAtXi1
