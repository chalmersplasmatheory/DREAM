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

.. todo::

   Describe the need to explicitly disabled undesired momentum grids.

.. todo::

   Describe the use of the bi-uniform momentum grids.

.. todo::

   Describe the use of the custom momentum grids.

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
passing in momentum space---must be resolved very accurately (i.e. we must place
grid points very close to these points). DREAM provides a particular grid type
for automatically locating the trapped-passing boundary and placing grid points
in appropriate locations. To use this grid, call the method
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayerGrid`
on the desired momentum grid.

Each radial grid point has its own trapped-passing boundary
:math:`\xi_{0,{\rm T}}`. Since the pitch grid is the same at all radial grid
points, it contains a boundary layer for each of them, so the number of pitch
cells grows with the number of radial grid points. The grid is assembled as
follows:

* Each :math:`\pm\xi_{0,{\rm T}}` lies in the middle of a cell of width
  ``boundaryLayerWidth``. This should generally be a very small number; if it
  is too large, the solution can behave weirdly close to the trapped-passing
  boundary.
* The passing regions, :math:`\max\xi_{0,{\rm T}} < |\xi_0| \leq 1`, are
  split into ``NxiPass`` uniform cells each.
* The deeply trapped region, :math:`|\xi_0| < \min\xi_{0,{\rm T}}`, is split
  into ``NxiTrap`` uniform cells on each side of :math:`\xi_0=0`.
* Finally, every cell wider than ``dxiMax`` (e.g. between the boundary layers
  of neighbouring radial grid points) is split into uniform cells.

The number of pitch cells is therefore determined by DREAM, and can be read
from the output, e.g. as ``do.grid.hottail.xi.size``.

DREAM warns if a pitch grid with more than one cell has no boundary layers in
toroidal geometry.

.. note::

   The original version of the method
   :py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayerGrid`
   required the user to manually specify the location of the trapped-passing
   boundary at every radial grid point using the ``xi0Trapped`` parameter. In
   more recent versions, however, the trapped-passing boundary can be automatically
   calculated by DREAM during initialization. This is practically always the
   desired behaviour, in which case ``xi0Trapped`` need not be specified.

Example
*******
.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.hottailgrid.setTrappedPassingBoundaryLayerGrid(dxiMax=1e-3, boundaryLayerWidth=1e-4)

Boundary layers in a custom pitch grid
**************************************
The boundary layers can also be inserted into any custom pitch grid, set with
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setCustomGrid` or
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setRefinedPitchGridAtXi1`,
by calling
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayers`. DREAM then
places each :math:`\pm\xi_{0,{\rm T}}` in a narrow cell, of width about
``boundaryLayerWidth`` (boundaries that are very close may share a cell), and
changes the given grid as follows:

* In the trapped region at :math:`\xi_0<0`, the faces are replaced by the
  mirror image of those at :math:`\xi_0>0`. There, the distribution function
  is set equal to that at :math:`-\xi_0`, so these cells do not add
  resolution.
* Faces of this grid next to the boundary layer cells may be moved or
  removed, but no cell is made wider than the cells of this grid it overlaps.
  Elsewhere, and at :math:`\xi_0 = -1, 0, 1`, the faces are kept (unless
  they lie inside a boundary layer cell).

The number of pitch cells is therefore known only from the output, but
the grid grows by at most four cells per radial grid point compared with the
grid from the first step.
The boundary layer cells should be narrow enough to have a negligible
volume; a width of about :math:`10^{-4}` (the default) is typically
sufficient.

Refinement towards :math:`\xi_0=1`
**********************************
Runaway electrons are often concentrated very close to :math:`\xi_0=1`, in a
beam that becomes narrower in pitch as the momentum increases. A uniform pitch
grid can only resolve this with very many cells. The method
:py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setRefinedPitchGridAtXi1`
refines a pitch grid towards :math:`\xi_0=1`. The grid to refine is either
uniform, with cells no wider than ``dxiMax``, or any grid given by its faces
``xi_f``. Its cells near :math:`\xi_0=1` are replaced by cells that start
with the width ``dxiAtXi1`` at :math:`\xi_0=1` and grow by the factor
``growthFactor`` (default 1.2), until they are as wide as the cells of the
given grid. The face of the given grid next to the refined cells may be
moved, so that the cell widths keep increasing, and the rest of the given grid
is kept. With ``refineXiMinus1=True``, the grid is also refined towards
:math:`\xi_0=-1`.
In toroidal geometry, the boundary layers should then be inserted as
described above. The faces can also be generated without a
momentum grid, with :py:func:`DREAM.Settings.XiGrid.refinePitchGridAtXi1`.

Since the cell widths grow geometrically, ``dxiAtXi1`` should be set by the
narrowest beam, at the largest momenta.

If the beam width is not known in advance, ``NxiInvGammaMax`` can be given
instead of ``dxiAtXi1``. It sets ``dxiAtXi1`` so that ``NxiInvGammaMax``
cells cover :math:`1-\xi_0 < 1/\gamma_{\rm max}`, where
:math:`\gamma_{\rm max}` is the Lorentz factor at the maximum momentum of the
grid. This scale follows from the kinematics of large-angle collisions: a
knock-on electron of momentum :math:`p` created by a primary moving along the
magnetic field, as in the Rosenbluth-Putvinski source, has
:math:`\xi_0 = p/(\gamma+1)`, i.e. :math:`1-\xi_0 \approx 1/\gamma` for
:math:`p \gg 1`. Since it depends only on ``pmax``, the same
``NxiInvGammaMax`` gives a similar resolution of the beam when ``pmax`` is
changed. The width of the runaway beam can be several times smaller than
:math:`1/\gamma`, depending on the electric field, the plasma composition and
how the secondaries are created, so the number of cells across the beam is
smaller than ``NxiInvGammaMax``.

.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.runawaygrid.setEnabled(True)
   ds.runawaygrid.setNp(200)
   ds.runawaygrid.setPmax(300)

   # Put 8 pitch cells in 1 - xi0 < 1/gamma_max (gamma_max = sqrt(1+300^2))
   ds.runawaygrid.setRefinedPitchGridAtXi1(dxiMax=0.02, NxiInvGammaMax=8)
   ds.runawaygrid.setTrappedPassingBoundaryLayers(boundaryLayerWidth=1e-4)

   # Alternatively, give the width of the cell at xi0 = 1, and refine
   # towards xi0 = -1 as well
   ds.runawaygrid.setRefinedPitchGridAtXi1(dxiMax=0.02, dxiAtXi1=2e-4, refineXiMinus1=True)

   # Refine a given pitch grid
   xi_f = np.sin(np.linspace(-np.pi/2, np.pi/2, 41))
   ds.runawaygrid.setRefinedPitchGridAtXi1(xi_f=xi_f, NxiInvGammaMax=8)

Object documentation
--------------------

.. autoclass:: DREAM.Settings.MomentumGrid.MomentumGrid
   :members:
   :undoc-members:
   :special-members: __init__, __contains__, __getitem__

Examples
--------
Run with a basic hot-tail grid and no fluid runaways:

.. code-block:: python

   from DREAM.DREAMSettings import DREAMSettings
   import DREAM.Settings.CollisionHandler as Collisions

   ds = DREAMSettings()
   ...
   ds.hottailgrid.set(np=500, nxi=10, pmax=5)
   ds.runawaygrid.setEnabled(False)
   ...


