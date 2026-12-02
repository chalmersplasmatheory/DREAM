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
  split into ``NxiPass`` uniform cells each (unless refined, see below).
* The deeply trapped region, :math:`|\xi_0| < \min\xi_{0,{\rm T}}`, is split
  into ``NxiTrap`` uniform cells on each side of :math:`\xi_0=0`.
* Finally, every cell wider than ``dxiMax`` (e.g. between the boundary layers
  of neighbouring radial grid points) is split into uniform cells.

The number of pitch cells is therefore determined by DREAM, and can be read
from the output, e.g. as ``do.grid.hottail.xi.size``.

Runaway electrons are often concentrated very close to :math:`\xi_0=1`. For
example, the Rosenbluth-Putvinski avalanche source lies at
:math:`1-\xi_0\approx 1/\gamma` for :math:`\gamma\gg 1`. A uniform passing
region can only resolve this with a large ``NxiPass``. The passing region can
instead be refined towards :math:`\xi_0=1` by giving ``dxiPassMin``, the width of the
cell at :math:`\xi_0=1`. The following cells grow by the factor
``passGrowth`` (default 1.2) until they reach the width
:math:`\min[(1-\max\xi_{0,{\rm T}})/n_{\xi,\rm pass}, \Delta\xi_{\rm max}]`,
where :math:`\Delta\xi_{\rm max}` is ``dxiMax``, and the rest of the passing
region is filled with uniform cells. Alternatively, ``NxiInvGammaMax`` sets
``dxiPassMin`` so that ``NxiInvGammaMax`` cells cover
:math:`1-\xi_0 < 1/\gamma_{\rm max}`, where :math:`\gamma_{\rm max}` is the
Lorentz factor at the maximum momentum of the grid. Only :math:`\xi_0=1` is
refined, unless ``refineNegative=True``. The trapped region is not affected.
In cylindrical geometry, :math:`\xi_{0,{\rm T}}=0` at all radial grid points,
so the grid has no boundary layers and reduces to a pitch grid refined towards
:math:`\xi_0=1`.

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

Example: refinement towards :math:`\xi_0=1`
*******************************************
.. code-block:: python

   ds = DREAMSettings()
   ...
   ds.runawaygrid.setEnabled(True)
   ds.runawaygrid.setNp(200)
   ds.runawaygrid.setPmax(300)

   # Put 8 pitch cells in 1 - xi0 < 1/gamma_max (gamma_max = sqrt(1+300^2),
   # so 1/gamma_max ~ 3.3e-3). Away from xi0 = 1, the cells grow by a factor
   # 1.2 until they reach the width dxiMax.
   ds.runawaygrid.setTrappedPassingBoundaryLayerGrid(
       dxiMax=0.1, boundaryLayerWidth=1e-4,
       NxiInvGammaMax=8, passGrowth=1.2)

   # Alternatively, give the width of the cell at xi0 = 1 directly, and
   # refine towards xi0 = -1 as well (e.g. if the electric field is negative)
   ds.runawaygrid.setTrappedPassingBoundaryLayerGrid(
       dxiMax=0.1, boundaryLayerWidth=1e-4,
       dxiPassMin=2e-4, refineNegative=True)

Only one of ``dxiPassMin`` and ``NxiInvGammaMax`` may be given.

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


