# Settings for a p (momentum) grid

import numpy as np
from DREAM.DREAMException import DREAMException
from DREAM.Settings.Equations.EquationException import EquationException
from .. helpers import scal


TYPE_UNIFORM = 1
TYPE_BIUNIFORM = 2
TYPE_UNIFORM_THETA = 3
TYPE_BIUNIFORM_THETA = 4
TYPE_CUSTOM = 5
TYPE_TRAPPED = 6

# Smallest allowed width of the pitch cell at xi0 = 1 in the refined grid
REFINED_DXI_AT_XI1_LOWER = 1e-10
# Largest allowed number of refined cells in the refined grid
REFINED_MAX_CELLS = 1000


def _refineTowardsOne(xi_f, dxiAtXi1, growthFactor):
    """
    Refine the pitch grid with faces 'xi_f' towards xi0 = 1 (see
    refinePitchGridAtXi1()). Only faces in (0, 1] are changed.
    """
    f = np.asarray(xi_f, dtype=float)
    tol = 1e-12

    # Given cells that overlap (lo, hi)
    def overlapping(lo, hi):
        i1 = max(1, np.searchsorted(f, lo+tol, side='right'))
        i2 = min(len(f)-1, max(i1, np.searchsorted(f, hi-tol, side='left')))
        return f[i1:i2+1] - f[i1-1:i2]

    # Refined faces, from xi0 = 1 downwards. A refined cell is added as long
    # as it is narrower than the given cells it overlaps, and does not reach
    # xi0 = 0. Faces of the given grid inside the refined region are dropped.
    refined = [1.0]
    x, w = 1.0, dxiAtXi1
    while x - w > tol and w < np.min(overlapping(x-w, x)):
        x -= w
        refined.append(x)
        w *= growthFactor

        if len(refined) > REFINED_MAX_CELLS:
            raise DREAMException(
                "XiGrid: More than {} refined pitch cells (dxiAtXi1 = {}, growthFactor = {}). "
                "Increase 'dxiAtXi1' or 'growthFactor'.".format(REFINED_MAX_CELLS, dxiAtXi1, growthFactor))

    # Join the refined cells to the given grid, whose faces below the last
    # refined face are a1 > a2 > ... If the cell [a1, xEnd] is narrower than
    # the last refined cell, the cells [ak, ..., a1, xEnd] are replaced by the
    # fewest equal cells that are not wider than the given cells they
    # overlap, for k = 2, 3, ... (with ak >= 0), until these are not narrower
    # than the last refined cell. If no such k exists, the last refined face
    # is dropped and the join is tried again.
    while len(refined) > 1:
        xEnd, wLast = refined[-1], refined[-2] - refined[-1]
        below = f[f < xEnd - tol]
        if xEnd - below[-1] >= wLast - tol:
            return np.concatenate((below, refined[::-1]))
        for k in range(2, len(below)+1):
            ak = below[-k]
            if ak < 0:
                break
            n = 1
            while True:
                e = np.linspace(ak, xEnd, n+1)
                if all(e[i+1]-e[i] <= np.max(overlapping(e[i], e[i+1]))*(1+1e-10) for i in range(n)):
                    break
                n += 1
            if (xEnd - ak)/n >= wLast - tol:
                return np.concatenate((below[:-k+1], e[1:-1], refined[::-1]))
        refined.pop()

    raise DREAMException(
        "XiGrid: The pitch grid could not be refined, since 'dxiAtXi1' ({}) is too large "
        "compared with the cell of the given grid at xi0 = 1 ({}).".format(dxiAtXi1, f[-1]-f[-2]))


def refinePitchGridAtXi1(xi_f, dxiAtXi1, growthFactor=1.2, refineXiMinus1=False):
    """
    Refine a pitch grid towards xi0 = 1.

    Starting from xi0 = 1, the faces of the given grid are replaced by cells
    that start with the width ``dxiAtXi1`` and grow by the factor
    ``growthFactor``, as long as they are narrower than the cells of the given
    grid they replace. Where the refined cells end, the cells up to the given
    grid are never narrower than the last refined cell, nor wider than the
    given cells they overlap. To achieve this, the faces of the given grid next
    to the refined cells may be replaced by equally spaced faces; the rest of
    the given grid is kept. Only faces in (0, 1] are changed.

    :param xi_f:                 Faces of the given pitch grid (increasing, from -1 to 1).
    :param float dxiAtXi1:       Width of the cell at xi0 = 1.
    :param float growthFactor:   Size ratio (> 1) of neighbouring refined cells.
    :param bool refineXiMinus1:  If ``True``, also refine towards xi0 = -1.

    :return: Increasing array of faces from -1 to 1.
    """
    xi_f = np.asarray(xi_f, dtype=float)
    dxiAtXi1, growthFactor = float(dxiAtXi1), float(growthFactor)
    if xi_f.size < 2 or xi_f[0] != -1 or xi_f[-1] != 1 or np.any(np.diff(xi_f) <= 0):
        raise DREAMException("XiGrid: The pitch grid to refine must be increasing, from -1 to 1.")
    if dxiAtXi1 < REFINED_DXI_AT_XI1_LOWER:
        raise DREAMException("XiGrid: 'dxiAtXi1' must be >= {}. Given: {}.".format(REFINED_DXI_AT_XI1_LOWER, dxiAtXi1))
    if growthFactor <= 1:
        raise DREAMException("XiGrid: 'growthFactor' must be > 1. Given: {}.".format(growthFactor))

    f = _refineTowardsOne(xi_f, dxiAtXi1, growthFactor)
    if refineXiMinus1:
        f = -_refineTowardsOne(-f[::-1], dxiAtXi1, growthFactor)[::-1]

    return f


def uniformPitchGridFaces(dxiMax):
    """
    Faces of a uniform pitch grid with cells no wider than ``dxiMax`` and a
    face at xi0 = 0.
    """
    dxiMax = float(dxiMax)
    if not (0 < dxiMax <= 1):
        raise DREAMException("XiGrid: 'dxiMax' must be in (0, 1]. Given: {}.".format(dxiMax))
    # (the small offset prevents round-off from adding a cell when 1/dxiMax
    # is an integer)
    n = max(1, int(np.ceil(1/dxiMax - 1e-10)))
    f = np.linspace(-1, 1, 2*n+1)
    f[n] = 0.0
    return f


class XiGrid:
    def __init__(self, name, parent, ttype=TYPE_UNIFORM, nxi=0, data=None):
        """
        Constructor.

          name:  Name of grid (e.g. 'hottailgrid' or 'runawaygrid')
        AND
          ttype: Grid type.
          np:    Number of p grid points.
          pmax:  Maximum value of p.
        OR
          data:  Dictionary containing all of the above settings
                 (except 'ttype' should be called 'xigrid')
        """
        self.name = name
        self.parent = parent

        self.nxisep = None
        self.nxisep_frac = None
        self.xisep  = None
        self.nthetasep = None
        self.nthetasep_frac = None
        self.thetasep  = None

        self.trapped_dxiMax = None
        self.trapped_NxiPass = None
        self.trapped_NxiTrap = None
        self.trapped_blWidth = None     # Trapped/passing boundary layer width

        # Custom grid: insert cells around the trapped-passing boundaries
        self.custom_insertBoundaryLayers = False
        self.custom_blWidth = 1e-4
        # Parameters of setRefinedGridAtXi1() (the faces are generated in todict(),
        # when pmax is known)
        self.refined = None

        self.xi_f = None

        if data is not None:
            self.fromdict(data)
        else:
            self.setType(ttype=ttype)
            self.setNxi(nxi)


    ####################
    # GETTERS
    ####################
    def getNxi(self): return self.nxi
    def getType(self): return self.type


    ####################
    # SETTERS
    ####################
    def setNxi(self, nxi):
        if self.type == TYPE_CUSTOM and self.refined is not None:
            raise DREAMException(
                "XiGrid {}: The number of pitch cells of the grid refined towards xi0 = 1 is set by "
                "its parameters and cannot be set with 'setNxi()'.".format(self.name))
        self.nxi = int(nxi)


    def setBiuniform(self, xisep=None, nxisep = None, nxisep_frac = None,thetasep = None, nthetasep =None, nthetasep_frac=None ):
       
        if xisep is not None:
            self.type = TYPE_BIUNIFORM
            self.xisep = float(xisep)
            if nxisep is not None:
                self.nxisep = int(nxisep)
                self.nxisep_frac = None
            elif nxisep_frac is not None:
                self.nxisep = None
                self.nxisep_frac = nxisep_frac
            else:
                raise DREAMException("XiGrid biuniform {}: nxisep or nxisep_frac must be set.")
        elif thetasep is not None:
            self.type = TYPE_BIUNIFORM_THETA
            self.thetasep = float(thetasep)
            if nthetasep is not None:
                self.nthetasep = int(nthetasep)
                self.nthetasep_frac = None
            elif nthetasep_frac is not None:
                self.nthetasep = None
                self.nthetasep_frac = nthetasep_frac
            else:
                raise DREAMException("XiGrid biuniform theta {}: nthetasep or nthetasep_frac must be set.")
        else:	
            raise DREAMException("XiGrid biuniform  {}: thetasep or xisep must be set.")

    def setCustomGridPoints(self, xi_f, insertBoundaryLayers=False, boundaryLayerWidth=1e-4):
        """
        Set an arbitrary custom grid point distribution
        on the pitch flux grid (i.e. the locations of
        the cell edges). This overrides the grid resolution
        'nxi', which will be taken as the number of cells
        described by the prescribed grid points.

        If ``insertBoundaryLayers`` is ``True``, DREAM inserts a narrow cell
        around each trapped-passing boundary and adjusts the faces of
        ``xi_f`` next to these cells. The number of cells is then known only
        from the output. In the trapped region, the faces at xi0 < 0 are
        then replaced by the mirror image of those at xi0 > 0. Without
        boundary layers, ``xi_f`` should be mirror symmetric there (DREAM
        warns otherwise), since the distribution at xi0 < 0 is set equal to
        that at -xi0.

        :param float xi_f:                  List of pitch flux grid points
        :param bool insertBoundaryLayers:   Insert cells around the trapped-passing boundaries
        :param float boundaryLayerWidth:    Nominal width of the cell around each trapped-passing boundary
        """
        self._setCustomGridPoints(xi_f, insertBoundaryLayers, boundaryLayerWidth)
        self.refined = None


    def _setCustomGridPoints(self, xi_f, insertBoundaryLayers, boundaryLayerWidth, warn=True):
        """
        Set the custom grid points (see setCustomGridPoints()).
        """
        self.type = TYPE_CUSTOM
        if type(xi_f)==list:
            xi_f = np.array(xi_f)
        if np.size(xi_f)<2:
            raise EquationException("XiGrid: Custom grid point vector 'xi_f' must have size 2 or greater.")
        for i in range(np.size(xi_f)-1):
            if not xi_f[i+1]>xi_f[i]:
                raise EquationException("XiGrid: Custom grid points 'xi_f' must be an array of increasing numbers.")
        if np.min(xi_f)!=-1 or np.max(xi_f)!=1:
            raise EquationException("XiGrid: Custom pitch grid must span [-1,1].")
        self.xi_f = xi_f
        if warn and self.nxi != 0:
            print("*WARNING* XiGrid: Prescibing custom pitch grid overrides 'nxi'.")
        self.nxi = np.size(self.xi_f) - 1
        self.custom_insertBoundaryLayers = bool(insertBoundaryLayers)
        self.custom_blWidth = float(boundaryLayerWidth)


    def setRefinedGridAtXi1(self, dxiMax=None, dxiAtXi1=None, NxiInvGammaMax=None, growthFactor=1.2,
                            refineXiMinus1=False, xi_f=None, insertBoundaryLayers=True,
                            boundaryLayerWidth=1e-4):
        """
        See :py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setRefinedPitchGridAtXi1`.
        """
        if (dxiMax is None) == (xi_f is None):
            raise DREAMException("XiGrid {}: Exactly one of 'dxiMax' and 'xi_f' must be given.".format(self.name))
        if (dxiAtXi1 is None) == (NxiInvGammaMax is None):
            raise DREAMException("XiGrid {}: Exactly one of 'dxiAtXi1' and 'NxiInvGammaMax' must be given.".format(self.name))
        if NxiInvGammaMax is not None and int(NxiInvGammaMax) < 1:
            raise DREAMException("XiGrid {}: 'NxiInvGammaMax' must be > 0.".format(self.name))

        self.refined = {
            'xi_f': uniformPitchGridFaces(dxiMax) if xi_f is None else np.array(xi_f, dtype=float),
            'dxiAtXi1': None if dxiAtXi1 is None else float(dxiAtXi1),
            'NxiInvGammaMax': None if NxiInvGammaMax is None else int(NxiInvGammaMax),
            'growthFactor': float(growthFactor),
            'refineXiMinus1': bool(refineXiMinus1),
        }
        self.type = TYPE_CUSTOM
        self.xi_f = None
        self.custom_insertBoundaryLayers = bool(insertBoundaryLayers)
        self.custom_blWidth = float(boundaryLayerWidth)

        # Check the parameters and set 'nxi' now, if possible (the number of
        # cells may still change when boundary layers are inserted)
        if NxiInvGammaMax is None or self.parent.pgrid.pmax is not None:
            self.nxi = self.getRefinedGridFaces().size - 1


    def getRefinedDxiAtXi1(self):
        """
        Returns the width of the pitch cell at xi0 = 1 of the grid set with
        setRefinedGridAtXi1(). If 'NxiInvGammaMax' was given, the width is chosen
        so that NxiInvGammaMax cells, growing by the factor growthFactor, sum to
        1/gamma_max, with gamma_max = sqrt(1+pmax^2). (The refinement stops
        when the cells reach the width of the given grid, so fewer cells may
        end up in 1 - xi0 < 1/gamma_max if 1/gamma_max is comparable to it.)
        """
        r = self.refined
        if r['NxiInvGammaMax'] is None:
            return r['dxiAtXi1']

        pmax = self.parent.pgrid.pmax
        if pmax is None:
            raise DREAMException("XiGrid {}: 'pmax' must be set to use 'NxiInvGammaMax'.".format(self.name))

        # The cells have the widths dxiAtXi1*q^i, i = 0, ..., N-1, which sum
        # to dxiAtXi1*(q^N-1)/(q-1). Setting this equal to 1/gammaMax gives
        # dxiAtXi1 = (q-1)/(gammaMax*(q^N-1)).
        gammaMax = np.sqrt(1 + pmax**2)
        q = r['growthFactor']
        N = r['NxiInvGammaMax']
        return (q-1)/(gammaMax*(q**N-1))


    def getRefinedGridFaces(self):
        """
        Returns the faces of the grid set with setRefinedGridAtXi1().
        """
        r = self.refined
        dxiAtXi1 = self.getRefinedDxiAtXi1()
        try:
            return refinePitchGridAtXi1(r['xi_f'], dxiAtXi1, r['growthFactor'], r['refineXiMinus1'])
        except DREAMException as e:
            if r['NxiInvGammaMax'] is None:
                raise
            pmax = self.parent.pgrid.pmax
            raise DREAMException(
                "XiGrid {}: 'NxiInvGammaMax' = {} gives the width {} of the cell at xi0 = 1 "
                "(1/gamma_max = {} at pmax = {}), for which the refinement failed: {} Increase "
                "'NxiInvGammaMax', use a coarser grid, or give 'dxiAtXi1' instead.".format(
                    self.name, r['NxiInvGammaMax'], dxiAtXi1, 1/np.sqrt(1+pmax**2), pmax, e)) from e


    def setTrappedPassingBoundaryLayerGrid(self, dxiMax=2, NxiPass=1, NxiTrap=1, boundaryLayerWidth=1e-3):
        self.setType(TYPE_TRAPPED)

        self.trapped_dxiMax = float(dxiMax)
        self.trapped_NxiPass = int(NxiPass)
        self.trapped_NxiTrap = int(NxiTrap)
        self.trapped_blWidth = float(boundaryLayerWidth)


    def setType(self, ttype):
        """
        Set the type of xi grid generator.
        """
        if ttype in [TYPE_UNIFORM,TYPE_BIUNIFORM,TYPE_UNIFORM_THETA,TYPE_BIUNIFORM_THETA,TYPE_CUSTOM,TYPE_TRAPPED]:
            self.type = ttype
            if ttype != TYPE_CUSTOM:
                self.refined = None
        else:
            raise DREAMException("XiGrid {}: Unrecognized grid type specified: {}.".format(self.name, ttype))


    def fromdict(self, data):
        """
        Load this xi-grid from the specified dictionary.
        """
        self.type = data['xigrid']
        self.nxi  = data['nxi']
        if self.type == TYPE_BIUNIFORM:
            self.xisep  = data['xisep']
            if 'nxisep' in data:
                self.nxisep = int(scal(data['nxisep']))
            elif 'nxisep_frac' in data:
                self.nxisep_frac = float(scal(data['nxisep_frac']))
        
        elif self.type == TYPE_BIUNIFORM_THETA:
            self.thetasep  = data['xisep']
            if 'nxisep' in data:
                self.nthetasep = int(scal(data['nxisep']))
            elif 'nxisep_frac' in data:
                self.nthetasep_frac = float(scal(data['nxisep_frac']))
        elif self.type == TYPE_CUSTOM:
            self.xi_f = data['xi_f']
            self.refined = None
            # Settings written before these options existed have no keys
            self.custom_insertBoundaryLayers = False
            self.custom_blWidth = 1e-4
            if 'insertboundarylayers' in data:
                self.custom_insertBoundaryLayers = bool(scal(data['insertboundarylayers']))
            if 'boundarylayerwidth' in data:
                self.custom_blWidth = float(scal(data['boundarylayerwidth']))
        elif self.type == TYPE_TRAPPED:
            self.trapped_dxiMax = float(scal(data['dximax']))
            self.trapped_NxiPass = int(scal(data['nxipass']))
            self.trapped_NxiTrap = int(scal(data['nxitrap']))
            self.trapped_blWidth = float(scal(data['boundarylayerwidth']))
            
        self.verifySettings()


    def todict(self, verify=True):
        """
        Returns a Python dictionary containing all settings of
        this XiGrid object.
        """
        if self.type == TYPE_CUSTOM and self.refined is not None:
            self._setCustomGridPoints(
                self.getRefinedGridFaces(), self.custom_insertBoundaryLayers,
                self.custom_blWidth, warn=False
            )

        if verify:
            self.verifySettings()

        data = { 
            'xigrid': self.type, 
            'nxi': self.nxi,
        }
        if self.type == TYPE_BIUNIFORM:
            if self.nxisep is not None:
                data['nxisep'] = self.nxisep
            elif self.nxisep_frac is not None:
                #data['nxisep'] = int(round(self.nxi*self.nxisep_frac))
                data['nxisep_frac'] = self.nxisep_frac
            else:
                raise DREAMException("XiGrid {}: Neither 'nxisep' nor 'nxisep_frac' have been specified.".format(self.name))

            data['xisep'] = self.xisep
            
        elif self.type == TYPE_BIUNIFORM_THETA:
            if self.nthetasep is not None:
                data['nxisep'] = self.nthetasep
            elif self.nthetasep_frac is not None:
                #data['nxisep'] = int(round(self.nxi*self.nthetasep_frac))
                data['nxisep_frac'] = self.nthetasep_frac

            data['xisep'] = self.thetasep
        elif self.type == TYPE_CUSTOM:
            data['xi_f'] = self.xi_f
            data['insertboundarylayers'] = self.custom_insertBoundaryLayers
            data['boundarylayerwidth'] = self.custom_blWidth
        elif self.type == TYPE_TRAPPED:
            data['dximax'] = self.trapped_dxiMax
            data['nxipass'] = self.trapped_NxiPass
            data['nxitrap'] = self.trapped_NxiTrap
            data['boundarylayerwidth'] = self.trapped_blWidth

        return data

    
    def verifySettings(self):
        """
        Verify that all (mandatory) settings are set and consistent.
        """
        if not self.parent.enabled:
            return

        if self.type == TYPE_CUSTOM and self.refined is not None:
            # The faces are generated in todict(); this checks the parameters
            self.getRefinedGridFaces()
        elif self.type in [TYPE_UNIFORM,TYPE_BIUNIFORM,TYPE_UNIFORM_THETA,TYPE_BIUNIFORM_THETA,TYPE_CUSTOM]:
            if self.nxi is None or self.nxi <= 0:
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nxi': {}. Must be > 0.".format(self.name, self.nxi))
        elif self.type in [TYPE_TRAPPED]:
            # No further checkes required here
            pass
        else:
            raise DREAMException("XiGrid {}: Unrecognized grid type specified: {}.".format(self.name, self.type))

        if self.type == TYPE_CUSTOM and self.custom_insertBoundaryLayers \
                and not (0 < self.custom_blWidth < 1):
            raise DREAMException("XiGrid {}: 'boundaryLayerWidth' must be in (0, 1). Given: {}.".format(self.name, self.custom_blWidth))

        if self.type == TYPE_BIUNIFORM:
            if self.nxisep is not None and (self.nxisep <= 0 or self.nxisep >= self.nxi):
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nxisep': {}. Must be > 0 and < nxi.".format(self.name, self.nxisep))
            if self.nxisep_frac is not None and (self.nxisep_frac <= 0 or self.nxisep_frac >= 1):
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nxisep_frac': {}. Must be > 0 and < 1.".format(self.name, self.nxisep))
            elif self.nxisep is None and self.nxisep_frac is None:
                raise DREAMException("XiGrid {}: Neither 'nxisep' nor 'nxisep_frac' have been specified.".format(self.name))
            elif self.xisep is None or self.xisep <= -1 or self.xisep >= 1:
                raise DREAMException("XiGrid {}: Invalid value assigned to 'xisep': {}. Must be > -1 and < 1.".format(self.name, self.xisep))
                
        elif self.type == TYPE_BIUNIFORM_THETA:
            if self.nthetasep is not None and (self.nthetasep <= 0 or self.nthetasep >= self.nxi):
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nthetasep': {}. Must be > 0 and < nxi.".format(self.name, self.nthetasep))
            elif self.nthetasep_frac is not None and (self.nthetasep_frac <= 0 or self.nthetasep_frac >= 1):
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nthetasep_frac': {}. Must be > 0 and < 1.".format(self.name, self.nthetasep_frac))
            elif self.nthetasep is None and self.nthetasep_frac is None:
                raise DREAMException("XiGrid {}: Neither 'nthetasep' nor 'nthetasep_frac' have been specified.".format(self.name))
            elif self.thetasep is None or self.thetasep <= 0 or self.thetasep >= np.pi:
                raise DREAMException("XiGrid {}: Invalid value assigned to 'thetasep': {}. Must be > 0 and < pi.".format(self.name, self.thetasep))
        elif self.type == TYPE_TRAPPED:
            if self.trapped_dxiMax <= 0:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'dxiMax' must be > 0.".format(self.name))
            elif self.trapped_NxiPass < 1:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'NxiPass' must be > 0.".format(self.name))
            elif self.trapped_NxiTrap < 1:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'NxiTrap' must be > 0.".format(self.name))
            elif self.trapped_blWidth <= 0:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'boundaryLayerWidth' must be > 0.".format(self.name))


