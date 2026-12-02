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

# Smallest allowed (non-zero) width of the pitch cell at xi = 1 in the refined
# trapped/passing grid (same as DXI_PASS_MIN_LOWER in the kernel)
TRAPPED_DXI_PASS_MIN_LOWER = 1e-10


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
        self.trapped_blWidth = None         # Trapped/passing boundary layer width
        self.trapped_dxiPassMin = 0         # Width of the cell at xi=1 (0 = no refinement)
        self.trapped_NxiInvGammaMax = None  # Alternative to dxiPassMin (see setTrappedPassingBoundaryLayerGrid)
        self.trapped_passGrowth = 1.2       # Size ratio of neighbouring cells in the refined passing region
        self.trapped_refineNegative = False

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

    def setCustomGridPoints(self, xi_f):
        """
        Set an arbitrary custom grid point distribution
        on the pitch flux grid (i.e. the locations of
        the cell edges). This overrides the grid resolution
        'nxi', which will be taken as the number of cells
        described by the prescribed grid points.

        :param float xi_f: List of pitch flux grid points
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
        if self.nxi != 0:
            print("*WARNING* XiGrid: Prescibing custom pitch grid overrides 'nxi'.")
        self.nxi = np.size(self.xi_f) - 1


    def setTrappedPassingBoundaryLayerGrid(self, dxiMax=2, NxiPass=1, NxiTrap=1, boundaryLayerWidth=1e-3,
                                           dxiPassMin=None, NxiInvGammaMax=None, passGrowth=None, refineNegative=False):
        """
        See :py:meth:`DREAM.Settings.MomentumGrid.MomentumGrid.setTrappedPassingBoundaryLayerGrid`.
        """
        if dxiPassMin is not None and NxiInvGammaMax is not None:
            raise DREAMException("XiGrid {}: Only one of 'dxiPassMin' and 'NxiInvGammaMax' may be given.".format(self.name))

        self.setType(TYPE_TRAPPED)

        self.trapped_dxiMax = float(dxiMax)
        self.trapped_NxiPass = int(NxiPass)
        self.trapped_NxiTrap = int(NxiTrap)
        self.trapped_blWidth = float(boundaryLayerWidth)
        self.trapped_dxiPassMin = 0.0 if dxiPassMin is None else float(dxiPassMin)
        self.trapped_NxiInvGammaMax = None if NxiInvGammaMax is None else int(NxiInvGammaMax)
        self.trapped_passGrowth = 1.2 if passGrowth is None else float(passGrowth)
        self.trapped_refineNegative = bool(refineNegative)


    def getTrappedDxiPassMin(self):
        """
        Returns the width of the pitch cell at xi = 1 of the refined
        trapped/passing grid. If 'NxiInvGammaMax' was given, the width is chosen
        so that NxiInvGammaMax cells, growing by the factor passGrowth, sum to
        1/gamma_max, with gamma_max = sqrt(1+pmax^2). For gamma >> 1, 1/gamma
        is approximately 1-xi of the Rosenbluth-Putvinski avalanche source at
        the highest momentum.

        The kernel stops refining when the cells reach the width
        min((1-max(xi0Trapped))/NxiPass, dxiMax), so if 1/gamma_max is
        comparable to this width, fewer than NxiInvGammaMax cells may end up
        in 1 - xi < 1/gamma_max.
        """
        if self.trapped_NxiInvGammaMax is None:
            return self.trapped_dxiPassMin

        pmax = self.parent.pgrid.pmax
        if pmax is None:
            raise DREAMException("XiGrid {}: 'pmax' must be set to use 'NxiInvGammaMax'.".format(self.name))

        # The cells have the widths dxiPassMin*r^i, i = 0, ..., N-1, which sum
        # to the geometric series dxiPassMin*(r^N-1)/(r-1). Setting this equal
        # to 1/gammaMax gives dxiPassMin = (r-1)/(gammaMax*(r^N-1)).
        gammaMax = np.sqrt(1 + pmax**2)
        r = self.trapped_passGrowth
        N = self.trapped_NxiInvGammaMax
        return (r-1)/(gammaMax*(r**N-1))


    def setType(self, ttype):
        """
        Set the type of xi grid generator.
        """
        if ttype in [TYPE_UNIFORM,TYPE_BIUNIFORM,TYPE_UNIFORM_THETA,TYPE_BIUNIFORM_THETA,TYPE_CUSTOM,TYPE_TRAPPED]:
            self.type = ttype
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
        elif self.type == TYPE_TRAPPED:
            self.trapped_dxiMax = float(scal(data['dximax']))
            self.trapped_NxiPass = int(scal(data['nxipass']))
            self.trapped_NxiTrap = int(scal(data['nxitrap']))
            self.trapped_blWidth = float(scal(data['boundarylayerwidth']))
            if 'dxipassmin' in data:
                self.trapped_dxiPassMin = float(scal(data['dxipassmin']))
            if 'passgrowth' in data:
                self.trapped_passGrowth = float(scal(data['passgrowth']))
            if 'refinenegative' in data:
                self.trapped_refineNegative = bool(scal(data['refinenegative']))
            
        self.verifySettings()


    def todict(self, verify=True):
        """
        Returns a Python dictionary containing all settings of
        this XiGrid object.
        """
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
        elif self.type == TYPE_TRAPPED:
            data['dximax'] = self.trapped_dxiMax
            data['nxipass'] = self.trapped_NxiPass
            data['nxitrap'] = self.trapped_NxiTrap
            data['boundarylayerwidth'] = self.trapped_blWidth
            data['dxipassmin'] = self.getTrappedDxiPassMin()
            data['passgrowth'] = self.trapped_passGrowth
            data['refinenegative'] = self.trapped_refineNegative

        return data

    
    def verifySettings(self):
        """
        Verify that all (mandatory) settings are set and consistent.
        """
        if not self.parent.enabled:
            return

        if self.type in [TYPE_UNIFORM,TYPE_BIUNIFORM,TYPE_UNIFORM_THETA,TYPE_BIUNIFORM_THETA,TYPE_CUSTOM]:
            if self.nxi is None or self.nxi <= 0:
                raise DREAMException("XiGrid {}: Invalid value assigned to 'nxi': {}. Must be > 0.".format(self.name, self.nxi))
        elif self.type in [TYPE_TRAPPED]:
            # No further checkes required here
            pass
        else:
            raise DREAMException("XiGrid {}: Unrecognized grid type specified: {}.".format(self.name, self.type))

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
            elif self.trapped_dxiPassMin < 0 or 0 < self.trapped_dxiPassMin < TRAPPED_DXI_PASS_MIN_LOWER:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'dxiPassMin' must be 0 (no refinement) or >= {}.".format(self.name, TRAPPED_DXI_PASS_MIN_LOWER))
            elif self.trapped_NxiInvGammaMax is not None and self.trapped_NxiInvGammaMax < 1:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'NxiInvGammaMax' must be > 0.".format(self.name))
            elif (self.trapped_dxiPassMin > 0 or self.trapped_NxiInvGammaMax is not None) and self.trapped_passGrowth <= 1:
                raise DREAMException("XiGrid {}: The trapped/passing grid parameter 'passGrowth' must be > 1.".format(self.name))
            elif self.trapped_NxiInvGammaMax is not None and self.parent.pgrid.pmax is not None \
                    and self.getTrappedDxiPassMin() < TRAPPED_DXI_PASS_MIN_LOWER:
                raise DREAMException("XiGrid {}: 'NxiInvGammaMax' = {} gives a width {} of the pitch cell at xi = 1, which is smaller than the minimum {}.".format(self.name, self.trapped_NxiInvGammaMax, self.getTrappedDxiPassMin(), TRAPPED_DXI_PASS_MIN_LOWER))


