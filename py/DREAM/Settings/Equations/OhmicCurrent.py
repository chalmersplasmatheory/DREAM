from ... helpers import scal
from .. import CollisionHandler as Collisions
from . EquationException import EquationException
from . UnknownQuantity import UnknownQuantity
from . PrescribedParameter import PrescribedParameter
from . PrescribedInitialParameter import PrescribedInitialParameter

CONDUCTIVITY_MODE_BRAAMS = 1
CONDUCTIVITY_MODE_SAUTER_COLLISIONLESS = 2
CONDUCTIVITY_MODE_SAUTER_COLLISIONAL = 3
# Experimental thermal current response. Both modes use a Braams reference.
CONDUCTIVITY_MODE_RESPONSE = 4
CONDUCTIVITY_MODE_RESPONSE_REDL = 5

BULK_LNLAMBDA_INHERIT = 0

CORRECTED_CONDUCTIVITY_DISABLED = 1
CORRECTED_CONDUCTIVITY_ENABLED  = 2
CORRECTED_CONDUCTIVITY_RESPONSE = 3

PROFILE_TYPE_J_PARALLEL = 1
PROFILE_TYPE_J_DOT_GRADPHI = 2
PROFILE_TYPE_JTOR_OVER_R = 3

# 'CORSICA' is a synonym for 'JTOR_OVER_R'
PROFILE_TYPE_CORSICA = PROFILE_TYPE_JTOR_OVER_R


class OhmicCurrent(PrescribedParameter,PrescribedInitialParameter,UnknownQuantity):
    
    def __init__(self, settings, condMode=CONDUCTIVITY_MODE_SAUTER_COLLISIONLESS, corrCond=CORRECTED_CONDUCTIVITY_ENABLED):
        """
        Constructor.
        """
        super().__init__(settings=settings)

        self.condMode     = condMode
        self.bulkLnLambda = BULK_LNLAMBDA_INHERIT
        self.corrCond     = corrCond

        self.jpres        = None
        self.jpres_radius = None
        self.jpres_times  = None
        self.jpres_type   = PROFILE_TYPE_J_PARALLEL
        self.jpres_Ip0    = None

        self.jpres0        = None
        self.jpres0_radius = None
        self.jpres0_type   = PROFILE_TYPE_J_PARALLEL
        self.jpres0_Ip0    = None


    def setCorrectedConductivity(self, mode):
        r"""
        Specifies whether to use a conductivity correction, which is added
        to the cold current carried by the distribution function.
        CORRECTED_CONDUCTIVITY_RESPONSE selects the experimental test-particle
        subtraction with a RESPONSE target, FULL collisions and a resolved
        p/xi hot grid. The global logarithm is used for the subtraction.
        
        :param int mode:    Type of conductivity correction to use
        """
        if type(mode) == bool:
            self.corrCond = CORRECTED_CONDUCTIVITY_ENABLED if mode else CORRECTED_CONDUCTIVITY_DISABLED
        else:
            self.corrCond = int(mode) 


    def setConductivityMode(self, mode):
        r"""
        Specifies the formula to use for the conductivity in the ohmic current.
        The experimental RESPONSE and RESPONSE_REDL modes adjust the classical
        conductivity for the selected collision rates. RESPONSE_REDL also applies
        the usual finite-collisionality correction. Both assume a local
        Maxwell-Jüttner bulk with 0 < T/(m_e c^2) <= 0.1 (about 51.1 keV),
        including with a SUPERTHERMAL tail. A numerical
        FULL hot grid requires CORRECTED_CONDUCTIVITY_RESPONSE.

        The Sauter models are based on O Sauter, C Angioni, YR Lin-Liu, PoP (1999).
        The underlying base 'Spitzer' (slab) conductivity used is the relativistic
        BJ Braams, CFF Karney PoF (1989) formula, where we interpolate in the 
        tabulated values from the paper.

        Possible modes are:

        +----------------------------------------+------------------------------------------------------------------------------------------+
        | Name                                   | Description                                                                              |
        +========================================+==========================================================================================+
        | CONDUCTIVITY_MODE_BRAAMS               | Uses the base Braams & Karney formula                                                    |
        +----------------------------------------+------------------------------------------------------------------------------------------+
        | CONDUCTIVITY_MODE_SAUTER_COLLISIONLESS | Using the Sauter neoclassical correction in the collisionless limit (banana regime).     |
        +----------------------------------------+------------------------------------------------------------------------------------------+
        | CONDUCTIVITY_MODE_SAUTER_COLLISIONAL   | Uses the full Sauter model with collisional neoclassical corrections                     |
        +----------------------------------------+------------------------------------------------------------------------------------------+
        | CONDUCTIVITY_MODE_RESPONSE             | Experimental relativistic thermal response with a Braams reference.                      |
        +----------------------------------------+------------------------------------------------------------------------------------------+
        | CONDUCTIVITY_MODE_RESPONSE_REDL        | Experimental thermal response with finite-collisionality Redl correction.                |
        +----------------------------------------+------------------------------------------------------------------------------------------+

        :param int mode:    Type of model to use for the plasma conductivity
        """
        self.condMode = int(mode)


    def setBulkCoulombLog(self, mode=BULK_LNLAMBDA_INHERIT):
        """
        Select the bulk Coulomb logarithm for a RESPONSE mode only.
        Accepts LNLAMBDA_THERMAL, LNLAMBDA_CONSTANT or LNLAMBDA_ENERGY_DEPENDENT
        from DREAM.Settings.CollisionHandler. With no argument, inherit the
        collision setting. This does not change any kinetic or runaway rates.
        """
        value = scal(mode)
        if value not in (BULK_LNLAMBDA_INHERIT, Collisions.LNLAMBDA_THERMAL,
                         Collisions.LNLAMBDA_CONSTANT, Collisions.LNLAMBDA_ENERGY_DEPENDENT):
            raise EquationException("j_ohm: Invalid bulk Coulomb logarithm mode.")
        self.bulkLnLambda = int(value)


    def setCurrentProfile(self, j, radius=0, times=0, Ip0=None, profile_type=PROFILE_TYPE_J_PARALLEL):
        """
        Prescribes a current profile evolution in time and space.

        :param j:      Scalar, vector or matrix giving the current density throughout the simulation.
        :param radius: If ``j`` is a function of radius, contains the radial grid on which it is defined.
        :param times:  If ``j`` is a function of time, contains the time grid on which it is defined.
        """
        _j, _rad, _tim = self._setPrescribedData(j, radius, times)
        self.jpres  = _j
        self.jpres_radius = _rad
        self.jpres_times  = _tim
        self.jpres_type = profile_type
        self.jpres_Ip0 = Ip0

        self.jpres0 = None

        self.verifySettingsPrescribedData()


    def setInitialProfile(self, j, radius=0, Ip0=None, profile_type=PROFILE_TYPE_J_PARALLEL):
        """
        Prescribes the desired initial current profile j_tot=j_tot(r), for
        when the electric field evolves self-consistently in time.
        """
        _data, _rad = self._setInitialData(data=j, radius=radius)

        self.jpres0 = _data
        self.jpres0_radius = _rad
        self.jpres0_Ip0 = Ip0
        self.jpres0_type = profile_type
        
        self.jpres = None

        self.verifySettingsPrescribedInitialData()


    def fromdict(self, data):
        """
        Set all options from a dictionary.
        """
        self.setBulkCoulombLog(data.get('bulkLnLambda', BULK_LNLAMBDA_INHERIT))
        if 'conductivityMode' in data:
            self.condMode = int(scal(data['conductivityMode']))
        if 'correctedConductivity' in data:
            self.corrCond = int(scal(data['correctedConductivity']))

        if 'data' in data:
            self.jpres = data['data']['x']
            self.jpres_radius = data['data']['r']
            self.jpres_times = data['data']['t']

            if 'j_type' in data:
                self.jpres_type = int(scal(data['j_type']))

            if 'Ip0' in data:
                self.jpres_Ip0 = data['Ip0']
        if 'init' in data:
            self.jpres0 = data['init']['x']
            self.jpres0_radius = data['init']['r']

            if 'j_type' in data:
                self.jpres0_type = int(scal(data['j_type']))

            if 'Ip0' in data:
                self.jpres0_Ip0 = data['Ip0']


    def todict(self):
        """
        Returns a Python dictionary containing all settings of
        this PoloidalFlux object.
        """
        data = {
            'conductivityMode': self.condMode,
            'correctedConductivity': self.corrCond
        }

        if self.bulkLnLambda != BULK_LNLAMBDA_INHERIT:
            data['bulkLnLambda'] = self.bulkLnLambda

        if self.jpres is not None:
            data['data'] = {
                'x': self.jpres,
                'r': self.jpres_radius,
                't': self.jpres_times
            }

            data['j_type'] = self.jpres_type
            
            if self.jpres_Ip0 is not None:
                data['Ip0'] = self.jpres_Ip0
        elif self.jpres0 is not None:
            data['init'] = {
                'x': self.jpres0,
                'r': self.jpres0_radius
            }
            data['j_type'] = self.jpres0_type

            if self.jpres0_Ip0 is not None:
                data['Ip0'] = self.jpres0_Ip0

        return data


    def verifySettings(self):
        """
        Verify that the settings of this unknown are correctly set.
        """
        if self.corrCond == CORRECTED_CONDUCTIVITY_RESPONSE and self.condMode not in (
                CONDUCTIVITY_MODE_RESPONSE, CONDUCTIVITY_MODE_RESPONSE_REDL):
            raise EquationException("j_ohm: A response correction requires a RESPONSE target.")
        if self.bulkLnLambda != BULK_LNLAMBDA_INHERIT and self.condMode not in (
                CONDUCTIVITY_MODE_RESPONSE, CONDUCTIVITY_MODE_RESPONSE_REDL):
            raise EquationException("j_ohm: A bulk Coulomb log requires a RESPONSE mode.")
        if self.jpres is not None:
            self.verifySettingsPrescribedData()
        elif self.jpres0 is not None:
            self.verifySettingsPrescribedInitialData()


    def verifySettingsPrescribedData(self):
        self._verifySettingsPrescribedData('j_ohm', self.jpres, self.jpres_radius, self.jpres_times)


    def verifySettingsPrescribedInitialData(self):
        self._verifySettingsPrescribedInitialData('j_ohm', self.jpres0, self.jpres0_radius)


