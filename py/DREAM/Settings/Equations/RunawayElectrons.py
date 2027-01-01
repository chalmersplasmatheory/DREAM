# Settings for the runaway electron density
import warnings

from numbers import Real

import numpy as np
from scipy.integrate import quad
from . EquationException import EquationException
from . UnknownQuantity import UnknownQuantity
from . PrescribedInitialParameter import PrescribedInitialParameter
from .. import AdvectionInterpolation
from .. TransportSettings import TransportSettings
from ... helpers import scal
from . DistributionFunction import DISTRIBUTION_MODE_NUMERICAL, DISTRIBUTION_MODE_PRESCRIBED



DREICER_RATE_DISABLED = 1
DREICER_RATE_CONNOR_HASTIE_NOCORR= 2
DREICER_RATE_CONNOR_HASTIE = 3
DREICER_RATE_NEURAL_NETWORK = 4

COLLQTY_ECEFF_MODE_EC_TOT = 1
COLLQTY_ECEFF_MODE_CYLINDRICAL = 2
COLLQTY_ECEFF_MODE_SIMPLE = 3
COLLQTY_ECEFF_MODE_FULL = 4

AVALANCHE_MODE_NEGLECT = 1
AVALANCHE_MODE_FLUID = 2
AVALANCHE_MODE_FLUID_HESSLOW = 3
AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI = 4
AVALANCHE_MODE_BOLTZMANN = 5

BOLTZMANN_MODEL_FULL_MOLLER = 1
BOLTZMANN_MODEL_CHIU_HARVEY = 2
BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI = 3
BOLTZMANN_SCATTERING_RESOLUTION = 40

COMPTON_MODE_NEGLECT = 1
COMPTON_MODE_FLUID   = 2
COMPTON_MODE_KINETIC = 3 
COMPTON_RATE_ITER_DMS = -1
COMPTON_RATE_ITER_DMS_KINETIC = -2
COMPTON_MACHINE_ITER = 1
ITER_PHOTON_FLUX_DENSITY = 1e18
C1_COMPTON = 1.2
C2_COMPTON = 0.8
C3_COMPTON = 0.

TRITIUM_MODE_NEGLECT = 1
TRITIUM_MODE_FLUID = 2
TRITIUM_MODE_KINETIC = 3

# Interpolation methods for advection term in transport equation
AD_INTERP_CENTRED  = AdvectionInterpolation.AD_INTERP_CENTRED
AD_INTERP_UPWIND   = AdvectionInterpolation.AD_INTERP_UPWIND
AD_INTERP_UPWIND_2ND_ORDER = AdvectionInterpolation.AD_INTERP_UPWIND_2ND_ORDER
AD_INTERP_DOWNWIND = AdvectionInterpolation.AD_INTERP_DOWNWIND
AD_INTERP_QUICK    = AdvectionInterpolation.AD_INTERP_QUICK 
AD_INTERP_SMART    = AdvectionInterpolation.AD_INTERP_SMART 
AD_INTERP_MUSCL    = AdvectionInterpolation.AD_INTERP_MUSCL 
AD_INTERP_OSPRE    = AdvectionInterpolation.AD_INTERP_OSPRE 
AD_INTERP_TCDF     = AdvectionInterpolation.AD_INTERP_TCDF  

AD_INTERP_JACOBIAN_LINEAR = AdvectionInterpolation.AD_INTERP_JACOBIAN_LINEAR
AD_INTERP_JACOBIAN_FULL   = AdvectionInterpolation.AD_INTERP_JACOBIAN_FULL  
AD_INTERP_JACOBIAN_UPWIND = AdvectionInterpolation.AD_INTERP_JACOBIAN_UPWIND


HOTTAIL_MODE_DISABLED = 1
HOTTAIL_MODE_ANALYTIC = 2 # not yet implemented
HOTTAIL_MODE_ANALYTIC_ALT_PC = 3

# Edge scrape-off term
LCFS_LOSS_MODE_DISABLED = 1
LCFS_LOSS_MODE_FLUID = 2
LCFS_LOSS_MODE_KINETIC = 3

_DEPRECATED_AVALANCHE_MODES = {
    "AVALANCHE_MODE_KINETIC": "AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI",
    "AVALANCHE_MODE_BOLTZMANN_KNOCK_ON": "AVALANCHE_MODE_BOLTZMANN",
}

def __getattr__(name):
    replacement = _DEPRECATED_AVALANCHE_MODES.get(name)
    if replacement is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

    warnings.warn(
        f"{name} is deprecated. Use {replacement} instead.",
        FutureWarning,
        stacklevel=2,
    )
    return globals()[replacement]


def GammafluxProfil(E, C1, C2, C3):
    mc2 = 0.51099895000e6
    z = (np.log(mc2 * E / 1e6) + C1) / C2 + C3 * (mc2 * E / 1e6)**2
    Gamma = np.exp(-np.exp(-z) - z + 1)
    return Gamma 

class RunawayElectrons(UnknownQuantity,PrescribedInitialParameter):

  
    def __init__(self, settings, density=0, radius=0, avalanche=AVALANCHE_MODE_NEGLECT, dreicer=DREICER_RATE_DISABLED, compton=COMPTON_MODE_NEGLECT, Eceff=COLLQTY_ECEFF_MODE_FULL, pCutAvalanche=0, comptonPhotonFlux=0, C1_Compton=C1_COMPTON, C2_compton=C2_COMPTON, C3_Compton=C3_COMPTON, tritium=TRITIUM_MODE_NEGLECT, hottail=HOTTAIL_MODE_DISABLED, lcfs_loss=LCFS_LOSS_MODE_DISABLED):
        """
        Constructor.
        """
        super().__init__(settings=settings)

        self.avalanche = avalanche
        self.dreicer   = dreicer
        self.Eceff     = Eceff
        self.pCutAvalanche = pCutAvalanche
        self.setBoltzmannQuadrature()
        self.setBoltzmannModel(BOLTZMANN_MODEL_FULL_MOLLER)
        self.avalanche_primary_threshold = None
        self.tritium   = tritium
        self.hottail   = hottail
        self.negative_re = False
        self.extrapolateDreicer = True
        
        self.setCompton(compton=compton, photonFlux=comptonPhotonFlux, C1=C1_Compton, C2=C2_compton, C3=C3_Compton)
        self.advectionInterpolation = AdvectionInterpolation.AdvectionInterpolation(kinetic=False)
        self.transport = TransportSettings(kinetic=False)

        self.density = None
        self.radius  = None
        self.setInitialProfile(density=density, radius=radius)
        
        
        # Loss term
        self.lcfs_loss = lcfs_loss
        self.lcfs_t_loss = np.array([0])
        self.lcfs_t_loss_r = np.array([0])
        self.lcfs_user_input_psi = False
        self.lcfs_psi_edge_t0 = np.array([0])


    def setInitialProfile(self, density, radius=0):
        _data, _rad = self._setInitialData(data=density, radius=radius)

        self.density = _data
        self.radius  = _rad
        self.verifySettingsPrescribedInitialData()


    # Loss term    
    def setLCFSLoss(self, lcfs_loss):
        """
        Specifies which model to use for calculating the
        LCFS loss term.
        """
        if lcfs_loss is False:
            self.lcfs_loss = LCFS_LOSS_MODE_DISABLED
        else:
            self.lcfs_loss = int(lcfs_loss)
    
    
    # Loss term
    def setLCFSLossTime(self, t_loss, radius=0):
        """
        Sets the timescale constant t_loss for the
        LCFS loss term. 
        """
        _data, _rad = self._setInitialData(data=t_loss, radius=radius)

        self.lcfs_t_loss = _data
        self.lcfs_t_loss_r  = _rad
        self.verifySettingsPrescribedInitialData()
        
        
    def setLCFSLossPsiEdget0(self, psi_edge_t0, user_input_active=True):
        """
        Sets the value of psi_p at the plasma edge at
        t = 0, used to determine the LCFS radial point.
        Use in restarts to keep the value from the first
        simulation. user_input_active should be 1 (default)
        or set to 0 to manually switch off the user input.
        """
        self.lcfs_user_input_psi = bool(user_input_active)
        self.lcfs_psi_edge_t0 = psi_edge_t0

    def setPsiEdgeFromOutput(self, do = None):
        """Helper function to find the location of the 
        LCFS through the extrapolation 
        of the poloidal magnetic flux until the LCFS
       
        :param do: DREAM output file 
        """
        psi_high_t0 = do.eqsys.psi_p.data[0,-1]
        psi_low_t0 = do.eqsys.psi_p.data[0,-2]
        r_high_psi = do.other.fluid.grid.r.data[-1]
        r_low_psi = do.other.fluid.grid.r.data[-2]
        r_edge_psi = do.other.fluid.grid.r_f.data[-1]
        slope_psi = (psi_high_t0 - psi_low_t0) / (r_high_psi - r_low_psi)
        psi_edge_t0 = psi_high_t0 + slope_psi * (r_edge_psi - r_high_psi)

        return psi_edge_t0


    @staticmethod
    def _quadratureInteger(name, value, minimum):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise EquationException(f"n_re: Boltzmann {name} must be an integer >= {minimum}.")
        if name == "nxi" and value == 1:
            raise EquationException("n_re: Boltzmann nxi must be zero or at least two.")
        return int(value)


    def setBoltzmannQuadrature(
        self, poloidal=8, pitch=8, nxi=0, cdf_nodes=257, *,
        scattering_resolution=BOLTZMANN_SCATTERING_RESOLUTION, linear_pitch=False
    ):
        """
        Set the quadrature for the momentum-cell integrated Boltzmann gain.

        :param int scattering_resolution: Inverse maximum scattering angle
            step in radians. Start at 40 and double it at fixed kinetic
            grids. Full accounts for the width of the polar cells when
            selecting the table. The choice is fixed during refinement.
            CH and RP always split at every pole contact. Their integrals
            in a constant field are exact for any resolution.
        :param bool linear_pitch: Experimental conservative piecewise-linear
            primary pitch reconstruction for full Møller. Can give signed
            sources for under-resolved distributions. CH and RP ignore it.
        :param int poloidal: Full Møller Gauss order in field probability.
        :param int pitch: Full Møller Gauss order in local incident pitch.
        :param int cdf_nodes: Number of samples in the magnetic field CDF.
        :param int nxi: Compatibility with earlier settings. A positive
            value selects the old quadratic contact budget.
        """
        values = {name: self._quadratureInteger(name, value, minimum)
                  for name, value, minimum in (("poloidal", poloidal, 1),
                                               ("pitch", pitch, 1), ("cdf_nodes", cdf_nodes, 2))}
        resolution = self._quadratureInteger("scattering_resolution", scattering_resolution, 1)
        nxi = self._quadratureInteger("nxi", nxi, 0)
        if nxi:
            if resolution != BOLTZMANN_SCATTERING_RESOLUTION:
                raise EquationException("n_re: remove legacy nxi to set scattering_resolution.")
            values["nxi"] = nxi
        else:
            values["scattering_resolution"] = resolution
        if not isinstance(linear_pitch, (bool, np.bool_)):
            raise EquationException("n_re: linear_pitch must be a boolean.")
        if linear_pitch:
            values["linear_pitch"] = True
        self.boltzmann = values


    def setBoltzmannModel(self, model):
        """Select the resolved-primary gain: full Møller, CH or RP.

        Every model uses the same positive-pole, infinite-energy gain for
        off-grid primaries. This closure does not describe their slowing down.
        """
        if (isinstance(model, (bool, np.bool_)) or not isinstance(model, (int, np.integer))
            or model not in (BOLTZMANN_MODEL_FULL_MOLLER, BOLTZMANN_MODEL_CHIU_HARVEY,
                             BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI)):
            raise EquationException(
                "n_re: Boltzmann model must be BOLTZMANN_MODEL_FULL_MOLLER, "
                "BOLTZMANN_MODEL_CHIU_HARVEY or BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI."
            )
        self.boltzmann_model = int(model)


    def setAvalanchePrimaryThreshold(self, p_re):
        """Set the minimum resolved primary momentum in units of m_e*c for Boltzmann RP."""
        if (isinstance(p_re, (bool, np.bool_)) or not isinstance(p_re, Real)
            or not np.isfinite(p_re) or p_re <= 0):
            raise EquationException("n_re: Avalanche primary threshold must be finite and positive.")
        self.avalanche_primary_threshold = float(p_re)


    def setAvalanche(self, avalanche, pCutAvalanche=0):
        """
        Enables/disables avalanche generation.
        """
        if avalanche is False:
            self.avalanche = AVALANCHE_MODE_NEGLECT
        else:
            self.avalanche = int(avalanche)
            self.pCutAvalanche = pCutAvalanche


    def setDreicer(self, dreicer):
        """
        Specifies which model to use for calculating the
        Dreicer runaway rate.
        """
        if dreicer is False:
            self.dreicer = DREICER_RATE_DISABLED
        else:
            self.dreicer = int(dreicer)


    def setCompton(self, compton, photonFlux = None, photonFlux_t = np.array([0]), machine = None, C1 = None, C2 = None, C3 = None):
        """
        Specifies which model to use for calculating the
        compton runaway rate.
        """
        if compton is False or compton == COMPTON_MODE_NEGLECT:
            self.compton = COMPTON_MODE_NEGLECT
        else:
            if compton == COMPTON_RATE_ITER_DMS:
                # set fluid compton source and standard ITER flux of 1e18
                compton = COMPTON_MODE_FLUID
                if photonFlux is None:
                    photonFlux = np.array([ITER_PHOTON_FLUX_DENSITY])
                    photonFlux_t = np.array([0])

            if compton == COMPTON_RATE_ITER_DMS_KINETIC:
                # set fluid compton source and standard ITER flux of 1e18
                compton = COMPTON_MODE_KINETIC
                if photonFlux is None:
                    photonFlux = np.array([ITER_PHOTON_FLUX_DENSITY])
                    photonFlux_t = np.array([0])

            if photonFlux is None:
                raise EquationException("n_re: Compton photon flux must be set.")
            elif type(photonFlux) == int or type(photonFlux) == float or type(photonFlux) == np.float64:
                photonFlux = np.array([float(photonFlux)])
            
            if machine == COMPTON_MACHINE_ITER:
                C1 = 1.2
                C2 = 0.8
                C3 = 0.
            else:
                if C1 is None:
                    C1 = C1_COMPTON
                if C2 is None:
                    C2 = C2_COMPTON
                if C3 is None:
                    C3 = C3_COMPTON


            self.compton = int(compton)
            self.comptonPhotonFlux = photonFlux
            self.comptonPhotonFlux_t = photonFlux_t
            self.C1_Compton = C1
            self.C2_Compton = C2
            self.C3_Compton = C3
            self.integratedComptonSpectrum = quad(GammafluxProfil, 0, np.inf, args=(C1, C2, C3))[0]

    def setEceff(self, Eceff):
        """
        Specifies which model to use for calculating the
        effective critical field (used in the avalanche formula).
        """
        self.Eceff = int(Eceff)


    def setTritium(self, tritium):
        """
        Specifices whether or not to include runaway generation
        through tritium decay as a source term.
        """
        if tritium is True:
            self.tritium = TRITIUM_MODE_FLUID
        elif tritium is False:
            self.tritium = TRITIUM_MODE_NEGLECT
        else:
            self.tritium = int(tritium)


    def setHottail(self, hottail):
        """
        Specify which model to use for hottail runaway generation
        """
        if hottail is False or hottail == HOTTAIL_MODE_DISABLED:
            self.hottail = HOTTAIL_MODE_DISABLED
            self.settings.eqsys.f_hot.enableAnalyticalDistribution(False)
        else:
            self.hottail = int(hottail)
            self.settings.eqsys.f_hot.enableAnalyticalDistribution()


    def setNegativeRunaways(self, negative_re=True):
        """
        Introduce a density of runaway electrons with negative pitch,
        allowing the kinetic avalanche source term to properly account for
        large-angle collisions with runaways moving in different directions.
        """
        self.negative_re = negative_re
        

    def setExtrapolateDreicer(self, extrapolateDreicer=False):
        """
        Extrapolates the result from the neural network for small electric fields
        such that the Dreicer generation rate is continuous and has continuous derivative.
        """
        self.extrapolateDreicer = extrapolateDreicer


    def setAdvectionInterpolationMethod(self, ad_int=AD_INTERP_CENTRED,
        ad_jac=AD_INTERP_JACOBIAN_FULL, fluxlimiterdamping=1.0):
        """
        Sets the interpolation method that is used in the advection terms of
        the transport equation.
        
        :param int ad_int:               Interpolation method to use for the radial coordinate.
        :param int ad_jac:               Jacobian interpolation mode to use for the radial coordinate.
        :param float fluxlimiterdamping: Damping parameter used to under-relax the interpolation coefficients during non-linear iterations (should be between 0 and 1).
        """
        self.advectionInterpolation.setMethod(ad_int=ad_int, ad_jac=ad_jac, fluxlimiterdamping=fluxlimiterdamping)
    

    def setAdaptiveMHDLikeTransport(
        self, dBB0, grad_j_tot_max=None,
        grad_j_tot_max_norm=None, suppression_level=0.9,
        localized=False
    ):
        """
        Enable adaptive MHD-like transport on ``n_re``, ``psi_p`` and ``T_cold``
        simultaneously.
        """
        kwargs = {}
        if grad_j_tot_max:
            kwargs['grad_j_tot_max'] = grad_j_tot_max
        elif grad_j_tot_max_norm:
            kwargs['grad_j_tot_max_norm'] = grad_j_tot_max_norm
        else:
            raise EquationException("One of 'grad_j_tot_max' and 'grad_j_tot_max_norm' must be specified.")

        self.transport.setMHDLikeRechesterRosenbluth(
            dBB0=dBB0, localized=localized, suppression_level=suppression_level, **kwargs
        )
        self.settings.eqsys.T_cold.transport.setMHDLikeRechesterRosenbluth(
            dBB0=dBB0, localized=localized, suppression_level=suppression_level, **kwargs
        )
        self.settings.eqsys.psi_p.setHyperresistivityAdaptive(
            dBB0=dBB0, localized=localized, suppression_level=suppression_level, **kwargs
        )


    def fromdict(self, data):
        """
        Set all options from a dictionary.
        """
        self.avalanche = int(scal(data['avalanche']))
        # Older settings files have no quadrature group. Restore defaults even
        # when loading into an object previously configured at another order.
        boltzmann = data.get('boltzmann', {})
        keys = ("poloidal", "pitch", "cdf_nodes", "scattering_resolution", "nxi")
        linear = scal(boltzmann.get('linear_pitch', False))
        if linear not in (0, 1):
            raise EquationException("n_re: invalid stored linear_pitch flag.")
        self.setBoltzmannQuadrature(
            linear_pitch=bool(linear), **{k: scal(boltzmann[k]) for k in keys if k in boltzmann}
        )
        self.setBoltzmannModel(scal(boltzmann.get('model', BOLTZMANN_MODEL_FULL_MOLLER)))
        if 'p_re' in boltzmann:
            self.setAvalanchePrimaryThreshold(scal(boltzmann['p_re']))
        else:
            self.avalanche_primary_threshold = None

        if 'pCutAvalanche' in data:
            self.pCutAvalanche = data['pCutAvalanche']

        self.dreicer   = int(scal(data['dreicer']))
        self.Eceff     = int(scal(data['Eceff']))
        self.compton   = int(scal(data['compton']['mode']))
        self.density   = data['init']['x']
        self.radius    = data['init']['r']
        # Loss term
        if 'lcfs_loss' in data:
            self.lcfs_loss     = int(scal(data['lcfs_loss']))

            if self.lcfs_loss != LCFS_LOSS_MODE_DISABLED:
                self.lcfs_user_input_psi     = bool(scal(data['lcfs_user_input_psi']))
                self.lcfs_psi_edge_t0        = data['lcfs_psi_edge_t0']
                self.lcfs_t_loss   = data['lcfs_t_loss']['x']
                self.lcfs_t_loss_r = data['lcfs_t_loss']['r']

        if 'flux' in data['compton']:
            if type(data['compton']['flux']) == dict:
                self.comptonPhotonFlux  = data['compton']['flux']['x']
                self.comptonPhotonFlux_t = data['compton']['flux']['t']
            else:
                self.comptonPhotonFlux  = data['compton']['flux']
                self.comptonPhotonFlux_t = np.array([0.0])

        if 'C1' in data['compton']:
            self.C1_Compton = float(scal(data['compton']['C1']))
            self.C2_Compton = float(scal(data['compton']['C2']))
            self.C3_Compton = float(scal(data['compton']['C3']))
            self.integratedComptonSpectrum = quad(GammafluxProfil, 0, np.inf, args=(self.C1_Compton, self.C2_Compton, self.C3_Compton))[0]

        if 'adv_interp' in data:
            self.advectionInterpolation.fromdict(data['adv_interp'])

        if 'hottail' in data:
            self.hottail = int(scal(data['hottail']))

        if 'tritium' in data:
            self.tritium = int(scal(data['tritium']))

        if 'negative_re' in data:
            self.negative_re = bool(scal(data['negative_re']))
        
        if 'extrapolateDreicer' in data:
            self.ExtrapolateDreicer = bool(scal(data['extrapolateDreicer']))

        if 'transport' in data:
            self.transport.fromdict(data['transport'])
            


    def todict(self):
        """
        Returns a Python dictionary containing all settings of
        this RunawayElectrons object.
        """
        data = {
            'avalanche': self.avalanche,
            'dreicer': self.dreicer,
            'Eceff': self.Eceff,
            'pCutAvalanche': self.pCutAvalanche,
            'boltzmann': dict(self.boltzmann, model=self.boltzmann_model),
            'transport': self.transport.todict(),
            'tritium': self.tritium,
            'hottail': self.hottail,
            'negative_re': self.negative_re,
            'lcfs_loss': self.lcfs_loss, # Loss term
            'lcfs_user_input_psi': self.lcfs_user_input_psi,
            'lcfs_psi_edge_t0': self.lcfs_psi_edge_t0,
            'extrapolateDreicer': self.extrapolateDreicer
        }
        if self.avalanche_primary_threshold is not None:
            data['boltzmann']['p_re'] = self.avalanche_primary_threshold
        if self.compton != COMPTON_MODE_NEGLECT:
            data['compton'] = {
                'mode': self.compton, 
                'C1': self.C1_Compton,
                'C2': self.C2_Compton,
                'C3': self.C3_Compton,
                'gammaInt': self.integratedComptonSpectrum
            }
            data['compton']['flux'] = {
                'x': self.comptonPhotonFlux,
                't': self.comptonPhotonFlux_t
            }
        else:
            data['compton'] = {
                'mode': self.compton
            }
        data['init'] = {
            'x': self.density,
            'r': self.radius
        }
        # Loss term
        data['lcfs_t_loss'] = {
            'x': self.lcfs_t_loss,
            'r': self.lcfs_t_loss_r
        }

        # Flux limiter settings
        data['adv_interp'] = self.advectionInterpolation.todict()

        return data


    def verifySettings(self):
        """
        Verify that the settings of this unknown are correctly set.
        """
        self.setBoltzmannModel(self.boltzmann_model)
        self.setBoltzmannQuadrature(**self.boltzmann)
        if self.avalanche_primary_threshold is not None:
            self.setAvalanchePrimaryThreshold(self.avalanche_primary_threshold)
        if self.boltzmann_model == BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI and self.avalanche_primary_threshold is None:
            raise EquationException(
                "n_re: Boltzmann RP requires setAvalanchePrimaryThreshold(p_re)."
            )

        if type(self.avalanche) != int:
            raise EquationException("n_re: Invalid value assigned to 'avalanche'. Expected integer.")
        if type(self.dreicer) != int:
            raise EquationException("n_re: Invalid value assigned to 'dreicer'. Expected integer.")
        if type(self.compton) != int:
            raise EquationException("n_re: Invalid value assigned to 'compton'. Expected integer.")
        if type(self.hottail) != int:
            raise EquationException("n_re: Invalid value assigned to 'hottail'. Expected integer.")
        if type(self.Eceff) != int:
            raise EquationException("n_re: Invalid value assigned to 'Eceff'. Expected integer.")
        if self.avalanche in (AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI, AVALANCHE_MODE_BOLTZMANN) and self.pCutAvalanche == 0:
            raise EquationException("n_re: Invalid value assigned to 'pCutAvalanche'. Must be set explicitly when using ROSENBLUTH_PUTVINSKI avalanche.")
        if type(self.tritium) != int:
            raise EquationException("n_re: Invalid value assigned to 'tritium'. Expected integer.")
        if self.hottail != HOTTAIL_MODE_DISABLED and self.settings.eqsys.f_hot.mode == DISTRIBUTION_MODE_NUMERICAL:
            raise EquationException("n_re: Invalid setting combination: when hottail is enabled, the 'mode' of f_hot cannot be NUMERICAL. Enable ANALYTICAL f_hot distribution or disable hottail.")
        if type(self.negative_re) != bool:
            raise EquationException("n_re: Invalid value assigned to 'negative_re'. Expected bool.")
        if type(self.extrapolateDreicer) != bool:
            raise EquationException("n_re: Invalid value assigned to 'extrapolateDreicer'. Expected bool.")

        if self.compton != COMPTON_MODE_NEGLECT:
            if type(self.comptonPhotonFlux) != np.ndarray:
                raise EquationException("Invalid type for 'comptonPhotonFlux'. Expected numpy array.")
            elif type(self.comptonPhotonFlux_t) != np.ndarray:
                raise EquationException("Invalid type for 'comptonPhotonFlux_t'. Expected number array.")
            elif self.comptonPhotonFlux.shape != self.comptonPhotonFlux_t.shape:
                raise EquationException("The shapes of 'comptonPhotonFlux' and 'photonFlux_t' do not match.")
            if type(self.integratedComptonSpectrum) != float:
                raise EquationException("Invalid type for 'integratedComptonSpectrum'. Expected float.")
            if type(self.C1_Compton) != float:
                raise EquationException("Invalid type for 'C1_Compton'. Expected float.")
            if type(self.C2_Compton) != float:
                raise EquationException("Invalid type for 'C2_Compton'. Expected float.")
            if type(self.C3_Compton) != float:
                raise EquationException("Invalid type for 'C3_Compton'. Expected float.")

        self.advectionInterpolation.verifySettings()
        self.transport.verifySettings()
        self.verifySettingsTransport()


    def verifySettingsTransport(self):
        """
        Verify that 'n_re' has no transport of its own when 'f_re' is
        solved kinetically (same conditions as in the kernel). The
        runaways must then be transported through 'f_re', whose transport
        is added to 'n_re' automatically.
        """
        if self.settings.runawaygrid.enabled and self.settings.eqsys.f_re.mode != DISTRIBUTION_MODE_PRESCRIBED \
           and self.transport.hasTransport():
            raise EquationException(
                "n_re: Transport is set for 'n_re' while 'f_re' is solved "
                "kinetically. Set the transport for 'f_re' instead; the "
                "corresponding transport of 'n_re' is then added automatically."
            )


    def verifySettingsPrescribedInitialData(self):
        self._verifySettingsPrescribedInitialData('n_re', data=self.density, radius=self.radius)


