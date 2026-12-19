# Handler for "other" quantities, such as collision frequencies,
# bounce averages etc.

import math
from .. helpers import scal
from .. DREAMException import DREAMException


class OtherQuantities:

    # Here, we keep a list of the possible settings found in DREAM.
    # This allows to check the input the user gives, and emit warnings
    # if the user specifies an unrecognized quantity.
    QUANTITIES = [
        'all',
        'hottail/runawayProbability', 'hottail/runawayTimeMoment', 'hottail/avalancheValue',
        'fluid',
        'fluid/conductivity',
        'fluid/Eceff',
        'fluid/GammaAva',
        'fluid/gammaCompton', 'fluid/gammaDreicer', 'fluid/gammaTritium', 'fluid/gammaHottail',
        'fluid/Lambda_hypres',
        'fluid/lnLambdaC', 'fluid/lnLambdaT',
        'fluid/nusnuDatPstar',
        'fluid/pCrit', 'fluid/pCritHottail',
        'fluid/pStar',
        'fluid/qR0',
        'fluid/radiation',
        'fluid/runawayRate', 'fluid/n_ava_primary', 'fluid/n_ava_external',
        'fluid/n_ava_external_raw', 'fluid/gammaAvaAboveGrid',
        'fluid/Tcold_ohmic',
        'fluid/Tcold_fhot_coll',
        'fluid/Tcold_fre_coll',
        'fluid/Tcold_transport',
        'fluid/Tcold_radiation',
        'fluid/Tcold_binding_energy',
#        'fluid/Tcold_radiationFromNuS',
        'fluid/Tcold_ion_coll',
        'fluid/Ti_NBI',
        'fluid/Ti_Qij',
        'fluid/Ti_Qie',
        'fluid/tIoniz',
        'fluid/W_hot',
        'fluid/W_re',
        'fluid/j_bs_n_cold',
        'fluid/j_bs_T_cold',
        'fluid/j_bs_N_i',
        'fluid/j_bs_W_i',
        'bootstrap',
        'fluid/reioniz_rate', 'fluid/reioniz_vsigma',
        'fluid/Zeff',
        'energy',
        'hottail/Ar', 'hottail/Ap1', 'hottail/Ap2',
        'hottail/Drr', 'hottail/Dpp', 'hottail/Dpx', 'hottail/Dxp', 'hottail/Dxx',
        'hottail/timevaryingb_Ap2',
        'hottail/kinioniz_rate', 'hottail/kinioniz_vsigma',
        'hottail/lnLambda_ee_f1', 'hottail/lnLambda_ee_f2',
        'hottail/lnLambda_ei_f1', 'hottail/lnLambda_ei_f2',
        'hottail/nu_D_f1', 'hottail/nu_D_f2',
        'hottail/nu_s_f1', 'hottail/nu_s_f2',
        'hottail/nu_par_f1', 'hottail/nu_par_f2',
        'hottail/S_ava', 'hottail/C_boltz', 'hottail/C_boltz_external', 'hottail/S_compton', 'hottail/S_tritium',
        'hottail/synchrotron_f1', 'hottail/synchrotron_f2', 'hottail/bremsstrahlung_f1', 
        'lnLambda',
        'nu_s',
        'nu_D',
        'runaway/Ar', 'runaway/Ap1', 'runaway/Ap2',
        'runaway/Drr', 'runaway/Dpp', 'runaway/Dpx', 'runaway/Dxp', 'runaway/Dxx',
        'runaway/timevaryingb_Ap2',
        'runaway/kinioniz_rate', 'runaway/kinioniz_vsigma',
        'runaway/lnLambda_ee_f1', 'runaway/lnLambda_ee_f2',
        'runaway/lnLambda_ei_f1', 'runaway/lnLambda_ei_f2',
        'runaway/nu_D_f1', 'runaway/nu_D_f2',
        'runaway/nu_s_f1', 'runaway/nu_s_f2',
        'runaway/nu_par_f1', 'runaway/nu_par_f2',
        'runaway/S_ava', 'runaway/C_boltz', 'runaway/C_boltz_external', 'runaway/S_compton', 'runaway/S_tritium',
        'runaway/synchrotron_f1', 'runaway/synchrotron_f2', 'runaway/bremsstrahlung_f1', 
        'scalar',
        'scalar/ablationDrift',
        'scalar/E_mag',
        'scalar/L_i',
        'scalar/L_i_flux',
        'scalar/l_i',
        'scalar/radialloss_n_re',
        'scalar/energyloss_T_cold',
        'scalar/radialloss_f_re',
        'scalar/radialloss_f_hot',
        'scalar/energyloss_f_re',
        'scalar/energyloss_f_hot',
        'scalar/tIoniz',
        'scalar/Ypdot',
        'ripple',
        'transport'
    ]

    def __init__(self):
        """
        Constructor.
        """
        self.clear()


    def clear(self):
        """Remove all requested diagnostics when reusing an existing case."""
        self._include = []
        self.runaway = None


    def setRunawayProbability(self, pLower, pUpper, timeMoment=False):
        """
        Request single-electron first passage on the frozen background.
        Bounds in units of mc are rounded to the closest momentum faces.
        The optional moment is E[time * indicator(success)] in seconds.
        """
        if not (0 < pLower < pUpper and math.isfinite(pUpper)):
            raise DREAMException("Choose finite absorbing momenta with 0 < pLower < pUpper.")
        self.runaway = {'lower': float(pLower), 'upper': float(pUpper)}
        names = ('hottail/runawayProbability', 'hottail/runawayTimeMoment')
        self._include = [q for q in self._include if q not in names]
        self.include(names[0])
        if timeMoment:
            self.include(names[1])


    def include(self, *args):
        """
        Include one or more "other" quantities in the output.
        """
        for a in args:
            if type(a) == list:
                self.include(*a)
            elif type(a) == str:
                if a not in self.QUANTITIES:
                    print("WARNING: Unrecognized other quantity '{}'. Is it perhaps misspelled?".format(a))

                self._include.append(a)
            else:
                raise DREAMException("other: Unrecognized type of argument: '{}'.".format(type(a)))


    def fromdict(self, data):
        """
        Load these settings from the given dictionary.
        """
        inc = []
        if 'include' in data:
            inc = data['include'].split(';')

        if len(inc) > 0 and inc[-1] == '':
            inc = inc[:-1]

        self.clear()
        self.include(inc)
        if 'runaway' in data:
            self.runaway = {k: float(scal(data['runaway'][k])) for k in ('lower', 'upper')}


    def todict(self, verify=True):
        """
        Returns a dict representing the settings in this object.
        """
        if verify:
            self.verifySettings()

        if len(self._include) == 0:
            return {}
        else:
            data = {'include': ';'.join(self._include)}
            if self.runaway is not None:
                data['runaway'] = dict(self.runaway)
            return data


    def verifySettings(self):
        """
        Verify that these settings are consistent.
        """
        if any(q in self._include for q in ('hottail/runawayProbability', 'hottail/runawayTimeMoment')):
            if self.runaway is None:
                raise DREAMException("Use setRunawayProbability() to specify the absorbing momenta.")
