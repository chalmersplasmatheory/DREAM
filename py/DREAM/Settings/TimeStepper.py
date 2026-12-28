#
# TimeStepper settings object
# #################################

import numpy as np

from .. DREAMException import DREAMException
from . ToleranceSettings import ToleranceSettings
from .. helpers import scal


TYPE_CONSTANT = 1
TYPE_ADAPTIVE = 2
TYPE_IONIZATION = 3
TYPE_PRESCRIBED = 5  # PYTHON_TERMINATE holds ==4 in the C++ kernel

# Solution kept after a checked step of the adaptive time stepper
ACCEPT_FULL_STEP = 1
ACCEPT_HALF_STEPS = 2
ACCEPT_EXTRAPOLATED = 3


class TimeStepper:

    def __init__(self, ttype=1, checkevery=0, tmax=None, dt=None, nt=None, nSaveSteps=0, reltol=1e-2, verbose=False, constantstep=False, terminatefunc=None, times=None):
        """
        Constructor.
        """
        self.set(ttype=ttype, checkevery=checkevery, tmax=tmax, dt=dt, nt=nt, nSaveSteps=nSaveSteps, reltol=reltol, verbose=verbose, constantstep=constantstep, terminatefunc=terminatefunc, times=times)


    def set(self, ttype=1, checkevery=0, tmax=None, dt=None, nt=None, nSaveSteps=0, reltol=1e-2, verbose=False, constantstep=False, minsavedt=0, terminatefunc=None, times=None):
        """
        Set properties of the time stepper.
        """
        self.type = int(ttype)

        if times is not None and (dt is not None or nt is not None):
            raise DREAMException("TimeStepper prescribed: 'dt' and 'nt' cannot be specified with 'times'.")

        self.setCheckInterval(checkevery)
        self.setDt(dt)
        self.setNt(nt)
        self.setTimes(times)
        if times is None or tmax is not None:
            self.setTmax(tmax)
        self.setMinSaveTimestep(minsavedt)
        self.setNumberOfSaveSteps(nSaveSteps)
        self.setVerbose(verbose)
        self.setConstantStep(constantstep)
        self.tolerance = ToleranceSettings()
        self.tolerance.set(reltol=reltol)
        self.terminatefunc = terminatefunc

        self.dtmax = None
        self.dtmin = None
        self.accept = ACCEPT_EXTRAPOLATED
        self.saveinfo = True
        self.automaticstep = None
        self.safetyfactor = None
        self.alpha = 0


    def __contains__(self, item):
        return (item in self.todict(False))


    def __getitem__(self, key):
        return self.todict(False)[key]


    ######################
    # SETTERS
    ######################
    def setCheckInterval(self, checkevery):
        if checkevery < 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'checkevery': {}".format(checkevery))

        self.checkevery = int(checkevery)


    def setConstantStep(self, constantstep):
        """
        Override the error-based adaptive time stepper and keep the time step
        constant (for debugging). The steps are then the same as with the
        constant time stepper only with ``setAccept(ACCEPT_FULL_STEP)``.
        """
        self.constantstep = bool(constantstep)


    def setDt(self, dt):
        if dt is None:
            self.dt = None
            return

        if dt < 0 or (dt == 0 and self.type != TYPE_IONIZATION):
            raise DREAMException("TimeStepper: Invalid value assigned to 'dt': {}".format(dt))
        if self.nt is not None and dt > 0:
            raise DREAMException("TimeStepper: 'dt' may not be set alongside 'nt'.")

        self.dt = float(scal(dt))


    def setAccept(self, accept):
        """
        Sets which solution the error-based adaptive time stepper keeps after
        a checked step: that of the single full step (``ACCEPT_FULL_STEP``),
        that of the two half steps (``ACCEPT_HALF_STEPS``), which is more
        accurate at no extra cost, or the extrapolation of the two
        (``ACCEPT_EXTRAPOLATED``, default), which is second order.
        """
        if accept not in [ACCEPT_FULL_STEP, ACCEPT_HALF_STEPS, ACCEPT_EXTRAPOLATED]:
            raise DREAMException("TimeStepper: Invalid value assigned to 'accept': {}".format(accept))

        self.accept = int(accept)


    def setDtMax(self, dtmax):
        """
        Sets the maximum time step allowed by the adaptive time steppers
        (0 = no limit).
        """
        if dtmax < 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'dtmax': {}".format(dtmax))

        self.dtmax = float(scal(dtmax))


    def setDtMin(self, dtmin):
        """
        Sets the minimum time step allowed by the error-based adaptive time
        stepper (0 = no limit). If a step of this length is rejected or fails,
        the simulation is aborted.
        """
        if dtmin < 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'dtmin': {}".format(dtmin))

        self.dtmin = float(scal(dtmin))


    def setMinSaveTimestep(self, dt):
        """
        For the adaptive time steppers (error-based and ionization-based),
        sets the minimum time which must elapse between two saved time
        steps (0 = save every step).
        """
        self.minsavedt = dt


    def setSaveInfo(self, saveinfo=True):
        """
        For the adaptive time stepper, sets whether to save information
        about every interval taken (time step, outcome, largest error and
        the quantity limiting the time step) to the output.
        """
        self.saveinfo = bool(saveinfo)


    def setNt(self, nt):
        if nt is None:
            self.nt = None
            return

        if nt <= 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'nt': {}".format(nt))
        if self.dt is not None and self.dt > 0:
            raise DREAMException("TimeStepper: 'nt' may not be set alongside 'dt'.")

        self.nt = int(nt)


    def setNumberOfSaveSteps(self, nSaveSteps):
        """
        Sets the number of time steps to save to the output file.
        This number must be <= Nt. If 0, all time steps are saved.
        """
        self.nSaveSteps = nSaveSteps


    @staticmethod
    def _verifyTimes(t):
        if t.ndim != 1 or t.size < 2:
            raise DREAMException("TimeStepper prescribed: 'times' must be a 1D array with at least two points.")
        if t[0] != 0:
            raise DREAMException("TimeStepper prescribed: The first time point in 'times' must be 0.")
        if not np.all(np.isfinite(t)) or np.any(np.diff(t) <= 0):
            raise DREAMException("TimeStepper prescribed: 'times' must be finite and strictly increasing.")


    def setTimes(self, times):
        """
        Select the prescribed time stepper and replace any previous dt or nt.
        The time grid must start at zero and end at the desired final time.
        """
        if times is None:
            self.times = None
            return

        t = np.array(times, dtype=float)
        self._verifyTimes(t)
        self.type = TYPE_PRESCRIBED
        self.dt = None
        self.nt = None
        self.times = t
        self.tmax = float(t[-1])


    def setRelTol(self, reltol):
        self.setRelativeTolerance(reltol=reltol)


    def setRelativeTolerance(self, reltol):
        if reltol <= 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'reltol': {}".format(reltol))

        self.tolerance.set(reltol=float(scal(reltol)))


    def setTerminationFunction(self, func):
        """
        Sets the Python function to call in order to determine when terminate
        the time stepping. **NOTE**: This functionality is only available when
        DREAM is compiled and run as a Python library.

        :param func: Python function determining when to terminate time stepping. Takes a libdreampyface 'Simulation' object as input and returns a bool.
        """
        self.terminatefunc = func


    def setTmax(self, tmax):
        if tmax is None:
            self.tmax = None
            return

        if tmax <= 0:
            raise DREAMException("TimeStepper: Invalid value assigned to 'tmax': {}".format(tmax))

        self.tmax = float(scal(tmax))


    def setType(self, ttype, *args, **kwargs):
        if ttype not in [TYPE_CONSTANT, TYPE_ADAPTIVE, TYPE_IONIZATION, TYPE_PRESCRIBED]:
            raise DREAMException("TimeStepper: Unrecognized time stepper type specified: {}".format(ttype))

        if ttype in [TYPE_ADAPTIVE, TYPE_IONIZATION, TYPE_PRESCRIBED]:
            self.nt = None

        self.type = int(ttype)

        if ttype == TYPE_IONIZATION:
            self.setIonization(*args, **kwargs)


    def setIonization(self, dt0=0, dtmax=0, tmax=None, automaticstep=1e-12, safetyfactor=50, alpha=0):
        """
        Select and set parameters for the ionization time stepper.
        """
        self.type = TYPE_IONIZATION
        self.dt = dt0
        self.dtmax = dtmax
        self.automaticstep = automaticstep
        self.safetyfactor = safetyfactor
        self.alpha = alpha

        if tmax is not None:
            self.tmax = tmax


    def setVerbose(self, verbose=True):
        self.verbose = bool(verbose)


    def fromdict(self, data):
        """
        Load settings from the given dictionary.
        """
        def scal(v):
            if type(v) == np.ndarray: return v[0]
            else: return v

        self.type = int(scal(data['type']))
        self.tmax = float(scal(data['tmax']))
        if self.type == TYPE_PRESCRIBED:
            self.dt = self.nt = self.times = None
            self.nSaveSteps = 0

        if 'accept' in data: self.accept = int(scal(data['accept']))
        if 'automaticstep' in data: self.automaticstep = float(scal(data['automaticstep']))
        if 'checkevery' in data: self.checkevery = int(scal(data['checkevery']))
        if 'constantstep' in data: self.constantstep = bool(scal(data['constantstep']))
        if 'dt' in data: self.dt = float(scal(data['dt']))
        if 'dtmax' in data: self.dtmax = float(scal(data['dtmax']))
        if 'dtmin' in data: self.dtmin = float(scal(data['dtmin']))
        if 'minsavedt' in data: self.minsavedt = float(scal(data['minsavedt']))
        if 'nt' in data: self.nt = int(scal(data['nt']))
        if 'times' in data: self.times = np.array(data['times'], dtype=float)
        if 'nsavesteps' in data:
            n = scal(data['nsavesteps'])
            self.nSaveSteps = n if self.type == TYPE_PRESCRIBED else int(n)
        if 'verbose' in data: self.verbose = bool(scal(data['verbose']))
        if 'saveinfo' in data: self.saveinfo = bool(scal(data['saveinfo']))
        if 'safetyfactor' in data: self.safetyfactor = float(scal(data['safetyfactor']))
        if 'tolerance' in data: self.tolerance.fromdict(data['tolerance'])
        if 'terminatefunc' in data: self.terminatefunc = data['terminatefunc']
        if 'alpha' in data: self.alpha = float(scal(data['alpha']))

        self.verifySettings()


    def todict(self, verify=True):
        """
        Returns a Python dictionary containing all settings of
        this TimeStepper object.
        """
        if verify:
            self.verifySettings()

        data = {
            'type': self.type,
            'tmax': self.tmax
        }

        if self.dt is not None: data['dt'] = self.dt

        if self.type == TYPE_CONSTANT:
            if self.nt is not None: data['nt'] = self.nt
            data['nsavesteps'] = int(scal(self.nSaveSteps))

            if self.terminatefunc is not None:
                data['terminatefunc'] = self.terminatefunc
        elif self.type == TYPE_ADAPTIVE:
            data['checkevery'] = self.checkevery
            data['constantstep'] = self.constantstep
            data['accept'] = self.accept
            if self.dtmax is not None: data['dtmax'] = self.dtmax
            if self.dtmin is not None: data['dtmin'] = self.dtmin
            data['minsavedt'] = self.minsavedt
            data['saveinfo'] = self.saveinfo
            data['tolerance'] = self.tolerance.todict()
            data['verbose'] = self.verbose

            if self.terminatefunc is not None:
                data['terminatefunc'] = self.terminatefunc
        elif self.type == TYPE_IONIZATION:
            if self.dtmax is not None: data['dtmax'] = self.dtmax
            data['automaticstep'] = self.automaticstep
            data['safetyfactor'] = self.safetyfactor
            data['minsavedt'] = self.minsavedt
            data['alpha'] = self.alpha

            if self.terminatefunc is not None:
                data['terminatefunc'] = self.terminatefunc
        elif self.type == TYPE_PRESCRIBED:
            data['times'] = self.times
            data['nsavesteps'] = int(scal(self.nSaveSteps))
            if self.terminatefunc is not None:
                data['terminatefunc'] = self.terminatefunc

        return data


    def verifySettings(self):
        """
        Verify that the TimeStepper settings are consistent.
        """
        if self.type == TYPE_CONSTANT:
            if self.tmax is None or self.tmax <= 0:
                raise DREAMException("TimeStepper constant: 'tmax' must be set to a value > 0.")

            # Verify that _exactly_ one of 'dt' and 'nt' is
            # set to a valid value
            dtSet = (self.dt is not None and self.dt > 0)
            ntSet = (self.nt is not None and self.nt > 0)

            if dtSet and ntSet:
                raise DREAMException("TimeStepper constant: Exactly one of 'dt' and 'nt' must be > 0.")

            if self.nSaveSteps < 0 or (ntSet and self.nSaveSteps > self.nt):
                raise DREAMException("TimeStepper constant: Invalid value assigned to 'nSaveSteps'. Must between 0 and nt.")
        elif self.type == TYPE_ADAPTIVE:
            if self.tmax is None or self.tmax <= 0:
                raise DREAMException("TimeStepper adaptive: 'tmax' must be set to a value > 0.")
            elif self.nt is not None:
                raise DREAMException("TimeStepper adaptive: 'nt' cannot be used with the adaptive time stepper.")

            if type(self.checkevery) != int or self.checkevery < 0:
                raise DREAMException("TimeStepper adaptive: 'checkevery' must be a non-negative integer.")
            elif type(self.verbose) != bool:
                raise DREAMException("TimeStepper adaptive: 'verbose' must be a boolean.")
            elif type(self.constantstep) != bool:
                raise DREAMException("TimeStepper adaptive: 'constantstep' must be a boolean.")
            elif self.dtmax is not None and self.dtmax < 0:
                raise DREAMException("TimeStepper adaptive: 'dtmax' must be non-negative.")
            elif self.dtmin is not None and self.dtmin < 0:
                raise DREAMException("TimeStepper adaptive: 'dtmin' must be non-negative.")
            elif self.dtmax is not None and self.dtmin is not None and self.dtmax > 0 and self.dtmin > self.dtmax:
                raise DREAMException("TimeStepper adaptive: 'dtmin' must not be larger than 'dtmax'.")
            elif self.minsavedt < 0:
                raise DREAMException("TimeStepper adaptive: 'minsavedt' must be non-negative.")
            elif self.accept not in [ACCEPT_FULL_STEP, ACCEPT_HALF_STEPS, ACCEPT_EXTRAPOLATED]:
                raise DREAMException("TimeStepper adaptive: Invalid value assigned to 'accept': {}".format(self.accept))
            self.tolerance.verifySettings()
        elif self.type == TYPE_IONIZATION:
            if self.tmax is None or self.tmax <= 0:
                raise DREAMException("TimeStepper ionization: 'tmax' must be set to a value > 0.")
            elif self.dt is None or self.dt < 0:
                raise DREAMException("TimeStepper ionization: 'dt' must be set to a non-negative value.")
            elif self.dtmax is None or self.dtmax < 0:
                raise DREAMException("TimeStepper ionization: 'dtmax' must be set to a non-negative value.")
            elif self.minsavedt < 0:
                raise DREAMException("TimeStepper ionization: 'minsavedt' must be non-negative.")
            elif not 0 <= self.alpha <= 1:
                raise DREAMException("TimeStepper ionization: 'alpha' must be between 0 and 1.")
        elif self.type == TYPE_PRESCRIBED:
            if self.times is None:
                raise DREAMException("TimeStepper prescribed: 'times' must be set.")
            t = self.times
            self._verifyTimes(t)

            # Ensure tmax consistency (and set it if missing).
            if self.tmax is None:
                self.tmax = float(t[-1])
            elif self.tmax != float(t[-1]):
                raise DREAMException("TimeStepper prescribed: 'tmax' must match times[-1].")

            # Disallow dt/nt.
            if self.dt is not None and self.dt != 0:
                raise DREAMException("TimeStepper prescribed: 'dt' cannot be used with prescribed 'times'.")
            if self.nt is not None and self.nt != 0:
                raise DREAMException("TimeStepper prescribed: 'nt' cannot be used with prescribed 'times'.")

            n = scal(self.nSaveSteps)
            if not isinstance(n, int) or not 0 <= n < t.size:
                raise DREAMException("TimeStepper prescribed: 'nSaveSteps' must be an integer between 0 and Nt.")

        else:
            raise DREAMException("Unrecognized time stepper type selected: {}.".format(self.type))
