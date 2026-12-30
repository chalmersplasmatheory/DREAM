#
# TimeStepper settings object
# #################################

import numpy as np
import types

from .. DREAMException import DREAMException
from . ToleranceSettings import ToleranceSettings
from .. helpers import scal


TYPE_CONSTANT = 1
TYPE_ADAPTIVE = 2
TYPE_IONIZATION = 3
TYPE_PRESCRIBED = 5  # PYTHON_TERMINATE holds ==4 in the C++ kernel

# Termination conditions (as stored in the settings file)
_TERMINATE_ABOVE = 1
_TERMINATE_BELOW = 2
_TERMINATE_MEASURE = {'max': 1, 'min': 2, 'index': 3, 'mean': 4}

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
        self.terminate = []

        self.dtmax = None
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


    def setMinSaveTimestep(self, dt):
        """
        For the adapative ionization-based time stepper, sets the minimum
        time which must elapse between two saved time steps.
        """
        self.minsavedt = dt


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
        the time stepping. The function is called after each accepted time
        step, also steps which are not saved. In the function,
        ``sim.unknowns.getCurrentData(name)`` returns the solution of the
        step just taken, and ``sim.unknowns.getData(name)`` the solutions
        saved so far. **NOTE**: This functionality
        is only available when DREAM is compiled and run as a Python library.
        For simple thresholds, :py:meth:`addTerminationCondition` works with
        any build. If the function stops the simulation, the final step is
        always saved to the output.

        :param func: Python function determining when to terminate time stepping. Takes a libdreampyface 'Simulation' object as input and returns a bool. Must be a plain function (defined with ``def`` or ``lambda``), or ``None`` to remove it.
        """
        if func is not None and not isinstance(func, types.FunctionType):
            raise DREAMException("TimeStepper: The termination function must be a plain Python function (defined with 'def' or 'lambda'), not a {}.".format(type(func).__name__))

        self.terminatefunc = func


    def addTerminationCondition(self, unknown, above=None, below=None, measure=None, index=None, tmin=0):
        """
        Stop the simulation after the first accepted time step for which
        the named unknown is above or below a threshold. Exactly one of
        ``above`` and ``below`` must be given. If several conditions are
        added, the simulation stops when any of them is met. The step at
        which the simulation stops is always saved to the output.

        ``measure`` sets which value of the unknown is compared to the
        threshold:

        - ``'max'``: the largest element.
        - ``'min'``: the smallest element.
        - ``'mean'``: the volume average (for scalar quantities and
          quantities with one value per radial cell).

        By default, ``'max'`` is used with ``above`` and ``'min'`` with
        ``below``, so that the simulation stops when any element crosses
        the threshold. With ``measure='max'`` and ``below``, it instead
        stops when all elements are below the threshold. With ``index``,
        the element with that index is compared instead. The index counts
        the elements of the unknown in the order they are stored: for a
        quantity with one value per radial cell, it is the radial index,
        while for e.g. ``n_i`` it runs over the radial cells of the first
        charge state, then of the second, and so on.

        Only unknowns of the equation system can be used, not other
        quantities.

        The condition is not checked before the time ``tmin``. This is
        useful when the unknown starts on the wrong side of the threshold,
        e.g. a temperature that first rises and then falls.

        :param str unknown:  Name of the unknown to check (e.g. ``'T_cold'`` or ``'n_re'``).
        :param float above:  Stop when the value is above this threshold.
        :param float below:  Stop when the value is below this threshold.
        :param str measure:  Value of the unknown to compare: ``'max'``, ``'min'`` or ``'mean'``.
        :param int index:    Index of the element to compare (the radial index for a quantity with one value per radial cell).
        :param float tmin:   Time before which the condition is not checked.
        """
        if (above is None) == (below is None):
            raise DREAMException("TimeStepper: Exactly one of 'above' and 'below' must be given in a termination condition.")
        if measure is not None and index is not None:
            raise DREAMException("TimeStepper: 'measure' and 'index' cannot both be given in a termination condition.")
        if isinstance(tmin, bool) or not isinstance(tmin, (int, float, np.integer, np.floating)) or not tmin >= 0:
            raise DREAMException("TimeStepper: 'tmin' must be a non-negative number in a termination condition.")
        if index is not None and (isinstance(index, bool) or not isinstance(index, (int, np.integer)) or index < 0):
            raise DREAMException("TimeStepper: 'index' must be a non-negative integer in a termination condition.")

        if above is not None:
            op, threshold = _TERMINATE_ABOVE, above
        else:
            op, threshold = _TERMINATE_BELOW, below

        if np.isnan(threshold):
            raise DREAMException("TimeStepper: The threshold in a termination condition must not be NaN.")

        if index is not None:
            measure = 'index'
        elif measure is None:
            measure = 'max' if op == _TERMINATE_ABOVE else 'min'
        elif measure not in ['max', 'min', 'mean']:
            raise DREAMException("TimeStepper: Invalid 'measure' in termination condition: '{}'. Must be 'max', 'min' or 'mean'.".format(measure))

        self.terminate.append({
            'name': unknown,
            'op': op,
            'measure': measure,
            'index': int(index) if index is not None else 0,
            'threshold': float(threshold),
            'tmin': float(tmin)
        })


    def clearTerminationConditions(self):
        """
        Remove all termination conditions added with
        :py:meth:`addTerminationCondition`.
        """
        self.terminate = []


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

        if 'automaticstep' in data: self.automaticstep = float(scal(data['automaticstep']))
        if 'checkevery' in data: self.checkevery = int(scal(data['checkevery']))
        if 'constantstep' in data: self.constantstep = bool(scal(data['constantstep']))
        if 'dt' in data: self.dt = float(scal(data['dt']))
        if 'dtmax' in data: self.dtmax = float(scal(data['dtmax']))
        if 'minsavedt' in data: self.minsavedt = float(scal(data['minsavedt']))
        if 'nt' in data: self.nt = int(scal(data['nt']))
        if 'times' in data: self.times = np.array(data['times'], dtype=float)
        if 'nsavesteps' in data:
            n = scal(data['nsavesteps'])
            self.nSaveSteps = n if self.type == TYPE_PRESCRIBED else int(n)
        if 'verbose' in data: self.verbose = bool(scal(data['verbose']))
        if 'safetyfactor' in data: self.safetyfactor = float(scal(data['safetyfactor']))
        if 'tolerance' in data: self.tolerance.fromdict(data['tolerance'])
        # A settings file only holds a placeholder for the function
        if 'terminatefunc' in data and isinstance(data['terminatefunc'], types.FunctionType):
            self.terminatefunc = data['terminatefunc']
        if 'alpha' in data: self.alpha = float(scal(data['alpha']))
        if 'terminate' in data:
            t = data['terminate']
            names = [n for n in t['names'].split(';') if n] if 'names' in t else []
            measures = {v: k for k, v in _TERMINATE_MEASURE.items()}
            self.terminate = []
            for i in range(len(names)):
                m = int(t['measure'][i])
                if m not in measures:
                    raise DREAMException("TimeStepper: Invalid 'measure' in termination condition for '{}': {}.".format(names[i], m))

                self.terminate.append({
                    'name': names[i],
                    'op': int(t['op'][i]),
                    'measure': measures[m],
                    'index': int(t['index'][i]),
                    'threshold': float(t['threshold'][i]),
                    'tmin': float(t['tmin'][i]) if 'tmin' in t else 0.0
                })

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
        elif self.type == TYPE_ADAPTIVE:
            data['checkevery'] = self.checkevery
            data['constantstep'] = self.constantstep
            data['tolerance'] = self.tolerance.todict()
            data['verbose'] = self.verbose
        elif self.type == TYPE_IONIZATION:
            if self.dtmax is not None: data['dtmax'] = self.dtmax
            data['automaticstep'] = self.automaticstep
            data['safetyfactor'] = self.safetyfactor
            data['minsavedt'] = self.minsavedt
            data['alpha'] = self.alpha
        elif self.type == TYPE_PRESCRIBED:
            data['times'] = self.times
            data['nsavesteps'] = int(scal(self.nSaveSteps))

        if self.terminatefunc is not None:
            data['terminatefunc'] = self.terminatefunc

        if len(self.terminate) > 0:
            data['terminate'] = {
                'names': ''.join(['{};'.format(c['name']) for c in self.terminate]),
                'op': np.array([c['op'] for c in self.terminate], dtype=np.int64),
                'measure': np.array([_TERMINATE_MEASURE[c['measure']] for c in self.terminate], dtype=np.int64),
                'index': np.array([c['index'] for c in self.terminate], dtype=np.int64),
                'threshold': np.array([c['threshold'] for c in self.terminate], dtype=float),
                'tmin': np.array([c['tmin'] for c in self.terminate], dtype=float)
            }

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
