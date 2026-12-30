# TERMINATION CONDITIONS TEST
#
# Check that the termination conditions of the time stepper stop the
# simulation at the right time step. The electron temperature is prescribed: it
# first rises and then falls linearly in time, and decreases with radius, so
# that the step at which each condition is met is known in advance.

import numpy as np

import DREAM
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Solver as Solver
import DREAM.Settings.TimeStepper as TimeStepper
import dreamtests


A     = 0.5     # Minor radius [m]
NR    = 4       # Number of radial cells
NT    = 40      # Number of time steps
TMAX  = 4e-3    # Maximum simulation time [s]
TPEAK = 1e-3    # Time at which the temperature peaks [s]


def temperature(t, r):
    """
    Prescribed electron temperature [eV], with shape (nt, nr).
    """
    T0 = np.interp(t, [0, TPEAK, TMAX], [100, 1000, 100])
    return np.outer(T0, 1 - 0.6*np.asarray(r)/A)


def genSettings(adaptive=False, nsave=0):
    """
    Generate the baseline DREAMSettings object.
    """
    ds = DREAM.DREAMSettings()

    ds.radialgrid.setB0(5)
    ds.radialgrid.setNr(NR)
    ds.radialgrid.setMinorRadius(A)
    ds.radialgrid.setWallRadius(A)

    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)

    r, t = np.array([0, A]), np.array([0, TPEAK, TMAX])
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=1e20)
    ds.eqsys.E_field.setPrescribedData(0)
    ds.eqsys.T_cold.setPrescribedData(temperature(t, r), radius=r, times=t)

    ds.solver.setType(Solver.LINEAR_IMPLICIT)
    ds.solver.setLinearSolver(Solver.LINEAR_SOLVER_LU)

    ds.timestep.setTmax(TMAX)
    if adaptive:
        ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
        ds.timestep.setDt(TMAX/NT)
        ds.timestep.setConstantStep(True)
    else:
        ds.timestep.setNt(NT)
        ds.timestep.setNumberOfSaveSteps(nsave)

    return ds


def checkRun(args, label, conditions, expected, nsaved=None, **kwargs):
    """
    Run a simulation with the given termination conditions, and check that it
    stops at the first time step for which 'expected' is true.

    conditions: List of arguments to 'addTerminationCondition()'.
    expected:   Function of (t, T), where T has shape (nt, nr), returning
                whether the simulation should stop in each time step.
    nsaved:     Expected number of saved time points (default: all).
    """
    ds = genSettings(**kwargs)
    for c in conditions:
        ds.timestep.addTerminationCondition('T_cold', **c)

    output = 'output_ts_terminate_{}.h5'.format(label) if args['save'] else None
    do = DREAM.runiface(ds, output, quiet=not args['verbose'])

    # Not checked in the initial state
    t = np.linspace(0, TMAX, NT+1)
    r = (np.arange(NR) + 0.5) * A/NR
    T = temperature(t, r)
    istop = 1 + np.argmax(expected(t, T)[1:])

    err = 'Case "{}"'.format(label)
    np.testing.assert_allclose(do.grid.t[-1], t[istop], rtol=1e-9, err_msg=err)
    np.testing.assert_allclose(do.eqsys.T_cold[-1,:], T[istop], rtol=1e-6, err_msg=err)
    np.testing.assert_equal(do.grid.t[:].size, istop+1 if nsaved is None else nsaved, err_msg=err)

    return istop


def checkStop(args):
    """
    Check the time step at which simulations stop.
    """
    # Volume average in a cylindrical plasma
    w = np.arange(NR) + 0.5
    mean = lambda T: T.dot(w) / w.sum()

    # The temperature starts below the threshold, so 'tmin' is needed to stop
    # when it falls. Each measure stops at a different time step.
    b = dict(below=300, tmin=TPEAK)
    falling = lambda v: (lambda t, T: (t >= 0.999*TPEAK) & (v(T) < 300))
    tmax = falling(lambda T: T.max(axis=1))

    steps = [
        checkRun(args, 'min',   [b],                      falling(lambda T: T.min(axis=1))),
        checkRun(args, 'max',   [dict(b, measure='max')],  tmax),
        checkRun(args, 'mean',  [dict(b, measure='mean')], falling(mean)),
        checkRun(args, 'index', [dict(b, index=1)],        falling(lambda T: T[:,1]))
    ]
    np.testing.assert_equal(len(set(steps)), len(steps))

    # Without 'tmin', the simulation stops after the first step
    checkRun(args, 'notmin', [dict(below=300)], lambda t, T: T.min(axis=1) < 300)
    checkRun(args, 'above',  [dict(above=500)], lambda t, T: T.max(axis=1) > 500)

    # The condition met first stops the simulation
    checkRun(args, 'two', [dict(b, measure='max'), dict(b, index=1)], falling(lambda T: T[:,1]))

    # The final step is saved also between the regular save points (t = 0 and
    # every tenth step)
    istop = checkRun(args, 'nsave', [dict(b, measure='max')], tmax, nsave=4, nsaved=5)
    np.testing.assert_(istop % (NT//4) != 0)

    checkRun(args, 'adaptive', [dict(b, measure='max')], tmax, adaptive=True)


def checkSettings():
    """
    Check that the conditions are stored correctly, and that they are only kept
    on request when a new simulation continues from a previous one.
    """
    ds = genSettings()
    ds.timestep.addTerminationCondition('T_cold', below=10, measure='mean', tmin=1e-3)
    ds.timestep.addTerminationCondition('n_re', above=1e17, index=2)
    ds.output.setFilename('output.h5')
    conditions = ds.timestep.terminate

    ts = TimeStepper.TimeStepper()
    ts.fromdict(ds.timestep.todict())
    np.testing.assert_equal(ts.terminate, conditions)

    np.testing.assert_equal(DREAM.DREAMSettings(ds).timestep.terminate, [])
    np.testing.assert_equal(DREAM.DREAMSettings(ds, keepterminate=True).timestep.terminate, conditions)
    np.testing.assert_equal(DREAM.DREAMSettings(ds, chain=False).timestep.terminate, conditions)


def run(args):
    """
    Run the test.
    """
    try:
        checkSettings()
        checkStop(args)
    except AssertionError as ex:
        dreamtests.print_error(str(ex))
        return False

    dreamtests.print_ok("Termination conditions stop the simulation at the expected time steps.")
    return True
