# Check the prescribed stepper on the same small kinetic problem as ts_adaptive.

import numpy as np

import DREAM
from DREAM.DREAMException import DREAMException
from DREAM.Settings import TimeStepper
import dreamtests
from ts_adaptive.ts_adaptive import genSettings


def checkSettings():
    ts = TimeStepper.TimeStepper()
    for times in ([0], [1, 2], [0, 1, 1], [0, 2, 1], [0, np.nan, 1],
                  [0, np.inf], [[0, 1], [2, 3]]):
        with np.testing.assert_raises(DREAMException):
            ts.setTimes(times)

    ts.setNt(5)
    ts.setTimes([0, 1, 3])
    data = ts.todict()
    np.testing.assert_equal(data['type'], TimeStepper.TYPE_PRESCRIBED)
    np.testing.assert_equal(data['tmax'], 3)
    ts.fromdict(data)
    np.testing.assert_array_equal(ts.times, [0, 1, 3])

    for invalid in (dict(dt=1), dict(nt=2), dict(tmax=2), dict(nsavesteps=3),
                    dict(nsavesteps=-1), dict(nsavesteps=1.5), dict(times=[0, np.nan, 3])):
        with np.testing.assert_raises(DREAMException):
            ts.fromdict(dict(data, **invalid))


def checkSolution(result, reference, stride=1):
    np.testing.assert_array_equal(result.grid.t[:], reference.grid.t[::stride])
    for name in ('f_hot', 'j_hot'):
        actual = getattr(result.eqsys, name)[:]
        expected = getattr(reference.eqsys, name)[::stride]
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=0, equal_nan=False,
                                   err_msg=name)


def run(args):
    def simulate(ds, label):
        output = 'output_ts_prescribed_{}.h5'.format(label) if args['save'] else None
        return DREAM.runiface(ds, output, quiet=not args['verbose'])

    try:
        checkSettings()

        # Use the exact time points taken by the constant stepper.
        ds = genSettings()
        constant = simulate(ds, 'constant')
        ds.timestep.setTimes(constant.grid.t[:])
        checkSolution(simulate(ds, 'uniform'), constant)

        # Save every second step on a nonuniform grid. The internal steps
        # must still be taken, including those absent from the output.
        times = np.array([0, 1, 3, 6, 10]) * 1e-4
        ds.timestep.setTimes(times)
        full = simulate(ds, 'nonuniform')
        np.testing.assert_array_equal(full.grid.t[:], times)
        ds.timestep.setNumberOfSaveSteps(2)
        checkSolution(simulate(ds, 'reduced'), full, stride=2)
    except AssertionError as ex:
        dreamtests.print_error(str(ex))
        return False

    dreamtests.print_ok("Prescribed time stepping and output downsampling agree with the reference solutions.")
    return True
