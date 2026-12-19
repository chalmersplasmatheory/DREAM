"""Adjoint diagnostics with a time stepper and a stationary solve."""
from pathlib import Path
import tempfile
import sys
import numpy as np
from DREAM import runiface
import DREAM.Settings.Solver as Solver

sys.path.append(str(Path(__file__).resolve().parents[3] / 'examples' / 'avalanche'))
from steady import settings


def check(directory):
    ds = settings()
    ds.solver.setType(Solver.LINEAR_IMPLICIT)
    ds.timestep.setTmax(1e-4)
    ds.timestep.setNt(2)
    ds.eqsys.n_re.setInitialProfile(density=1e5)
    ds.eqsys.E_field.setPrescribedData(
        efield=np.array([[.4], [.65]]), times=np.array([0., 1e-4]))
    before = runiface(ds, str(directory / 'before.h5'), quiet=True)
    ds.other.setRunawayProbability(.1, 4.7, timeMoment=True)
    after = runiface(ds, str(directory / 'after.h5'), quiet=True)
    np.testing.assert_array_equal(before.eqsys.f_hot[:], after.eqsys.f_hot[:])
    np.testing.assert_array_equal(before.eqsys.n_re[:], after.eqsys.n_re[:])
    assert not hasattr(before.other.hottail, 'runawayProbability')
    q = after.other.hottail.runawayProbability
    m = after.other.hottail.runawayTimeMoment
    np.testing.assert_array_equal(q.time, after.grid.t[1:])
    assert after.settings.other.runaway == {'lower': .1, 'upper': 4.7}
    assert np.min(q[:]) >= -1e-10 and np.max(q[:]) <= 1+1e-10
    assert np.max(np.abs(q[1]-q[0])) > 1e-3
    assert np.min(m[:]) >= -1e-10 and np.max(m[:]) > 0
    np.testing.assert_array_equal(q[:, :, :, 0], 0)
    np.testing.assert_array_equal(q[:, :, :, -1], 1)
    np.testing.assert_array_equal(m[:, :, :, -1], 0)
    before.close()
    after.close()

    ds = settings()
    ds.other.setRunawayProbability(.1, 4.7)
    ds.other.include('hottail/avalancheValue')
    out = runiface(ds, str(directory / 'value.h5'), quiet=True)
    np.testing.assert_array_equal(out.other.hottail.runawayProbability.time, out.grid.t[:])
    assert not hasattr(out.other.hottail, 'runawayTimeMoment')
    value = out.other.hottail.avalancheValue[:]
    pair = out.eqsys.f_hot.moment(value) + out.eqsys.n_re[:] * out.other.fluid.avalancheValueExternal[:]
    np.testing.assert_allclose(pair, 1, atol=1e-11, rtol=0)
    assert out.solver.leftResidual < 1e-5
    out.close()

    ds.solver.setAvalancheMode(Solver.MARGINAL, reservoir=Solver.LOSS)
    ds.eqsys.E_field.setPrescribedData(.12)
    out = runiface(ds, str(directory / 'threshold.h5'), quiet=True)
    star, slope = out.solver.criticalField, out.solver.growthRateDerivative
    np.testing.assert_allclose(out.eqsys.f_hot.moment(out.other.hottail.avalancheValue[:]),
                               1, atol=1e-11, rtol=0)
    assert slope > 0 and out.solver.leftResidual < 1e-5
    out.close()

    ds.other.clear()
    ds.solver.setAvalancheMode(Solver.FIXED_FIELD, reservoir=Solver.LOSS)
    rates = []
    step = .001 * star
    for sign in (-1, 1):
        ds.eqsys.E_field.setPrescribedData(star + sign * step)
        out = runiface(ds, str(directory / f'slope{sign}.h5'), quiet=True)
        rates.append(out.solver.growthRate)
        out.close()
    np.testing.assert_allclose(slope, (rates[1]-rates[0])/(2*step), rtol=1e-3)


def run(args=None):
    with tempfile.TemporaryDirectory() as folder:
        check(Path(folder))
    return True


if __name__ == '__main__':
    run()
