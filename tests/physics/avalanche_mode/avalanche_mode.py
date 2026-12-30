"""Stationary output and branch regression on a small cylindrical grid."""
from pathlib import Path
import tempfile
import sys
import numpy as np
from DREAM import DREAMOutput, DREAMSettings, runiface
from DREAM.DREAMException import DREAMException
import DREAM.Settings.Solver as Solver

sys.path.append(str(Path(__file__).resolve().parents[3] / 'examples' / 'avalanche'))
from steady import settings


def check(directory):
    ds = settings()
    assert 'timestep' not in ds.todict()
    file = str(directory / 'growth.h5')
    out = runiface(ds, file, quiet=True)
    assert out.solver.converged
    assert out.solver.residual < 1e-8
    assert out.solver.shapeChange < 1e-8
    np.testing.assert_allclose(out.solver.growthRate, 16.208965, rtol=2e-5)
    assert 0 < out.solver.meanParallelVelocity() < 3e8
    assert out.settings.solver.type == Solver.AVALANCHE
    assert out.settings.solver.reservoir == Solver.EXTERNAL_RP
    assert not DREAMSettings(out.settings).init.get('fromfile')
    np.testing.assert_allclose(out.eqsys.f_hot.density() + out.eqsys.n_re[:], 1., atol=1e-12)
    np.testing.assert_array_equal(out.grid.otherTimeIndex, [0])
    q = out.other.hottail.C_boltz
    assert q.data.shape == out.eqsys.f_hot.data.shape == (1, 1, 50, 100)
    np.testing.assert_array_equal(q.time, out.grid.t[:])
    assert np.max(q[:]) > 0
    out.close()

    out = DREAMOutput(file, lazy=False, loadsettings=False)
    assert out.solver.converged and out.eqsys.f_hot.density().shape == (1, 1)
    out.close()
    try:
        ds.fromOutput(file)
    except DREAMException:
        pass
    else:
        raise AssertionError('Physical restart from a normalized mode was accepted.')

    ds.solver.setAvalancheMode(Solver.MARGINAL, reservoir=Solver.LOSS)
    ds.eqsys.E_field.setPrescribedData(0.12)
    out = runiface(ds, str(directory / 'marginal.h5'), quiet=True)
    star = out.solver.criticalField
    marginal = out.eqsys.f_hot[-1].copy()
    assert out.solver.growthRate == 0
    assert star == out.eqsys.E_field[0, 0]
    assert not hasattr(out.eqsys, 'n_re')
    np.testing.assert_allclose(star, 0.12354854, rtol=2e-5)
    np.testing.assert_allclose(out.eqsys.f_hot.density(), 1., atol=1e-12)
    out.close()

    ds.solver.setAvalancheMode(Solver.FIXED_FIELD, reservoir=Solver.LOSS)
    for sign in (-1, 1):
        ds.eqsys.E_field.setPrescribedData(star * (1 + sign * .1))
        out = runiface(ds, str(directory / f'signed{sign}.h5'), quiet=True)
        assert out.solver.converged and sign * out.solver.growthRate > 0
        if sign < 0:
            decaying = out.eqsys.f_hot[-1].copy()
        out.close()

    # Start a new stationary solve on the same grid. The seed fixes only
    # the shape, never the physical density or the marginal field.
    ds.solver.setAvalancheMode(Solver.MARGINAL, reservoir=Solver.LOSS)
    init = ds.eqsys.f_hot.init
    for name, seed, guess, limit in (
        ('decay', decaying, 0.12, 100),
        ('rescaled', 1e4*marginal, star, 2),
    ):
        ds.eqsys.f_hot.setInitialValue(f=seed, r=init['r'], p=init['p'], xi=init['xi'])
        ds.eqsys.E_field.setPrescribedData(guess)
        ds.solver.setMaxIterations(limit)
        out = runiface(ds, str(directory / f'warm-{name}.h5'), quiet=True)
        assert out.solver.converged and 0 < out.solver.iterations <= limit
        assert out.solver.growthRate == 0 and out.solver.residual < 1e-8
        np.testing.assert_allclose(out.solver.criticalField, star, rtol=1e-7)
        np.testing.assert_allclose(out.eqsys.f_hot.density(), 1., rtol=0, atol=1e-12)
        out.close()


def run(args=None):
    with tempfile.TemporaryDirectory() as folder:
        check(Path(folder))
    return True


if __name__ == '__main__':
    run()
