"""Small integration test of the matched avalanche source. Run with DREAM/py on PYTHONPATH."""
from pathlib import Path
import tempfile
import numpy as np
from DREAM import DREAMSettings, runiface
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.RadialGrid as Grid
import DREAM.Settings.Solver as Solver
from DREAM.Settings.Equations.EquationException import EquationException


def settings():
    ds = DREAMSettings()
    ds.runawaygrid.setEnabled(False)
    ds.hottailgrid.setEnabled(False)
    ds.collisions.lnlambda = Collisions.LNLAMBDA_ENERGY_DEPENDENT
    ds.eqsys.n_i.addIon(name='D', Z=1, n=1e20, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED)
    ds.eqsys.T_cold.setPrescribedData(10)
    ds.eqsys.n_re.setInitialProfile(density=1e8)
    ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_FLUID_MATCHED)
    ds.radialgrid.setType(Grid.TYPE_ANALYTIC_TOROIDAL)
    ds.radialgrid.setMajorRadius(2.)
    ds.radialgrid.setMinorRadius(.5)
    ds.radialgrid.setWallRadius(.5)
    ds.radialgrid.setNr(1)
    r = np.linspace(0, .5, 51)
    ds.radialgrid.setShaping(psi=np.pi*5/4*(r*r-.25), rpsi=r, GOverR0=5.)
    ds.solver.setType(Solver.NONLINEAR)
    ds.solver.tolerance.set(reltol=1e-10)
    ds.other.include('fluid/Eava', 'fluid/Eceff', 'fluid/GammaAva',
                     'fluid/dGammaAva_dE', 'fluid/dGammaAva_dn')
    return ds


def check(directory):
    ds = settings()
    ds.collisions.lnlambda = Collisions.LNLAMBDA_THERMAL
    try:
        ds.eqsys.n_re.verifySettings()
    except EquationException as e:
        assert 'FLUID_MATCHED' in str(e)
    else:
        raise AssertionError('Expected the unsupported Coulomb logarithm to be rejected.')

    ds = settings()
    fields = np.array([.03, .4, 2., -.4, 0., -2., -.03, .03])
    dt = 1e-6
    ds.timestep.setTmax(dt*fields.size)
    ds.timestep.setNt(fields.size)
    ds.eqsys.E_field.setPrescribedData(
        efield=np.r_[fields[0], fields][:, None], times=dt*np.arange(fields.size+1))
    out = runiface(ds, str(directory / 'matched.h5'), quiet=True)
    assert out.settings.eqsys.n_re.avalanche == Runaways.AVALANCHE_MODE_FLUID_MATCHED
    q = out.other.fluid
    gamma = q.GammaAva[:, 0]
    deriv = q.dGammaAva_dE[:, 0]
    assert np.all(np.isfinite(q.dGammaAva_dn[:]))
    assert np.all(q.Eava[:] < q.Eceff[:])
    np.testing.assert_allclose(q.Eava[:, 0], q.Eava[0, 0], rtol=1e-7)
    assert gamma[0] < 0 < gamma[1] < gamma[2]
    assert deriv[4] == 0
    np.testing.assert_allclose(gamma[:3], gamma[[6, 3, 5]], rtol=2e-6)
    np.testing.assert_allclose(deriv[:3], -deriv[[6, 3, 5]], rtol=2e-6)
    n = out.eqsys.n_re[:, 0]
    np.testing.assert_allclose(n[:-1]/n[1:], 1-dt*gamma, atol=1e-11, rtol=0)
    out.close()

    # With no trapping, radial quadrature may yield fp just above one.
    ds.radialgrid.setType(Grid.TYPE_CYLINDRICAL)
    ds.radialgrid.setB0(5.)
    out = runiface(ds, str(directory / 'cylinder.h5'), quiet=True)
    assert np.all(np.isfinite(out.other.fluid.GammaAva[:]))
    assert np.all(out.other.fluid.Eava[:] > 0)
    out.close()


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as work:
        check(Path(work))
    print('Matched source integration test passed.')
