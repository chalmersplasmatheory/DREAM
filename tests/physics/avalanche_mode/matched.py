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


def settings(law=Runaways.AVALANCHE_MODE_FLUID_MATCHED):
    ds = DREAMSettings()
    ds.runawaygrid.setEnabled(False)
    ds.hottailgrid.setEnabled(False)
    ds.collisions.lnlambda = Collisions.LNLAMBDA_ENERGY_DEPENDENT
    ds.eqsys.n_i.addIon(name='D', Z=1, n=1e20, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED)
    ds.eqsys.T_cold.setPrescribedData(10)
    ds.eqsys.n_re.setInitialProfile(density=1e8)
    ds.eqsys.n_re.setAvalanche(law)
    ds.radialgrid.setType(Grid.TYPE_ANALYTIC_TOROIDAL)
    ds.radialgrid.setMajorRadius(2.)
    ds.radialgrid.setMinorRadius(.5)
    ds.radialgrid.setWallRadius(.5)
    ds.radialgrid.setNr(1)
    r = np.linspace(0, .5, 51)
    ds.radialgrid.setShaping(psi=np.pi*5/4*(r*r-.25), rpsi=r, GOverR0=5.)
    ds.solver.setType(Solver.NONLINEAR)
    ds.solver.tolerance.set(reltol=1e-10)
    ds.other.include('fluid/Eceff', 'fluid/GammaAva', 'fluid/pCrit', 'fluid/pStar')
    if law == Runaways.AVALANCHE_MODE_FLUID_MATCHED:
        ds.other.include('fluid/dGammaAva_dE', 'fluid/dGammaAva_dn')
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
    E0 = q.Eceff[0, 0]
    np.testing.assert_allclose(q.Eceff[:, 0], E0, rtol=1e-7)
    assert gamma[0] < 0 < gamma[1] < gamma[2]
    assert deriv[4] == 0
    np.testing.assert_allclose(gamma[:3], gamma[[6, 3, 5]], rtol=2e-6)
    np.testing.assert_allclose(deriv[:3], -deriv[[6, 3, 5]], rtol=2e-6)
    n = out.eqsys.n_re[:, 0]
    np.testing.assert_allclose(n[:-1]/n[1:], 1-dt*gamma, atol=1e-11, rtol=0)
    out.close()

    # The reported field must be the zero of the selected number rate.
    # This background has a distinct, higher FULL momentum threshold.
    old = settings(Runaways.AVALANCHE_MODE_FLUID)
    old.timestep.setTmax(dt*fields.size)
    old.timestep.setNt(fields.size)
    old.eqsys.E_field.setPrescribedData(
        efield=np.r_[fields[0], fields][:, None], times=dt*np.arange(fields.size+1))
    out = runiface(old, str(directory / 'standard.h5'), quiet=True)
    Ef = out.other.fluid.Eceff[-1, 0]
    assert 0 < E0 < Ef
    out.close()

    ds2 = settings()
    probe = np.array([.99*E0, E0, -E0, (E0+Ef)/2, 1.1*Ef])
    ds2.timestep.setTmax(dt*probe.size)
    ds2.timestep.setNt(probe.size)
    ds2.eqsys.E_field.setPrescribedData(
        efield=np.r_[probe[0], probe][:, None], times=dt*np.arange(probe.size+1))
    out = runiface(ds2, str(directory / 'threshold.h5'), quiet=True)
    q = out.other.fluid
    np.testing.assert_allclose(q.Eceff[:, 0], E0, rtol=1e-7)
    np.testing.assert_allclose(q.GammaAva[1:3, 0], 0, atol=1e-6)
    assert q.GammaAva[0, 0] < 0 < q.GammaAva[3, 0]
    assert np.all(np.isinf(q.pCrit[:4, 0])) and np.isfinite(q.pCrit[4, 0])
    np.testing.assert_allclose(q.pStar[:4, 0], q.pStar[0, 0], rtol=1e-7)
    out.close()

    # High fields can take pStar below the best validated range.
    scan = settings()
    strong = np.geomspace(2., 500., 12)
    scan.timestep.setTmax(dt*strong.size)
    scan.timestep.setNt(strong.size)
    scan.eqsys.E_field.setPrescribedData(
        efield=np.r_[strong[0], strong][:, None], times=dt*np.arange(strong.size+1))
    out = runiface(scan, str(directory / 'strong.h5'), quiet=True)
    q = out.other.fluid
    assert q.pStar[0, 0] > .06 > q.pStar[-1, 0] > 0
    assert np.all(np.diff(q.GammaAva[:, 0]) > 0)
    assert np.all(np.isfinite(q.dGammaAva_dE[:])) and np.all(q.dGammaAva_dE[:] > 0)
    assert np.all(np.isfinite(q.dGammaAva_dn[:]))
    out.close()

    # With no trapping, radial quadrature may yield fp just above one.
    ds.radialgrid.setType(Grid.TYPE_CYLINDRICAL)
    ds.radialgrid.setB0(5.)
    out = runiface(ds, str(directory / 'cylinder.h5'), quiet=True)
    assert np.all(np.isfinite(out.other.fluid.GammaAva[:]))
    assert np.all(out.other.fluid.Eceff[:] > 0)
    out.close()


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as work:
        check(Path(work))
    print('Matched source integration test passed.')
