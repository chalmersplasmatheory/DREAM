"""Cold conductivity in a frozen, nonequilibrium D-Ne-Ar mixture."""
import numpy as np
from DREAM import DREAMSettings, runiface, Formulas
import DREAM.Settings.Equations.HotElectronDistribution as H
import DREAM.Settings.Equations.OhmicCurrent as J
import DREAM.Settings.CollisionHandler as C
import DREAM.Settings.Equations.IonSpecies as Ions


def settings(mode, tail, bulk=J.BULK_LNLAMBDA_INHERIT, screen=C.COLLFREQ_TYPE_PARTIALLY_SCREENED,
             field=5.0, temp=20., shaped=True):
    ds = DREAMSettings()
    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)
    ds.radialgrid.setMinorRadius(1.)
    ds.radialgrid.setWallRadius(1.1)
    ds.radialgrid.setNr(3)
    if shaped:
        ds.radialgrid.setMajorRadius(3.2)
        r = np.linspace(0, 1, 21)
        ds.radialgrid.setShaping(psi=0.1*r*r, rpsi=r, kappa=1.6, delta=0.25, GOverR0=3.0)
    else:
        ds.radialgrid.setB0(3.)
    ds.eqsys.E_field.setPrescribedData(field)
    ds.eqsys.T_cold.setPrescribedData(temp)
    for name, z, charge, density in [('D', 1, 1, 1.e20), ('Ne', 10, 0, 2.e19), ('Ar', 18, 2, 1.e19)]:
        ds.eqsys.n_i.addIon(name=name, Z=z, Z0=charge, iontype=Ions.IONS_PRESCRIBED, n=density)
    ds.collisions.lnlambda = tail
    ds.collisions.collfreq_type = screen
    ds.eqsys.j_ohm.setConductivityMode(mode)
    ds.eqsys.j_ohm.setBulkCoulombLog(bulk)
    ds.other.include('fluid/conductivity', 'fluid/Ecfree')
    ds.timestep.setTmax(1.e-6)
    ds.timestep.setNt(2)
    return ds


def evaluate(*args, **kwargs):
    ds = settings(*args, **kwargs)
    do = runiface(ds, quiet=True)
    sigma = do.other.fluid.conductivity[-1, :].copy()
    ec = do.other.fluid.Ecfree[-1, :].copy()
    do.close()
    assert np.all(np.isfinite(sigma) & (sigma > 0))
    return sigma, ec


def resolved(shaped, corrected):
    # The field is prescribed, so the two runs should evolve the same f_hot.
    mode = J.CONDUCTIVITY_MODE_RESPONSE_REDL if corrected else J.CONDUCTIVITY_MODE_SAUTER_COLLISIONAL
    log = C.LNLAMBDA_THERMAL if corrected else J.BULK_LNLAMBDA_INHERIT
    ds = settings(mode, C.LNLAMBDA_ENERGY_DEPENDENT, log, field=1.e-3, shaped=shaped)
    ds.collisions.collfreq_mode = C.COLLFREQ_MODE_FULL
    ds.hottailgrid.setEnabled(True)
    ds.hottailgrid.setNp(80)
    ds.hottailgrid.setPmax(8.*Formulas.getNormalizedThermalSpeed(20.))
    if shaped:
        ds.hottailgrid.setTrappedPassingBoundaryLayerGrid(dxiMax=.05, boundaryLayerWidth=1.e-4)
    else:
        ds.hottailgrid.setNxi(24)
    ds.eqsys.f_hot.setInitialProfiles(n0=1.2e20, T0=20.)
    ds.eqsys.f_hot.setBoundaryCondition(H.BC_F_0)
    ds.eqsys.j_ohm.setCorrectedConductivity(J.CORRECTED_CONDUCTIVITY_RESPONSE if corrected else False)
    if corrected:
        ds.other.include('fluid/conductivityRepresented')
    ds.timestep.setTmax(8.e-6)
    ds.timestep.setNt(6)
    do = runiface(ds, quiet=True)
    try:
        # j_ohm+j_hot contains the whole distribution moment and any correction.
        B = np.sqrt(do.grid.FSA_BOverBmin2)
        sigma = (do.eqsys.j_ohm[-1, :]+do.eqsys.j_hot[-1, :])*B/do.eqsys.E_field[-1, :]
        target = do.other.fluid.conductivity[-1, :].copy()
        predicted = do.other.fluid.conductivityRepresented[-1, :].copy() if corrected else None
        return sigma, target, predicted
    finally:
        do.close()


def run(args):
    thermal, energy = C.LNLAMBDA_THERMAL, C.LNLAMBDA_ENERGY_DEPENDENT
    point = C.COLLFREQ_TYPE_COMPLETELY_SCREENED
    mode = J.CONDUCTIVITY_MODE_RESPONSE_REDL
    base, _ = evaluate(J.CONDUCTIVITY_MODE_SAUTER_COLLISIONAL, thermal, screen=point)
    reference, _ = evaluate(mode, thermal, screen=point)
    np.testing.assert_allclose(reference, base, rtol=2.e-10)
    screened, ec_thermal = evaluate(mode, thermal)
    separate, ec_energy = evaluate(mode, energy, thermal)
    inherited, ec_again = evaluate(mode, energy)
    np.testing.assert_allclose(separate, screened, rtol=2.e-10)
    np.testing.assert_allclose(ec_energy, ec_again, rtol=2.e-12)
    assert np.all(screened < base) and np.all(inherited < separate)
    assert np.all(ec_energy > ec_thermal)
    reverse, _ = evaluate(mode, energy, thermal, field=-5.)
    np.testing.assert_allclose(reverse, separate, rtol=2.e-10)
    for shaped in (False, True):
        raw, _, _ = resolved(shaped, False)
        corrected, target, predicted = resolved(shaped, True)
        np.testing.assert_allclose(predicted, raw, rtol=0.015)
        np.testing.assert_allclose(corrected, raw+target-predicted, rtol=1.e-7)
        np.testing.assert_allclose(corrected, target, rtol=0.01)
    return True


if __name__ == '__main__':
    run({})
