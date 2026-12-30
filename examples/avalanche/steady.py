"""Stationary trace avalanche on one cylindrical surface.

Run with DREAM/py on PYTHONPATH. This small grid illustrates the interface.
Refine the momentum range and both coordinates before using rates in a study.
"""
import numpy as np
from DREAM import DREAMSettings, runiface
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.HotElectronDistribution as Hot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.Solver as Solver


def settings():
    ds = DREAMSettings()
    ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_SUPERTHERMAL
    ds.collisions.collfreq_type = Collisions.COLLFREQ_TYPE_PARTIALLY_SCREENED
    ds.collisions.lnlambda = Collisions.LNLAMBDA_ENERGY_DEPENDENT
    ds.eqsys.E_field.setPrescribedData(0.65)
    ds.eqsys.T_cold.setPrescribedData(10)
    ds.eqsys.n_i.addIon(name='D', Z=1, n=1e19, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED)
    ds.eqsys.n_i.addIon(name='Ar', Z=18, n=5e18, iontype=Ions.IONS_PRESCRIBED_NEUTRAL)

    ds.radialgrid.setB0(3)
    ds.radialgrid.setMinorRadius(0.1)
    ds.radialgrid.setWallRadius(0.1)
    ds.radialgrid.setNr(1)
    ds.runawaygrid.setEnabled(False)
    pf = np.r_[np.linspace(0, 2, 41), 2 + 126*np.linspace(0, 1, 61)[1:]**2]
    xf = 1 - 2*np.linspace(1, 0, 51)**1.5
    ds.hottailgrid.setCustomGrid(p_f=pf, xi_f=xf)
    ds.eqsys.f_hot.setInitialValue(
        f=np.zeros((1, xf.size-1, pf.size-1)), r=np.array([0.05]),
        p=(pf[1:]+pf[:-1])/2, xi=(xf[1:]+xf[:-1])/2
    )
    ds.eqsys.f_hot.setAdvectionInterpolationMethod(ad_int=Hot.AD_INTERP_TCDF)
    ds.eqsys.f_hot.setBoundaryCondition(Hot.BC_F_0)
    ds.eqsys.f_hot.setSynchrotronMode(True)
    ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_BOLTZMANN, pCutAvalanche=0.1)
    ds.eqsys.n_re.setDreicer(Runaways.DREICER_RATE_DISABLED)
    ds.eqsys.n_re.setInitialProfile(density=0)

    ds.solver.setAvalancheMode(Solver.FIXED_FIELD, reservoir=Solver.EXTERNAL_RP)
    ds.solver.tolerance.set(reltol=1e-8)
    ds.other.include('hottail/C_boltz')
    return ds


if __name__ == '__main__':
    ds = settings()
    out = runiface(ds, 'mode.h5')
    print(f'Growth rate {out.solver.growthRate:.7g} /s')
    print('Normalized density', out.eqsys.f_hot.density() + out.eqsys.n_re[:])
