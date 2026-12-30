"""Coarse neon quenches with stalled TCDF and strongly clipped fluid updates."""
import numpy as np
from scipy.constants import mu_0

import dreamtests
from DREAM import DREAMSettings, runiface
from DREAM.Settings import CollisionHandler as C, Solver as S, RadialGrid as RG
from DREAM.Settings.Equations import ColdElectronTemperature as T, ElectricField as E
from DREAM.Settings.Equations import HotElectronDistribution as H, IonSpecies as I, RunawayElectrons as R


def settings(nr=1, nt=10, k=24, nxi=16):
    ds = DREAMSettings()
    ds.radialgrid.setNr(nr)
    ds.radialgrid.setMinorRadius(.5)
    ds.radialgrid.setWallRadius(.55)
    ds.radialgrid.setType(RG.TYPE_ANALYTIC_TOROIDAL)
    ds.radialgrid.setMajorRadius(1.65)
    r = np.linspace(0, .5, 41)
    ds.radialgrid.setShaping(psi=mu_0*8e5*.5*((r/.5)**2-1), rpsi=r, GOverR0=2.5,
                             kappa=1.3, delta=0., Delta=0.)

    ds.runawaygrid.setEnabled(False)
    ds.hottailgrid.setEnabled(True)
    p = np.r_[np.linspace(0, .8, k+1), np.geomspace(.8, 12., k+1)[1:]]
    ds.hottailgrid.setCustomGrid(p_f=p, xi_f=1-2*np.linspace(1., 0., nxi+1)**1.5)
    ds.hottailgrid.setTrappedPassingBoundaryLayers(boundaryLayerWidth=.002)
    ds.eqsys.f_hot.setInitialValue(f=np.zeros((1, 2, 2)), r=[.25], p=[0., 12.], xi=[-1., 1.])
    ds.eqsys.f_hot.enableIonJacobian(False)
    ds.eqsys.f_hot.setBoundaryCondition(H.BC_F_0)
    ds.eqsys.f_hot.setAdvectionInterpolationMethod(
        ad_int_p1=H.AD_INTERP_TCDF, ad_int_p2=H.AD_INTERP_TCDF, ad_jac=H.AD_INTERP_JACOBIAN_FULL
    )
    ds.collisions.collfreq_type = C.COLLFREQ_TYPE_PARTIALLY_SCREENED
    ds.collisions.lnlambda = C.LNLAMBDA_ENERGY_DEPENDENT
    ds.collisions.collfreq_mode = C.COLLFREQ_MODE_SUPERTHERMAL
    ds.eqsys.n_i.addIon('D', Z=1, isotope=2, n=5e19, T=2000., iontype=I.IONS_DYNAMIC_FULLY_IONIZED)
    ds.eqsys.n_i.addIon('Ne', Z=10, n=4e19, T=1., iontype=I.IONS_DYNAMIC_NEUTRAL)
    ds.eqsys.n_i.setIonization(I.IONIZATION_MODE_FLUID)
    ds.eqsys.n_re.setDreicer(R.DREICER_RATE_DISABLED)
    ds.eqsys.n_re.setAvalanche(R.AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI, pCutAvalanche=.15)
    ds.eqsys.n_re.setInitialProfile(1e13)
    ds.eqsys.T_cold.setType(T.TYPE_SELFCONSISTENT)
    ds.eqsys.T_cold.setInitialProfile(2000.)
    ds.eqsys.E_field.setType(E.TYPE_SELFCONSISTENT)
    ds.eqsys.E_field.setBoundaryCondition(E.BC_TYPE_PRESCRIBED, V_loop_wall_R0=0.)
    if nr == 1:
        ds.eqsys.j_ohm.setInitialProfile(1e6)
    else:
        radius = np.linspace(0, .5, 20)
        ds.eqsys.j_ohm.setInitialProfile(1e6*(1-.35*(radius/.5)**2), radius=radius)
    ds.solver.setType(S.NONLINEAR)
    ds.solver.setLinearSolver(S.LINEAR_SOLVER_LU)
    ds.solver.tolerance.set(reltol=2e-7)
    ds.solver.tolerance.set('f_hot', abstol=1e-4, reltol=1e-8)
    ds.solver.tolerance.set('n_hot', abstol=1e-2, reltol=1e-7)
    ds.solver.tolerance.set('j_hot', abstol=1e-10, reltol=1e-7)
    ds.timestep.setTmax(200e-6)
    ds.timestep.setNt(nt)
    return ds


def check(args, nr, nt, k, nxi):
    ds = settings(nr, nt, k, nxi)
    if ds.solver.robustmode:
        dreamtests.print_error('Robust mode must be opt-in.')
        return False

    ds.solver.setRobustMode()
    data = ds.solver.todict()
    restored = S.Solver()
    restored.fromdict(data)
    if not restored.robustmode:
        dreamtests.print_error('Failed to round-trip the recovery setting.')
        return False
    data.pop('robustmode')
    restored.fromdict(data)
    if restored.robustmode:
        dreamtests.print_error('Settings from older versions must default to off.')
        return False

    result = runiface(ds, quiet=not args['verbose'])
    try:
        # Some solver builds converge directly. Do not prescribe an iteration count.
        counts = result.solver.kineticrecovery
        iterations = result.solver.iterations
        if (counts.size != nt or np.any(counts < 0)
                or np.any((counts > 0) & (iterations < 50 + counts))
                or not np.all(result.solver.convergence_residual)
                or not np.isclose(result.grid.t[-1], 200e-6)
                or not np.all(np.isfinite(result.eqsys.f_hot[:]))):
            dreamtests.print_error('Invalid recovery statistics or kinetic solution.')
            return False
        dreamtests.print_ok(f'Neon quench reached 200 microseconds (nr={nr}, regularized updates={counts.sum()}).')
        return True
    finally:
        result.close()


def check_fluid(args):
    ds = settings(nr=3, nt=5, k=9, nxi=9)
    ds.hottailgrid.setEnabled(False)
    ds.solver.setRobustMode()
    result = runiface(ds, quiet=not args['verbose'])
    try:
        counts = result.solver.continuationiterations.flatten()
        iterations = result.solver.iterations.flatten()
        # A clipped startup must still be corrected at the physical dt.
        if (counts.size != 5 or counts[0] != 12
                or np.any((counts != 0) & (counts != 12))
                or np.any(counts >= iterations)
                or np.any(result.solver.kineticrecovery)
                or not np.all(result.solver.convergence_residual)
                or not np.allclose(result.grid.t[:].flatten(), np.linspace(0, 200e-6, 6), rtol=0, atol=1e-15)
                or not np.all(result.eqsys.T_cold[:] > 0)
                or not np.allclose(result.eqsys.N_i.data[:], result.eqsys.N_i.data[0], rtol=1e-8)):
            dreamtests.print_error('Invalid continuation statistics, time grid or fluid state.')
            return False
        dreamtests.print_ok('Ion and energy continuation recovered the clipped fluid quench.')
        return True
    finally:
        result.close()


def run(args):
    return check_fluid(args) and check(args, 1, 10, 24, 16) and check(args, 2, 14, 10, 8)
