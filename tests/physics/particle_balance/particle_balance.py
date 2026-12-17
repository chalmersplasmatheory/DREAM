"""Check local particle balance with fluid runaway transport, frozen current transport and explicit S_particle."""

import numpy as np

import dreamtests
import DREAM
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.HotElectronDistribution as FHot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.Solver as Solver
import DREAM.Settings.TransportSettings as Transport


def run_frozen(args):
    """
    Frozen current transport of f_hot and n_re. The explicit S_particle must
    include it, so that the local electron density is conserved.
    """
    n, T = 5e18, 1000
    def settings():
        ds = DREAM.DREAMSettings()
        ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_FULL
        ds.collisions.collfreq_type = Collisions.COLLFREQ_TYPE_PARTIALLY_SCREENED
        ds.radialgrid.setB0(5)
        ds.radialgrid.setNr(4)
        ds.radialgrid.setMinorRadius(0.22)
        ds.radialgrid.setWallRadius(0.22)
        ds.timestep.setTmax(0.02)
        ds.timestep.setNt(20)
        ds.solver.setType(Solver.NONLINEAR)
        ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)
        ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=n)
        ds.eqsys.E_field.setPrescribedData(0.09)
        ds.eqsys.T_cold.setPrescribedData(T)
        ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_NEGLECT)
        ds.hottailgrid.setNxi(6)
        ds.hottailgrid.setNp(50)
        ds.hottailgrid.setPmax(1)
        ds.eqsys.f_hot.setInitialProfiles(n0=n, T0=T)
        ds.eqsys.f_hot.setParticleSource(FHot.PARTICLE_SOURCE_EXPLICIT)
        ds.runawaygrid.setEnabled(False)
        return ds

    # Target: 98 % of the current without transport.
    do = DREAM.runiface(settings(), None, quiet=not args['verbose'])
    t, Ip = do.grid.t[:], do.eqsys.I_p[:, 0]
    do.close()

    ds = settings()
    for tr in (ds.eqsys.f_hot.transport, ds.eqsys.n_re.transport):
        tr.setFrozenCurrentMode(Transport.FROZEN_CURRENT_MODE_CONSTANT, Ip_presc=0.98*Ip, Ip_presc_t=t)
        tr.setBoundaryCondition(Transport.BC_F_0)
    outfile = 'output_particle_balance_frozen.h5' if args['save'] else None
    do = DREAM.runiface(ds, outfile, quiet=not args['verbose'])
    D_I = do.eqsys.D_I[:, 0]
    density = do.eqsys.f_hot.density()[:] + do.eqsys.n_re[:]
    do.close()

    if not np.any(D_I > 0):
        dreamtests.print_error('The frozen current transport was never active.')
        return False
    drift = np.max(np.abs(density - density[0])) / n
    if not np.isfinite(drift) or drift > 1e-8:
        dreamtests.print_error(f'frozen current relative particle balance drift was {drift:.3e}')
        return False

    return True


def run(args):
    ds = DREAM.DREAMSettings()
    ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_FULL
    ds.radialgrid.setB0(5)
    ds.radialgrid.setNr(10)
    ds.radialgrid.setMinorRadius(1)
    ds.radialgrid.setWallRadius(1)
    ds.timestep.setTmax(1e-3)
    ds.timestep.setNt(10)
    ds.solver.setType(Solver.LINEAR_IMPLICIT)
    ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)

    # Prescribed, fully ionized deuterium keeps n_free fixed at each radius.
    n_free, n_re0, T = 1e20, 1e18, 1000
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=n_free)
    ds.eqsys.E_field.setPrescribedData(0)
    ds.eqsys.T_cold.setPrescribedData(T)
    ds.hottailgrid.setEnabled(True)
    ds.hottailgrid.setNxi(2)
    ds.hottailgrid.setNp(20)
    ds.hottailgrid.setPmax(0.3)
    ds.eqsys.f_hot.setInitialProfiles(n0=n_free-n_re0, T0=T)
    ds.eqsys.f_hot.setParticleSource(FHot.PARTICLE_SOURCE_EXPLICIT)
    ds.runawaygrid.setEnabled(False)
    ds.eqsys.n_re.setInitialProfile(n_re0)
    ds.eqsys.n_re.transport.prescribeAdvection(100)

    profiles = {}
    for name, scheme in [('centred', Runaways.AD_INTERP_CENTRED), ('upwind', Runaways.AD_INTERP_UPWIND)]:
        ds.eqsys.n_re.setAdvectionInterpolationMethod(scheme)
        outfile = f'output_particle_balance_{name}.h5' if args['save'] else None
        do = DREAM.runiface(ds, outfile, quiet=not args['verbose'])
        n_re = do.eqsys.n_re[:]
        balance = do.eqsys.f_hot.density() + n_re - n_free
        do.close()
        profiles[name] = n_re[-1]

        # A volume integral would hide compensating errors in adjacent cells.
        change = np.max(np.abs(n_re - n_re[0]))
        drift = np.max(np.abs(balance - balance[0]))
        relative_drift = drift / change if change > 0 else np.inf
        if not np.isfinite(relative_drift) or relative_drift > 1e-8:
            dreamtests.print_error(f'{name} relative particle balance drift was {relative_drift:.3e}')
            return False

    if np.allclose(profiles['centred'], profiles['upwind']):
        dreamtests.print_error('Changing the radial interpolation did not change the n_re profile.')
        return False

    if not run_frozen(args):
        return False

    dreamtests.print_ok('Explicit S_particle conserves local density for centred and upwind n_re transport, and for frozen current transport.')
    return True
