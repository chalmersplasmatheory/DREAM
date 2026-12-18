"""Check local particle balance with explicit S_particle."""

import numpy as np

import dreamtests
import DREAM
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.HotElectronDistribution as FHot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.Solver as Solver
import DREAM.Settings.TransportSettings as Transport


N_FREE, N_RE0, T = 1e20, 1e18, 1000


def run(args):
    return run_n_re_transport(args) and run_f_re_transport(args) and run_frozen_transport(args) and run_tritium(args)


def baseSettings():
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
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=N_FREE)
    ds.eqsys.E_field.setPrescribedData(0)
    ds.eqsys.T_cold.setPrescribedData(T)
    ds.hottailgrid.setEnabled(True)
    ds.hottailgrid.setNxi(2)
    ds.hottailgrid.setNp(20)
    ds.hottailgrid.setPmax(0.3)
    ds.eqsys.f_hot.setInitialProfiles(n0=N_FREE-N_RE0, T0=T)
    ds.eqsys.f_hot.setParticleSource(FHot.PARTICLE_SOURCE_EXPLICIT)
    ds.runawaygrid.setEnabled(False)
    ds.eqsys.n_re.setInitialProfile(N_RE0)

    return ds


def checkBalance(ds, name, args, n_free=N_FREE):
    """
    Run the simulation and check that the local particle balance
    n_hot + n_re - n_free changes by at most a fraction 1e-8 of the
    largest change of n_re. Returns n_re, or None if the check fails.
    """
    outfile = f'output_particle_balance_{name}.h5' if args['save'] else None
    do = DREAM.runiface(ds, outfile, quiet=not args['verbose'])
    n_re = do.eqsys.n_re[:]
    balance = do.eqsys.f_hot.density() + n_re - n_free
    do.close()

    # A volume integral would hide compensating errors in adjacent cells.
    change = np.max(np.abs(n_re - n_re[0]))
    drift = np.max(np.abs(balance - balance[0]))
    relative_drift = drift / change if change > 0 else np.inf
    if not np.isfinite(relative_drift) or relative_drift > 1e-8:
        dreamtests.print_error(f'{name}: relative particle balance drift was {relative_drift:.3e}')
        return None

    return n_re


def run_n_re_transport(args):
    """
    Fluid transport of n_re.
    """
    ds = baseSettings()
    ds.eqsys.n_re.transport.prescribeAdvection(100)

    profiles = {}
    for name, scheme in [('centred', Runaways.AD_INTERP_CENTRED), ('upwind', Runaways.AD_INTERP_UPWIND)]:
        ds.eqsys.n_re.setAdvectionInterpolationMethod(scheme)
        n_re = checkBalance(ds, name, args)
        if n_re is None:
            return False
        profiles[name] = n_re[-1]

    if np.allclose(profiles['centred'], profiles['upwind']):
        dreamtests.print_error('Changing the radial interpolation did not change the n_re profile.')
        return False

    dreamtests.print_ok('Explicit S_particle conserves local density for centred and upwind n_re transport.')
    return True


def run_f_re_transport(args):
    """
    Kinetic transport of f_re, which is added to n_re automatically.
    """
    ds = baseSettings()
    ds.runawaygrid.setEnabled(True)
    ds.runawaygrid.setNxi(2)
    ds.runawaygrid.setNp(10)
    ds.runawaygrid.setPmax(10)
    ds.eqsys.f_re.transport.prescribeAdvection(100)

    if checkBalance(ds, 'f_re_transport', args) is None:
        return False

    dreamtests.print_ok('Explicit S_particle conserves local density with f_re transport.')
    return True


def run_frozen_transport(args):
    """
    Frozen current transport of f_hot and n_re. This needs a current, so the
    base settings (without an electric field) are not used.
    """
    n = 5e18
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
        dreamtests.print_error(f'frozen_transport: relative particle balance drift was {drift:.3e}')
        return False

    dreamtests.print_ok('Explicit S_particle conserves local density with frozen current transport.')
    return True


def run_tritium(args):
    """
    Kinetic tritium source. With prescribed ions, S_particle is minus the
    total beta decay rate, which is split between f_hot and n_re at the
    end of the hot-tail grid. S_particle must therefore be the same when
    the hot-tail grid ends below (p = 0.16) and above (p = 0.32) the
    endpoint of the beta decay spectrum (p = 0.27).
    """
    n_T = 1e20
    ds = baseSettings()
    ds.eqsys.n_i.addIon(name='T', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=n_T, tritium=True)
    ds.eqsys.f_hot.setInitialProfiles(n0=N_FREE+n_T-N_RE0, T0=T)
    ds.eqsys.n_re.setTritium(Runaways.TRITIUM_MODE_KINETIC)
    # S_particle is the small difference of n_free/dt terms, so a short time
    # step would give large round-off errors
    ds.timestep.setTmax(1)
    ds.timestep.setNt(1)

    S = {}
    for pmax in [0.16, 0.32]:
        ds.hottailgrid.setPmax(pmax)
        outfile = f'output_particle_balance_tritium_{pmax}.h5' if args['save'] else None
        do = DREAM.runiface(ds, outfile, quiet=not args['verbose'])
        S[pmax] = do.eqsys.S_particle[-1,:]
        do.close()

    Delta = np.max(np.abs(S[0.16] / S[0.32] - 1))
    if not np.isfinite(Delta) or Delta > 1e-6:
        dreamtests.print_error(f'tritium: S_particle depends on the end of the hot-tail grid. Delta = {Delta:.3e}')
        return False

    dreamtests.print_ok('Explicit S_particle counts the kinetic tritium source once.')
    return True
