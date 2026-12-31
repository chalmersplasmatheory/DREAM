# ADAPTIVE TIME STEPPER TEST
#
# This test evolves a simple equation system a few steps in time using both the
# constant time stepper, as well as with the adaptive time stepper (but with a
# constant time step). If the results are not exactly the same, this indicates
# a problem with the adaptive time stepper.
#
# The error control of the adaptive time stepper is tested on the exponential
# growth of a runaway avalanche, dn_re/dt = Gamma*n_re, with constant Gamma.
# For backward Euler, the difference between one full step and two half steps
# is (Gamma*dt)^2/4 relative to n_re, so each accepted step can be compared
# with the tolerance.
#
# The diagnostics saved under 'other' must be evaluated for the solution which
# is kept after a checked step, with both solvers.
#
# A rejected check must leave no trace: the first accepted interval after it
# must agree with a fresh simulation which takes that interval directly.
#
# The material ablated from a moving pellet shard must be deposited in the
# plasma also when the solution after the half steps is kept.

import h5py
import matplotlib.pyplot as plt
import numpy as np
import pathlib
import scipy.constants
import sys
import tempfile

import dreamtests

import DREAM
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Solver as Solver
import DREAM.Settings.TimeStepper as TimeStepper
import DREAM.Settings.Equations.HotElectronDistribution as FHot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways


def genSettings(adaptive=False):
    """
    Generate the baseline DREAMSettings object.
    """
    ds = DREAM.DREAMSettings()

    a    = 0.5
    B0   = 5
    E    = 10
    Nr   = 1
    Np   = 50
    Nt   = 5
    Nxi  = 3
    pMax = 0.1
    tMax = 1e-3
    T    = 50

    ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_FULL

    ds.radialgrid.setB0(B0)
    ds.radialgrid.setNr(Nr)
    ds.radialgrid.setMinorRadius(a)
    ds.radialgrid.setWallRadius(a)

    ds.timestep.setTmax(tMax)

    if adaptive:
        ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
        ds.timestep.setDt(tMax / Nt)
        ds.timestep.setConstantStep(True)
        # The solution of the full step equals that of the constant stepper
        ds.timestep.setAccept(TimeStepper.ACCEPT_FULL_STEP)
    else:
        ds.timestep.setType(TimeStepper.TYPE_CONSTANT)
        ds.timestep.setNt(Nt)

    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=1e20)
    ds.eqsys.E_field.setPrescribedData(E)
    ds.eqsys.T_cold.setPrescribedData(T)

    ds.hottailgrid.setEnabled(True)
    ds.hottailgrid.setNxi(Nxi)
    ds.hottailgrid.setNp(Np)
    ds.hottailgrid.setPmax(pMax)

    ds.runawaygrid.setEnabled(False)
    
    nfree_initial, rn0 = ds.eqsys.n_i.getFreeElectronDensity()
    ds.eqsys.f_hot.setInitialProfiles(rn0=rn0, n0=nfree_initial, rT0=0, T0=T)
    ds.eqsys.f_hot.setBoundaryCondition(bc=FHot.BC_F_0)
    ds.eqsys.f_hot.setParticleSource(particleSource=FHot.PARTICLE_SOURCE_IMPLICIT)

    ds.solver.setType(Solver.LINEAR_IMPLICIT)
    ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)

    return ds


def genSettingsAvalanche(tMax, reltol, checkevery=0, dtmax=None, minsavedt=0, accept=TimeStepper.ACCEPT_FULL_STEP, E=1.0, solver=Solver.LINEAR_IMPLICIT):
    """
    Generate settings for an exponentially growing runaway density, with the
    time step controlled by the error in n_re only.
    """
    ds = DREAM.DREAMSettings()

    ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_ULTRA_RELATIVISTIC

    ds.radialgrid.setB0(5)
    ds.radialgrid.setNr(1)
    ds.radialgrid.setMinorRadius(0.5)
    ds.radialgrid.setWallRadius(0.5)

    ds.eqsys.E_field.setPrescribedData(E)
    ds.eqsys.T_cold.setPrescribedData(10)
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=5e19)
    ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_FLUID)
    ds.eqsys.n_re.setInitialProfile(1e10)

    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)

    ds.solver.setType(solver)
    ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)

    ds.other.include('fluid/GammaAva')

    ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
    ds.timestep.setTmax(tMax)
    ds.timestep.setDt(tMax / 100)
    ds.timestep.setCheckInterval(checkevery)
    if dtmax is not None:
        ds.timestep.setDtMax(dtmax)
    ds.timestep.setMinSaveTimestep(minsavedt)
    ds.timestep.setAccept(accept)

    # Only the error in n_re controls the time step
    ds.timestep.tolerance.disable()
    ds.timestep.tolerance.set('n_re', reltol=reltol)

    return ds


def runErrorControl(quiet=True):
    """
    Check that the adaptive time stepper reaches the final time, keeps the
    error of each accepted step within the tolerance without taking needlessly
    short steps, also reaches the final time with consistent steps when not
    every step is checked ('checkevery'), and respects 'dtmax', 'minsavedt'
    and 'accept'.
    The extrapolated solution is checked on both growth and decay (where the
    extrapolation is limited to keep n_re positive).
    """
    GAMMA_TMAX = 10     # Growth over the simulation, Gamma*tMax
    RELTOL = 1e-3
    success = True

    # Gamma is constant, so take it from a short run
    do = DREAM.runiface(genSettingsAvalanche(1e-3, RELTOL), quiet=quiet)
    tMax = GAMMA_TMAX / do.other.fluid.GammaAva[0,0]

    cases = [
        ('checkevery=0', dict(checkevery=0)),
        ('checkevery=2', dict(checkevery=2)),
        ('dtmax', dict(checkevery=0, dtmax=tMax/400))
    ]

    saved = {}
    for name, kw in cases:
        do = DREAM.runiface(genSettingsAvalanche(tMax, RELTOL, **kw), quiet=quiet)

        t = do.grid.t[:]
        n = do.eqsys.n_re[:,0]
        Gamma = do.other.fluid.GammaAva[:,0]
        dt = np.diff(t)
        saved[name] = (t, n)

        if not np.isclose(t[-1], tMax, rtol=1e-12, atol=0) or np.any(dt <= 0):
            dreamtests.print_error("{}: did not reach tmax with positive time steps. t[-1]/tmax = {:.12f}, min(dt) = {:.3e}".format(name, t[-1]/tMax, np.amin(dt)))
            success = False
            continue

        # Each saved step must follow from the previous saved step
        # with a backward Euler step of length dt
        eps_be = np.amax(np.abs(n[1:]*(1 - Gamma*dt) / n[:-1] - 1))
        if eps_be > 1e-8:
            dreamtests.print_error("{}: n_re does not follow from the previous saved step. eps = {:.3e}".format(name, eps_be))
            success = False

        if name == 'dtmax':
            if np.amax(dt) > kw['dtmax']*(1+1e-10):
                dreamtests.print_error("{}: time step larger than dtmax. max(dt)/dtmax = {:.6f}".format(name, np.amax(dt)/kw['dtmax']))
                success = False
            continue

        # Estimated error of each accepted step, relative to the tolerance
        # (the last step may be shortened to reach tmax)
        err = (Gamma*dt)**2 / 4 / RELTOL
        if name == 'checkevery=0':
            if np.amax(err) > 1.05:
                dreamtests.print_error("{}: accepted step with too large error. max(err/tol) = {:.3f}".format(name, np.amax(err)))
                success = False
        # On this smooth problem the PI controller settles where
        # 0.9 * err^(0.2-0.35) = 1, i.e. err/tol = 0.9^(1/0.15) = 0.50
        if np.mean(err[:-1]) < 0.4:
            dreamtests.print_error("{}: time steps much shorter than the tolerance allows. mean(err/tol) = {:.3f} over {} steps".format(name, np.mean(err[:-1]), dt.size))
            success = False

    # Time steps limited by dtmax which do not add up to tmax exactly: the
    # last interval must end at tmax, without a last interval which is only
    # a round-off error long
    for tMaxR, nint in [(1e-2, 25), (1e-5, 7)]:
        ds = genSettingsAvalanche(tMaxR, RELTOL, dtmax=tMaxR/nint)
        ds.timestep.setDt(tMaxR/nint)
        ds.timestep.tolerance.set('n_re', abstol=1e30, reltol=RELTOL)  # Error control inactive
        do = DREAM.runiface(ds, quiet=quiet)
        t = do.grid.t[:]
        if t[-1] != tMaxR or t.size != nint+1:
            dreamtests.print_error("dtmax = tmax/{}: did not reach tmax in {} intervals. t[-1]/tmax - 1 = {:.3e}, {} intervals".format(nint, nint, t[-1]/tMaxR-1, t.size-1))
            success = False

    # Saving fewer steps must not change the solution
    minsavedt = tMax/20
    do = DREAM.runiface(genSettingsAvalanche(tMax, RELTOL, minsavedt=minsavedt), quiet=quiet)
    t, n = do.grid.t[:], do.eqsys.n_re[:,0]
    t0, n0 = saved['checkevery=0']
    dt = np.diff(t)
    idx = np.searchsorted(t0, t)
    if not np.isclose(t[-1], tMax, rtol=1e-12, atol=0):
        dreamtests.print_error("minsavedt: last saved time is not tmax. t[-1]/tmax = {:.12f}".format(t[-1]/tMax))
        success = False
    elif np.any(dt[:-1] < minsavedt) or t.size >= t0.size:
        dreamtests.print_error("minsavedt: saved steps closer than minsavedt. min(dt)/minsavedt = {:.3f}, {} of {} steps saved".format(np.amin(dt[:-1])/minsavedt, t.size, t0.size))
        success = False
    elif np.any(idx >= t0.size) or np.any(t0[np.minimum(idx, t0.size-1)] != t) or np.any(n0[idx] != n):
        dreamtests.print_error("minsavedt: the saved solution differs from the one with all steps saved.")
        success = False

    # Keeping the solution of the two half steps: each saved step follows
    # from the previous one with two backward Euler steps of length dt/2,
    # and the error is smaller than when keeping the full step
    do = DREAM.runiface(genSettingsAvalanche(tMax, RELTOL, accept=TimeStepper.ACCEPT_HALF_STEPS), quiet=quiet)
    t, n = do.grid.t[:], do.eqsys.n_re[:,0]
    Gamma = do.other.fluid.GammaAva[:,0]
    dt = np.diff(t)
    eps_half = np.amax(np.abs(n[1:]*(1 - Gamma*dt/2)**2 / n[:-1] - 1))
    t0, n0 = saved['checkevery=0']
    G = Gamma[0]
    err_full = abs(np.log(n0[-1]/(n0[0]*np.exp(G*t0[-1]))))
    err_half = abs(np.log(n[-1]/(n[0]*np.exp(G*t[-1]))))
    if eps_half > 1e-7:
        dreamtests.print_error("accept half steps: n_re does not follow from the previous saved step with two half steps. eps = {:.3e}".format(eps_half))
        success = False
    elif err_half > 0.6*err_full:
        dreamtests.print_error("accept half steps: error not reduced. log error {:.3e} (half steps) vs {:.3e} (full step)".format(err_half, err_full))
        success = False

    # Extrapolated solution: each saved step follows from the previous one
    # with the extrapolated amplification factor, and the error is much
    # smaller than when keeping the full step (second order). The equation
    # is linear, so that the non-linear solver gives the same steps (its
    # full step starts from the solution of the two half steps).
    for sname, stype in [('linear', Solver.LINEAR_IMPLICIT), ('non-linear', Solver.NONLINEAR)]:
        do = DREAM.runiface(genSettingsAvalanche(tMax, RELTOL, accept=TimeStepper.ACCEPT_EXTRAPOLATED, solver=stype), quiet=quiet)
        t, n = do.grid.t[:], do.eqsys.n_re[:,0]
        z = do.other.fluid.GammaAva[:,0]*np.diff(t)
        eps_extr = np.amax(np.abs(n[1:] / (n[:-1]*(2/(1-z/2)**2 - 1/(1-z))) - 1))
        err_extr = abs(np.log(n[-1]/(n[0]*np.exp(G*t[-1]))))
        if eps_extr > 1e-7:
            dreamtests.print_error("accept extrapolated ({} solver): n_re does not follow from the previous saved step with the extrapolated factor. eps = {:.3e}".format(sname, eps_extr))
            success = False
        elif err_extr > 0.1*err_full:
            dreamtests.print_error("accept extrapolated ({} solver): error not reduced. log error {:.3e} (extrapolated) vs {:.3e} (full step)".format(sname, err_extr, err_full))
            success = False

    # Extrapolated solution in fast decay (E below the critical field, steps
    # with Gamma*dt = -10 where the full extrapolation would be negative):
    # n_re stays positive, at 0.1 times the solution of the two half steps
    # The current density j_re = e*c*n_re is extrapolated in the same way as
    # n_re, both when n_re limits the factor (n_re above its absolute
    # tolerance, with the error control inactive through the relative
    # tolerance), and when n_re keeps the half-step solution (below its
    # absolute tolerance).
    E_DECAY = 0.01
    do = DREAM.runiface(genSettingsAvalanche(1e-3, RELTOL, E=E_DECAY), quiet=quiet)
    G_decay = do.other.fluid.GammaAva[0,0]
    tMaxDecay = 100/abs(G_decay)
    for dname, tol in [('theta limited', dict(abstol=1e-3, reltol=1e30)), ('below abstol', dict(abstol=1e12, reltol=RELTOL))]:
        ds = genSettingsAvalanche(tMaxDecay, RELTOL, dtmax=10/abs(G_decay), accept=TimeStepper.ACCEPT_EXTRAPOLATED, E=E_DECAY)
        ds.timestep.tolerance.set('n_re', **tol)    # Error control inactive
        ds.timestep.setSaveInfo(True)
        do = DREAM.runiface(ds, quiet=quiet)
        t, n, j = do.grid.t[:], do.eqsys.n_re[:,0], do.eqsys.j_re[:,0]
        theta = do.timestepper.theta[do.timestepper.outcome == 1]
        a = -do.other.fluid.GammaAva[:,0]*np.diff(t)
        half = 1/(1+a/2)**2
        ratio = n[1:]/n[:-1]
        eps_j = np.amax(np.abs(j - scipy.constants.e*scipy.constants.c*n) / (scipy.constants.e*scipy.constants.c*np.abs(n)))
        if G_decay >= 0 or np.amax(a) < 9:
            dreamtests.print_error("accept extrapolated, decay: test case does not decay fast enough. Gamma = {:.3e}, max(-Gamma*dt) = {:.3f}".format(G_decay, np.amax(a)))
            success = False
        elif dname == 'theta limited' and np.amin(theta) >= 1:
            dreamtests.print_error("accept extrapolated, decay ({}): the extrapolation factor was never limited.".format(dname))
            success = False
        elif np.any(n <= 0) or np.any(ratio < 0.1*half*(1-1e-6)):
            dreamtests.print_error("accept extrapolated, decay ({}): n_re dropped below 0.1 times the half-step solution. min(n_re) = {:.3e}, min(ratio/half) = {:.3e}".format(dname, np.amin(n), np.amin(ratio/half)))
            success = False
        elif eps_j > 1e-8:
            dreamtests.print_error("accept extrapolated, decay ({}): j_re differs from e*c*n_re. max relative difference = {:.3e}".format(dname, eps_j))
            success = False

    if success:
        dreamtests.print_ok("Adaptive time stepper controls the error of exponential growth.")

    return success


def runDiagnostics(quiet=True):
    """
    Check that the diagnostics which the equation terms evaluate (here the
    ion rates) are saved for the solution kept after each checked step, with
    both solvers: fully ionized deuterium at 5 eV recombines, so that the
    recombination rate must be positive at every saved step after the
    initial one. (The linearly implicit solver used to save zero rates for
    the extrapolated solution.)
    """
    success = True
    for sname, stype in [('linear', Solver.LINEAR_IMPLICIT), ('non-linear', Solver.NONLINEAR)]:
        ds = genSettingsRecombination(1e-5, 1e-8, solver=stype)

        do = DREAM.runiface(ds, quiet=quiet)
        rate = do.other.fluid.ni_posRecombination[:]
        # (not evaluated for the initial state)
        rate = rate.reshape(rate.shape[0], -1).max(axis=1)[1:]
        if rate.size < 3 or not np.all(np.isfinite(rate)) or np.any(rate <= 0):
            dreamtests.print_error("{} solver: the recombination rate is not positive at every saved step. min = {:.3e} over {} steps".format(sname, np.amin(rate), rate.size))
            success = False

    if success:
        dreamtests.print_ok("Diagnostics are evaluated for the kept solution with both solvers.")

    return success


def genSettingsRecombination(tMax, dt, solver=Solver.LINEAR_IMPLICIT, reltol=1e-2):
    """
    Generate settings for recombining deuterium (fully ionized, 5 eV), for
    which the ion rates are saved under 'other'.
    """
    ds = DREAM.DREAMSettings()
    ds.radialgrid.setB0(5)
    ds.radialgrid.setNr(1)
    ds.radialgrid.setMinorRadius(0.5)
    ds.radialgrid.setWallRadius(0.5)
    ds.eqsys.E_field.setPrescribedData(0.1)
    ds.eqsys.T_cold.setPrescribedData(5)
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_DYNAMIC_FULLY_IONIZED, n=1e20)
    ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_NEGLECT)
    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)
    ds.solver.setType(solver)
    ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)
    ds.other.include('fluid/ni_posRecombination')
    ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
    ds.timestep.setTmax(tMax)
    ds.timestep.setDt(dt)
    ds.timestep.setAccept(TimeStepper.ACCEPT_EXTRAPOLATED)
    ds.timestep.setRelTol(reltol)
    return ds


def genSettingsSPI(tMax, dt, solver=Solver.NONLINEAR):
    """
    Generate settings for a moving pellet shard which ablates in a plasma
    with prescribed temperature, with the ablated material deposited along
    the path of the shard during each time step. (The pellet model requires
    the non-linear solver.)
    """
    import DREAM.Settings.Equations.SPI as SPI

    ds = DREAM.DREAMSettings()
    ds.radialgrid.setB0(5)
    ds.radialgrid.setNr(5)
    ds.radialgrid.setMinorRadius(0.5)
    ds.radialgrid.setWallRadius(0.6)

    ds.eqsys.E_field.setPrescribedData(0.01)
    ds.eqsys.T_cold.setPrescribedData(1e3)
    ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=5e19)
    ds.eqsys.n_i.addIon(name='D_inj', Z=1, isotope=2, iontype=Ions.IONS_DYNAMIC_NEUTRAL, n=1, SPIMolarFraction=1.0)

    ds.eqsys.spi.setInitialData(rp=2e-3, xp=[0.45, 0, 0], vp=[-500, 0, 0])
    ds.eqsys.spi.setVpVolNormFactor(3)
    ds.eqsys.spi.setVelocity(SPI.VELOCITY_MODE_PRESCRIBED)
    ds.eqsys.spi.setAblation(SPI.ABLATION_MODE_FLUID_NGS)
    ds.eqsys.spi.setDeposition(SPI.DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE)
    ds.eqsys.spi.setCloudRadiusMode(SPI.CLOUD_RADIUS_MODE_PRESCRIBED_CONSTANT)
    ds.eqsys.spi.setRclPrescribedConstant(0.01)

    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)
    ds.solver.setType(Solver.NONLINEAR)
    ds.solver.setLinearSolver(linsolv=Solver.LINEAR_SOLVER_LU)

    ds.timestep.setType(TimeStepper.TYPE_ADAPTIVE)
    ds.timestep.setTmax(tMax)
    ds.timestep.setDt(dt)
    ds.timestep.setAccept(TimeStepper.ACCEPT_EXTRAPOLATED)
    return ds


BOTH_SOLVERS = [('linear', Solver.LINEAR_IMPLICIT), ('non-linear', Solver.NONLINEAR)]

# Cases for the replay test: name and a function generating settings for a
# given final time, initial time step and solver, an initial time step for
# which the first check is rejected, and the solvers to test.
REPLAY_CASES = [
    ('ion recombination', lambda tMax, dt, solver: genSettingsRecombination(tMax, dt, solver=solver, reltol=1e-6), 1e-5, BOTH_SOLVERS),
    ('pellet shard', genSettingsSPI, 1e-4, [('non-linear', Solver.NONLINEAR)]),
]


def runReplay(quiet=True):
    """
    Check that a rejected check leaves no trace in the solution: the first
    accepted interval after a rejected one must give the same solution,
    error estimate and saved quantities as a fresh simulation which takes
    that interval directly. Models which keep information between solves
    (e.g. from the end of the previous step) would otherwise depend on the
    rejected solves.
    """
    success = True
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, gen, dtReject, solvers in REPLAY_CASES:
            for sname, stype in solvers:
                fA = str(pathlib.Path(tmpdir) / 'replay_A.h5')
                fB = str(pathlib.Path(tmpdir) / 'replay_B.h5')

                ds = gen(10*dtReject, dtReject, stype)
                ds.timestep.setSaveInfo(True)
                doA = DREAM.runiface(ds, fA, quiet=quiet)
                info = doA.timestepper
                acc = np.where(info.outcome == 1)[0]
                doA.close()
                if info.outcome[0] != 2 or acc.size == 0:
                    dreamtests.print_error("replay, {} ({} solver): the first check was not rejected.".format(name, sname))
                    success = False
                    continue
                k = acc[0]
                dtA, errA = info.dt[k], info.error[k]

                ds = gen(dtA, dtA, stype)
                ds.timestep.setSaveInfo(True)
                doB = DREAM.runiface(ds, fB, quiet=quiet)
                errB = doB.timestepper.error[0]
                doB.close()

                # Compare all unknowns and saved quantities at the end of
                # the interval (the saved quantities are not saved for the
                # initial state)
                diffs = []
                if abs(errB/errA - 1) > 1e-8:
                    diffs.append('error estimate ({:.6e} vs {:.6e})'.format(errA, errB))
                with h5py.File(fA, 'r') as hA, h5py.File(fB, 'r') as hB:
                    def compare(group, it):
                        for key in hA[group].keys():
                            dA = hA[group][key]
                            if isinstance(dA, h5py.Group):
                                compare(group + '/' + key, it)
                                continue
                            if dA.ndim == 0 or dA.shape[0] <= it or key not in hB[group]:
                                continue
                            xA, xB = dA[it], hB[group][key][it]
                            scale = max(np.amax(np.abs(xA)), np.amax(np.abs(xB)))
                            if scale > 0 and np.amax(np.abs(xA - xB)) > 1e-8*scale:
                                diffs.append('{}/{}'.format(group, key))
                    compare('eqsys', 1)
                    if 'other' in hA:
                        compare('other', 0)

                if diffs:
                    dreamtests.print_error("replay, {} ({} solver): the first accepted interval after a rejection differs from a fresh run: {}".format(name, sname, ', '.join(diffs)))
                    success = False

    if success:
        dreamtests.print_ok("A rejected check does not change the solution of the next interval.")

    return success


def runPelletInventory(quiet=True):
    """
    Check that the material ablated from a moving pellet shard is deposited
    in the plasma, when the solution after the two half steps or the
    extrapolated solution is kept (the shard positions of the half steps and
    of the single step must then follow the prescribed trajectory).
    """
    import DREAM.Settings.Equations.SPI as SPI

    # Material data of the injected deuterium
    iD = [i for i in range(len(SPI.ZMolarMassList)) if SPI.ZMolarMassList[i] == 1 and SPI.isotopesMolarMassList[i] == 2][0]
    jD = [i for i in range(len(SPI.ZSolidDensityList)) if SPI.ZSolidDensityList[i] == 1 and SPI.isotopesSolidDensityList[i] == 2][0]
    particleDensity = SPI.solidDensityList[jD] / SPI.molarMassList[iD] * scipy.constants.N_A

    success = True
    for name, accept in [('half steps', TimeStepper.ACCEPT_HALF_STEPS), ('extrapolated', TimeStepper.ACCEPT_EXTRAPOLATED)]:
        # (With local deposition, the material is deposited where it is
        # ablated, and the shard crosses a flux surface during the run)
        ds = genSettingsSPI(2e-4, 1e-5)
        ds.eqsys.spi.setDeposition(SPI.DEPOSITION_MODE_LOCAL)
        ds.timestep.setAccept(accept)
        do = DREAM.runiface(ds, quiet=quiet)

        rp = do.eqsys.Y_p.data[:,0]**(3/5)
        ablated = 4*np.pi/3 * (rp[0]**3 - rp[-1]**3) * particleDensity
        nInj = do.eqsys.n_i['D_inj']
        # (The volume element is normalized by the factor set with
        # 'setVpVolNormFactor()')
        deposited = ds.eqsys.spi.VpVolNormFactor * (do.grid.integrate(nInj.getDensity(t=-1)) - do.grid.integrate(nInj.getDensity(t=0)))
        do.close()

        # (The tolerance allows for the extrapolated solution: the ablated
        # material depends non-linearly on the shard size, so that the two
        # then agree only to within the error of the steps)
        if ablated <= 0 or abs(deposited/ablated - 1) > 1e-4:
            dreamtests.print_error("pellet inventory, {}: {:.6e} particles ablated, but {:.6e} deposited.".format(name, ablated, deposited))
            success = False

    if success:
        dreamtests.print_ok("The material ablated from a pellet shard is deposited.")

    return success


def testrun():
    """
    Simple test run to make sure everything works.
    """
    ds = genSettings(True)
    do = DREAM.runiface(ds)

    do.eqsys.f_hot.plot(t=[0,2,4,5])
    plt.show()


def run(args):
    """
    Run the test.
    """
    #testrun()
    #return True


    QUIET = True
    TOLERANCE = 100*sys.float_info.epsilon

    output_const, output_adapt = None, None
    # Save output?
    if args['save']:
        output_const = 'output_ts_adaptive_const.h5'
        output_adapt = 'output_ts_adaptive_adapt.h5'

    # Run with constant time step
    ds_const = genSettings(False)
    if args['save']:
        ds_const.save('settings_ts_adaptive_const.h5')
    do_const = DREAM.runiface(ds_const, output_const, quiet=QUIET)

    ds_adapt = genSettings(True)
    if args['save']:
        ds_adapt.save('settings_ts_adaptive_adapt.h5')
    do_adapt = DREAM.runiface(ds_adapt, output_adapt, quiet=QUIET)

    # Compare results
    err_f = np.abs(do_const.eqsys.f_hot[-1,:] / do_adapt.eqsys.f_hot[-1,:] - 1)
    err_j = np.abs(do_const.eqsys.j_hot[-1,:] / do_adapt.eqsys.j_hot[-1,:] - 1)

    eps_f = np.amax(err_f)
    eps_j = np.amax(err_j)

    success = True
    if eps_f > TOLERANCE:
        dreamtests.print_error("f_hot is too different. eps_f = {:.8e}".format(eps_f))
        success = False
    if eps_j > TOLERANCE:
        dreamtests.print_error("j_hot is too different. eps_j = {:.8e}".format(eps_j))
        success = False

    if success:
        dreamtests.print_ok("Solution from adaptive time stepper agrees exactly with solution from the constant time stepper.")

    success = runErrorControl(quiet=QUIET) and success
    success = runDiagnostics(quiet=QUIET) and success
    success = runReplay(quiet=QUIET) and success
    success = runPelletInventory(quiet=QUIET) and success

    return success

