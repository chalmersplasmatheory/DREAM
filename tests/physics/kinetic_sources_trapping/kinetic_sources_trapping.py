# KINETIC SOURCES IN TRAPPED CELLS
#
# With a pitch grid that resolves trapping, the negative-pitch trapped cells
# have V' = 0, and PXiInternalTrapping sets their rows to the mirror condition
# f(-xi0) = f(xi0). This test runs the kinetic Compton and tritium sources on
# such a grid and checks that the mirror condition holds to round-off, and
# that the source still acts in the mirrored, positive-pitch cells. A source
# term written into the V' = 0 rows breaks the mirror condition.

import numpy as np

import dreamtests

import DREAM
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as RE
import DREAM.Settings.RadialGrid as RadialGrid
import DREAM.Settings.Solver as Solver


def genSettings(source):
    """
    Generate settings with the given kinetic source ('compton' or 'tritium').
    """
    ds = DREAM.DREAMSettings()

    ds.radialgrid.setType(RadialGrid.TYPE_ANALYTIC_TOROIDAL)
    ds.radialgrid.setMajorRadius(3.0)
    ds.radialgrid.setMinorRadius(0.9)
    ds.radialgrid.setWallRadius(1.0)
    ds.radialgrid.setShaping(psi=1.0, GOverR0=5.0, kappa=1.4)
    ds.radialgrid.setNr(3)

    ds.eqsys.E_field.setPrescribedData(0.5)
    ds.eqsys.T_cold.setPrescribedData(1e3)
    if source == 'tritium':
        ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=2.5e19)
        ds.eqsys.n_i.addIon(name='T', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=2.5e19, tritium=True)
        ds.eqsys.n_re.setTritium(RE.TRITIUM_MODE_KINETIC)
    else:
        ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED, n=5e19)
        ds.eqsys.n_re.setCompton(RE.COMPTON_RATE_ITER_DMS_KINETIC)
    ds.eqsys.n_re.setAvalanche(RE.AVALANCHE_MODE_NEGLECT)

    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setNxi(20)
    ds.runawaygrid.setNp(20)
    ds.runawaygrid.setPmax(5)

    ds.solver.setType(Solver.LINEAR_IMPLICIT)
    ds.timestep.setTmax(4e-9)
    ds.timestep.setNt(4)

    ds.other.include('runaway/S_' + source)

    return ds


def run(args):
    """
    Run the test.
    """
    QUIET = not args['verbose']

    success = True
    for source in ['compton', 'tritium']:
        ds = genSettings(source)
        if args['save']:
            ds.save(f'settings_kinetic_sources_trapping_{source}.h5')
        do = DREAM.runiface(ds, f'output_kinetic_sources_trapping_{source}.h5' if args['save'] else None, quiet=QUIET)

        Vp = do.grid.runaway.Vprime[:]
        f = do.eqsys.f_re[-1,:]
        xi = do.grid.runaway.xi[:]
        S = getattr(do.other.runaway, 'S_' + source)[-1,:]
        ignorable = np.all(Vp == 0, axis=2)
        if not np.any(ignorable) or not np.amax(np.abs(f)) > 0:
            dreamtests.print_error(f"{source}: no V' = 0 cells, or f_re is zero, so the test checks nothing.")
            success = False
            continue

        # largest |f| among the V' > 0 cells at each radius and momentum.
        # Far above the momenta the source reaches, f underflows. The solve
        # then leaves absolute errors of about the smallest normal number,
        # which exceed the relative tolerance where scale is below FLOOR.
        scale = np.array([np.amax(np.abs(f[ir,~ignorable[ir],:]), axis=0) for ir in range(f.shape[0])])
        FLOOR = np.finfo(float).tiny/np.finfo(float).eps
        if not np.any(scale > FLOOR):
            dreamtests.print_error(f"{source}: f_re underflows at every momentum, so the test checks nothing.")
            success = False
            continue

        err, Smin = 0, np.inf
        for ir, j in zip(*np.nonzero(ignorable)):
            # PXiInternalTrapping mirrors cell j onto the cell containing -xi[j]
            jm = np.argmin(np.abs(xi + xi[j]))
            if abs(xi[jm] + xi[j]) > 1e-12:
                dreamtests.print_error(f"{source}: the pitch grid has no cell at -xi = {-xi[j]:.6f}; use a symmetric grid.")
                return False
            resolved = scale[ir] > FLOOR
            d = np.abs(f[ir,j,resolved] - f[ir,jm,resolved])
            err = max(err, np.amax(d/scale[ir][resolved], initial=0))
            Smin = min(Smin, np.amax(S[ir,jm,:]))

        if err > 1e-12:
            dreamtests.print_error(f"{source}: f_re in V' = 0 cells differs from the mirror cell by {err:.3e} of the largest |f| at the same r and p.")
            success = False
        elif not Smin > 0:
            dreamtests.print_error(f"{source}: the source vanishes in a positive-pitch trapped cell.")
            success = False
        else:
            dreamtests.print_ok(f"{source}: the mirror condition holds in all {np.sum(ignorable)} V' = 0 pitch cells.")

    return success

