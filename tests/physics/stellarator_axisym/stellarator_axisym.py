#!/usr/bin/env python3
#
# Regression test for the stellarator grid. An axisymmetric tokamak with
# circular, concentric flux surfaces is described in two ways: with the
# analytic toroidal grid, and as stellarator (DESC-type) equilibrium data
# with nfp = 1. The same fluid simulation is run with both grids, and
# geometric quantities, runaway rates, currents and the poloidal flux are
# compared.
#

import numpy as np
import pathlib
import scipy.constants

import dreamtests

import DREAM
from DREAM.DREAMSettings import DREAMSettings
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.BootstrapCurrent as BootstrapCurrent
import DREAM.Settings.Equations.ElectricField as ElectricField
import DREAM.Settings.Equations.IonSpecies as IonSpecies
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.RadialGrid as RadialGrid
import DREAM.Settings.Solver as Solver


# Path to parent directory of this script
ROOT = pathlib.Path(__file__).parent.absolute().resolve()

R0 = 2.0        # Major radius (m)
a  = 0.55       # Minor radius (m)
B0 = 5.0        # On-axis toroidal magnetic field (T)
Ip = 1e6        # Plasma current (A)

# Poloidal flux of the equilibrium, Psi = -mu0*Ip*a*(1-(r/a)^2),
# so that Psi'(r) = PSI_PRIME_OVER_R * r
PSI_PRIME_OVER_R = 2*scipy.constants.mu_0*Ip/a


def getStellaratorData(nrho=41, ntheta=65, nphi=5):
    """
    Returns the equilibrium data of the analytic tokamak in the format
    produced by 'NumericStellaratorMagneticField', with R = R0 + r*cos(theta),
    Z = -r*sin(theta) (positive Jacobian, as in DESC) and the toroidal angle
    phi as the third coordinate.
    """
    G = R0*B0
    r = a*np.linspace(0, 1, nrho)
    theta = np.linspace(0, 2*np.pi, ntheta)
    phi = np.linspace(0, 2*np.pi, nphi)

    # 3D data is stored on (phi, rho, theta), with theta varying fastest
    P, rr, T = np.meshgrid(phi, r, theta, indexing='ij')
    R = R0 + rr*np.cos(T)
    Z = -rr*np.sin(T)
    sq = np.sqrt(R0**2 - r**2)

    Bpol = PSI_PRIME_OVER_R*rr / (2*np.pi*R)
    iota = PSI_PRIME_OVER_R*sq / (2*np.pi*G)

    return {
        'R0': R0, 'nfp': 1,
        'rho': r, 'theta': theta, 'phi': phi,
        'R': R.ravel(), 'Z': Z.ravel(),
        'G': G*np.ones(nrho),
        'I': PSI_PRIME_OVER_R*r**2 / (2*np.pi*sq),
        'iota': iota,
        'psi_T': 2*np.pi*G*(R0 - sq),
        'B': np.sqrt((G/R)**2 + Bpol**2).ravel(),
        'BdotGradPhi': (G/R**2).ravel(),
        # sqrt(g) in (r, theta, phi), and the metric divided by sqrt(g)^2
        'Jacobian': (rr*R).ravel(),
        'g_tt': (1/R**2).ravel(),
        'g_tp': np.zeros(R.size),
        # Derivatives of lambda, where theta + lambda is a straight-field-line angle
        'lambda_t': (np.sqrt(R0**2 - rr**2)/R - 1).ravel(),
        'lambda_p': np.zeros(R.size)
    }


def setStellaratorGrid(ds, ntheta=65, nphi=5):
    """
    Use the analytic tokamak, given as stellarator equilibrium data.
    """
    rg = ds.radialgrid
    rg.setType(RadialGrid.TYPE_STELLARATOR)
    # The data is given directly, so no DESC file is read
    rg.num_filename = 'analytic'
    rg.ntheta = ntheta
    rg.nphi = nphi
    rg.helicity = 0
    for key, value in getStellaratorData().items():
        setattr(rg, key, value)


def generateSettings(stellarator, nr=20):
    """
    Generates a DREAMSettings object for the test.

    :param bool stellarator: If ``True``, uses the stellarator grid. Otherwise the analytic toroidal grid is used.
    """
    ds = DREAMSettings()

    r = np.linspace(0, a, 51)
    T = 3e3*(1 - 0.9*(r/a)**2)
    n = 5e19*(1 - 0.8*(r/a)**2)

    ds.eqsys.n_i.addIon('D', Z=1, n=n, r=r, iontype=IonSpecies.IONS_PRESCRIBED_FULLY_IONIZED)
    ds.eqsys.n_i.addIon('Ne', Z=10, n=0.05*n, r=r, iontype=IonSpecies.IONS_PRESCRIBED_FULLY_IONIZED)
    ds.eqsys.T_cold.setPrescribedData(T, radius=r)

    ds.eqsys.E_field.setType(ElectricField.TYPE_SELFCONSISTENT)
    ds.eqsys.E_field.setBoundaryCondition(ElectricField.BC_TYPE_SELFCONSISTENT, inverse_wall_time=0, R0=R0)
    ds.eqsys.j_ohm.setInitialProfile(1 - (r/a)**2, radius=r, Ip0=Ip)

    if stellarator:
        ds.eqsys.j_bs.setMode(BootstrapCurrent.BOOTSTRAP_MODE_STELLARATOR)
    else:
        ds.eqsys.j_bs.setMode(BootstrapCurrent.BOOTSTRAP_MODE_REDL)
    ds.eqsys.j_bs.setInitMode(BootstrapCurrent.BOOTSTRAP_INIT_MODE_OHMIC)

    ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_FLUID_HESSLOW)
    ds.eqsys.n_re.setEceff(Runaways.COLLQTY_ECEFF_MODE_FULL)
    ds.eqsys.n_re.setDreicer(Runaways.DREICER_RATE_NEURAL_NETWORK)
    ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_FULL

    ds.hottailgrid.setEnabled(False)
    ds.runawaygrid.setEnabled(False)

    if stellarator:
        setStellaratorGrid(ds)
    else:
        rpsi = np.linspace(0, a, 101)
        psi = -scipy.constants.mu_0*Ip*a*(1 - (rpsi/a)**2)
        ds.radialgrid.setShaping(psi=psi/R0, rpsi=rpsi, GOverR0=B0)

    ds.radialgrid.setMinorRadius(a)
    ds.radialgrid.setWallRadius(a)
    ds.radialgrid.setMajorRadius(R0)
    ds.radialgrid.setNr(nr)

    ds.solver.setType(Solver.NONLINEAR)
    ds.timestep.setTmax(1e-4)
    ds.timestep.setNt(5)

    ds.other.include('fluid/conductivity', 'fluid/Eceff', 'fluid/GammaAva')

    return ds


def getQuantities(do):
    """
    Returns the quantities to compare from the given output.
    """
    q = {
        'VpVol': do.grid.VpVol[:],
        'effectivePassingFraction': do.grid.effectivePassingFraction[:],
        'FSA_BOverBmin2': do.grid.FSA_BOverBmin2[:],
        'conductivity': do.other.fluid.conductivity[-1,:],
        'Eceff': do.other.fluid.Eceff[-1,:],
        'GammaAva': do.other.fluid.GammaAva[-1,:],
        'E_field': do.eqsys.E_field[-1,:],
        'j_ohm': do.eqsys.j_ohm[-1,:],
        'j_bs': do.eqsys.j_bs[-1,:],
        'psi_p': do.eqsys.psi_p[-1,:],
        'I_p': do.eqsys.I_p[-1,:]
    }
    return q


# Largest allowed difference relative to the largest absolute value.
# The stellarator bootstrap model uses (G + iota*I)/iota * <1/B> in place of
# qR in the collisionality, which differs by a few percent at the edge.
TOLERANCES = {
    'VpVol': 1e-4,
    'effectivePassingFraction': 1e-3,
    'FSA_BOverBmin2': 1e-3,
    'conductivity': 1e-3,
    'Eceff': 1e-3,
    'GammaAva': 1e-3,
    'E_field': 1e-3,
    'j_ohm': 1e-3,
    'j_bs': 2e-2,
    'psi_p': 5e-3,
    'I_p': 5e-3
}


def run(args):
    """
    Run the test.
    """
    success = True

    print('Comparing the analytic toroidal grid with the same tokamak on the stellarator grid...')
    qtok = getQuantities(DREAM.runiface(generateSettings(stellarator=False), quiet=True))
    qstell = getQuantities(DREAM.runiface(generateSettings(stellarator=True), quiet=True))

    for name, tol in TOLERANCES.items():
        A, B = np.asarray(qtok[name], dtype=float), np.asarray(qstell[name], dtype=float)
        Delta = np.max(np.abs(B - A)) / np.max(np.abs(A))

        if not np.isfinite(Delta) or Delta > tol:
            dreamtests.print_error(f'{name}: Delta = {Delta:.3e} (tolerance {tol:.0e})')
            success = False
        elif args['verbose']:
            dreamtests.print_ok(f'{name}: Delta = {Delta:.3e} (tolerance {tol:.0e})')

    if success:
        dreamtests.print_ok('The stellarator grid reproduces the axisymmetric results.')

    return success

