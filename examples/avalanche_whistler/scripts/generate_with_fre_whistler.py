#!/usr/bin/env python3
#
# This example tests quasilinear diffusion from whistler waves in DREAM.
# Based on the avalanche/generate_with_fre.py example, but adds wave-particle
# interactions using QUADRE parameters (476 MHz whistler wave).
#
# Run as
#
#   $ ./generate_with_fre_whistler.py                                      # default parameters
#   $ ./generate_with_fre_whistler.py --amplitude 1e3 --a 0.3 --R 1.67     # basic usage
#   $ ./generate_with_fre_whistler.py --help                               # full parameter list
#

import numpy as np
import os
import sys
import argparse

sys.path.append('/data/zhzhou/DREAM/py/')

from DREAM.DREAMSettings import DREAMSettings
import DREAM.Settings.Equations.DistributionFunction as DistFunc
import DREAM.Settings.Equations.HotElectronDistribution as FHot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.Solver as Solver
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.RadialGrid as RGrid
import DREAM.Settings.TransportSettings as Transport
from DREAM import runiface

# Parse command line arguments
parser = argparse.ArgumentParser(description='DREAM Quasilinear Diffusion Test - Whistler Wave')
parser.add_argument('--amplitude', type=float, default=1e3,
                    help='Wave amplitude (normalized units), default: 1e3')
parser.add_argument('--E', type=float, default=0.05,
                    help='Electric field strength in V/m, default: 0.05')
parser.add_argument('--n', type=float, default=5e18,
                    help='Electron density in m^-3 (core value if a profile is used), default: 5e18')
parser.add_argument('--density-profile', type=str, default='flat',
                    choices=['flat', 'quadratic'], dest='density_profile',
                    help='Radial density profile: flat (default) or quadratic '
                         'from --n-core at r=0 to --n-edge at r=--r-nedge, '
                         'constant beyond')
parser.add_argument('--n-core', type=float, default=None, dest='n_core',
                    help='Central density for the quadratic profile [m^-3], default: --n')
parser.add_argument('--n-edge', type=float, default=None, dest='n_edge',
                    help='Density at r=--r-nedge for the quadratic profile [m^-3], default: --n-core')
parser.add_argument('--r-nedge', type=float, default=None, dest='r_nedge',
                    help='Radius (in units of the minor radius a) at which the '
                         'quadratic profile reaches --n-edge, default: 0.8')
parser.add_argument('--n-edge-at-a', type=float, default=None, dest='n_edge_at_a',
                    help='Density at the plasma edge r=a [m^-3]; if given, a second '
                         'quadratic segment joins --n-edge at --r-nedge to this value')
parser.add_argument('--T', type=float, default=2165,
                    help='Temperature in eV, default: 2165')
parser.add_argument('--temperature-profile', type=str, default='flat', dest='temperature_profile',
                    choices=['flat', 'same-as-density'],
                    help="Radial temperature profile: 'flat' (uniform --T, default) or "
                         "'same-as-density' (T(r)/T(0) = n_e(r)/n_e(0) on the same anchors, "
                         "so the kinetic profiles are consistent with the density profile)")
parser.add_argument('--T-core', type=float, default=None, dest='T_core',
                    help='Temperature at r=0 for --temperature-profile same-as-density '
                         '[eV], default: --T')
parser.add_argument('--T-edge', type=float, default=None, dest='T_edge',
                    help='Temperature at r=a for --temperature-profile same-as-density '
                         '[eV] (e.g. 250). If given, the temperature joins '
                         '--n-edge at --r-nedge and then follows the same piecewise '
                         'quadratic as n_e(r) down to this value at r=a, so '
                         'T(r)/T(0) = n_e(r)/n_e(0) over the whole radius range. '
                         'If omitted, T is scaled with n_e up to --r-nedge and held '
                         'constant beyond.')
parser.add_argument('--r-nT', type=float, default=None, dest='r_nT',
                    help='Radius (in units of a) at which the temperature profile '
                         'anchors: the temperature at that radius equals '
                         'T_core*n(r_nT)/n_core, default: same as --r-nedge')
parser.add_argument('--a', type=float, default=0.3,
                    help='Minor radius in meters, default: 0.3')
parser.add_argument('--R', type=float, default=1.67,
                    help='Major radius in meters, default: 1.67')
parser.add_argument('--B0', type=float, default=1.4,
                    help='On-axis magnetic field in Tesla, default: 1.4')
parser.add_argument('--Np-hot', type=int, default=100, dest='Np_hot',
                    help='Hot-tail momentum grid points, default: 100')
parser.add_argument('--Np-re', type=int, default=200, dest='Np_re',
                    help='Runaway momentum grid points, default: 200')
parser.add_argument('--Nxi', type=int, default=80,
                    help='Pitch grid points, default: 80')
parser.add_argument('--tMax', type=float, default=2.5,
                    help='Simulation time in seconds, default: 2.5')
parser.add_argument('--Nt', type=int, default=2500,
                    help='Number of time steps, default: 2500')
parser.add_argument('--output', type=str, default='../outputs/quasilinear_whistler_output.h5',
                    help='Output HDF5 file path, default: ../outputs/quasilinear_whistler_output.h5')
parser.add_argument('--start-inject-time', type=float, default=1.0, dest='start_inject_time',
                    help='Wave injection start time in seconds, default: 1.0')
parser.add_argument('--inject-cycle-duration', type=float, default=0.2, dest='inject_cycle_duration',
                    help='Wave injection cycle duration in seconds (ON+OFF), default: 0.2')
parser.add_argument('--ramp-time', type=float, default=0.02, dest='ramp_time',
                    help='Ramp-up time for injection to avoid step-function shock, default: 0.02')
parser.add_argument('--n-increase', type=float, default=0.0, dest='n_increase',
                    help='Fractional density increase applied at --start-inject-time '
                         '(0.2 = +20%%), then held constant for the rest of the run '
                         '(monotonic: it does not follow the wave on/off cycles). '
                         'Default: 0 (constant density).')
parser.add_argument('--n-increase-ramp-time', type=float, default=None,
                    dest='n_increase_ramp_time',
                    help='Ramp width of the density increase in seconds '
                         '(default: --ramp-time).')
parser.add_argument('--source', type=str, default='off', choices=['on', 'off'],
                    help='Enable (kinetic) or disable avalanche source, default: off')
parser.add_argument('--num-k', type=int, default=16, dest='num_k',
                    help='Number of wavenumber grid points, default: 16')
parser.add_argument('--num-ktheta', type=int, default=20, dest='num_ktheta',
                    help='Number of angle grid points, default: 20')
parser.add_argument('--k-min', type=float, default=51.61, dest='k_min',
                    help='Minimum wavenumber in m^-1, default: 51.61')
parser.add_argument('--k-max', type=float, default=59.55, dest='k_max',
                    help='Maximum wavenumber in m^-1, default: 59.55')
parser.add_argument('--ktheta-min', type=float, default=2.38, dest='ktheta_min',
                    help='Minimum propagation angle in rad, default: 2.38')
parser.add_argument('--ktheta-max', type=float, default=2.47, dest='ktheta_max',
                    help='Maximum propagation angle in rad, default: 2.47')
parser.add_argument('--parametrization', type=str, default='k_theta',
                    choices=['k_theta', 'omega_kpar'],
                    help="Wave-spectrum parametrization: 'k_theta' (legacy, omega "
                         "follows the local dispersion) or 'omega_kpar' (fixed "
                         "antenna frequency; k_par from the toroidal mode number, "
                         "k_perp from the local dispersion)")
parser.add_argument('--freq-min', type=float, default=466.0, dest='freq_min',
                    help='Lower edge of the injected frequency band in MHz (omega_kpar), default: 466')
parser.add_argument('--freq-max', type=float, default=486.0, dest='freq_max',
                    help='Upper edge of the injected frequency band in MHz (omega_kpar), default: 486')
parser.add_argument('--num-omega', type=int, default=20, dest='num_omega',
                    help='Number of frequencies across the band (omega_kpar), default: 20')
parser.add_argument('--kpar-min', type=float, default=-41.66, dest='kpar_min',
                    help='Minimum parallel wavenumber at the reference field [m^-1] (omega_kpar), default: -41.66')
parser.add_argument('--kpar-max', type=float, default=-35.40, dest='kpar_max',
                    help='Maximum parallel wavenumber at the reference field [m^-1] (omega_kpar), default: -35.40')
parser.add_argument('--num-kpar', type=int, default=40, dest='num_kpar',
                    help='Number of parallel wavenumbers (omega_kpar), default: 40')
parser.add_argument('--reference-B', type=float, default=0.0, dest='reference_B',
                    help='Field at which the spectrum is specified [T] (0 = B0), default: 0')
parser.add_argument('--reference-density', type=float, default=0.0, dest='reference_density',
                    help='Density at which the spectrum is specified [m^-3] (0 = --n-core), default: 0')
parser.add_argument('--num-psi', type=int, default=96, dest='num_psi',
                    help='psi points in the per-surface wave-vector table (omega_kpar), default: 96')
parser.add_argument('--no-cutoff', action='store_true', dest='no_cutoff',
                    help='Do not zero the coefficients beyond the parallel cutoff (omega_kpar)')
parser.add_argument('--spectrum-dump', type=str, default='', dest='spectrum_dump',
                    help='Write the local wave-vector table to this CSV file (omega_kpar)')
parser.add_argument('--kpar-scaling', type=str, default='toroidal',
                    choices=['toroidal', 'none'], dest='kpar_scaling',
                    help="k_parallel scaling: 'toroidal' = k_par*R = const with the "
                         "spectrum given at B0 (default); 'none' = constant k_par")
parser.add_argument('--nr', type=int, default=1,
                    help='Number of radial (flux-surface) grid cells, default: 1')
parser.add_argument('--r-inner', type=float, default=None, dest='r_inner',
                    help='Inner radius of the innermost flux surface in meters, '
                         'default: min(0.01, 0.5*a)')
args = parser.parse_args()

ds = DREAMSettings()

# ============================================================================
# Physical parameters (matching QUADRE simulation)
# ============================================================================
E  = args.E   # Electric field strength (V/m)
n  = args.n   # Electron density (m^-3)

# ---- radial density profile -------------------------------------------
# flat: uniform n.  quadratic: n(r) = n_core - (n_core-n_edge)*(r/r_edge)^2
# for r <= r_edge = r_nedge*a, and n_edge beyond.
n_core  = args.n_core if args.n_core is not None else args.n
n_edge  = args.n_edge if args.n_edge is not None else n_core
r_nedge = (args.r_nedge if args.r_nedge is not None else 0.8) * args.a
r_n     = None
if args.density_profile == 'quadratic':
    r_n = np.linspace(0.0, args.a, 201)
    n = np.where(r_n <= r_nedge,
                 n_core - (n_core - n_edge)*(r_n/r_nedge)**2,
                 n_edge)
    n_desc = (f'{n_core:.2e} (r=0) -> {n_edge:.2e} (r={r_nedge:.3f} m), '
              f'quadratic, constant beyond')
    if args.n_edge_at_a is not None:
        n_cut = n_edge
        n = np.where(r_n <= r_nedge,
                     n_core - (n_core - n_cut)*(r_n/r_nedge)**2,
                     n_cut + (args.n_edge_at_a - n_cut)
                     * ((r_n - r_nedge)/(args.a - r_nedge))**2)
        n_desc = (f'{n_core:.2e} (r=0) -> {n_cut:.2e} (r={r_nedge:.3f} m)'
                  f' -> {args.n_edge_at_a:.2e} (r={args.a:.3f} m), piecewise quadratic')
else:
    n = n_core
    n_desc = f'{n:.2e} m^-3 (flat)'
B0 = args.B0  # Magnetic field (Tesla)

# ---- radial temperature profile ----------------------------------------
# flat: uniform T (assumed to be the core value).
# same-as-density: T follows the *same piecewise-quadratic shape and anchors*
#       as n_e(r), i.e. T(r)/T(0) = n_e(r)/n_e(0) over the whole radius range:
#         T_core at r=0,  T_cut = T_core*n_edge/n_core at r=r_nedge,
#         T_edge at r=a (set T_edge = T_core*n_edge_at_a/n_core for exact
#         proportionality; any other value keeps the same shape and only
#         rescales the outer segment).
#       This is the physically consistent choice: the thermal energy density
#       n*T falls off roughly as n_e^2 instead of n_e, and it keeps the outer
#       surfaces from being as hot (and therefore as Dreicer/avalanche prone)
#       as the core.
T_core = args.T_core if args.T_core is not None else args.T
r_nT = (args.r_nT * args.a if args.r_nT is not None
        else (args.r_nedge * args.a if args.r_nedge is not None else 0.8 * args.a))
r_T  = None
T    = T_core
T_desc = f'{T_core:g} eV (flat)'
if args.temperature_profile == 'same-as-density':
    r_T = np.linspace(0.0, args.a, 201)
    has_outer = (args.density_profile == 'quadratic'
                 and args.n_edge_at_a is not None and args.a > r_nedge)

    if args.density_profile == 'quadratic':
        T_cut = T_core * n_edge / n_core          # value needed by the shape
        T_outer = (args.T_edge if args.T_edge is not None
                   else T_core * args.n_edge_at_a / n_core)
    else:
        # flat density: only a parabola from T_core down to T_edge at r_nT
        T_cut = args.T_edge if args.T_edge is not None else T_core
        T_outer = T_cut
        has_outer = False

    if args.density_profile == 'quadratic':
        if has_outer:
            # inner segment reaches exactly T_cut = T_core*n_edge/n_core,
            # outer segment joins it at r_nedge and ends at T_edge at r=a
            T = np.where(
                r_T <= r_nedge,
                T_core - (T_core - T_cut) * (r_T / r_nedge)**2,
                T_cut + (T_outer - T_cut)
                * ((r_T - r_nedge) / (args.a - r_nedge))**2
            )
            T_desc = (f'{T_core:g} eV (r=0) -> {T_cut:g} eV (r={r_nedge:.3f} m)'
                      f' -> {T_outer:g} eV (r={args.a:.3f} m), '
                      f'same piecewise shape as n_e(r)')
        else:
            # no outer density segment: parabola to T_edge at r_nT, held beyond
            if args.T_edge is not None:
                T_cut = args.T_edge
            T = np.where(r_T <= r_nT,
                         T_core - (T_core - T_cut) * (r_T / r_nT)**2,
                         T_cut)
            T_desc = (f'{T_core:g} eV (r=0) -> {T_cut:g} eV (r={r_nT:.3f} m), '
                      f'constant beyond, same shape as n_e(r)')
    else:
        T = np.where(r_T <= r_nT,
                     T_core - (T_core - T_cut) * (r_T / r_nT)**2,
                     T_cut)
        T_desc = f'{T_core:g} eV (r=0) -> {T_cut:g} eV (r={r_nT:.3f} m), quadratic'


# Grid parameters
pMax_hot = 1       # HARDCODED: hot-tail momentum grid limit (m_e c)
pMax_re = 50       # HARDCODED: runaway momentum grid limit (m_e c); must be > pMax_hot
Np_hot = args.Np_hot
Np_re  = args.Np_re
Nxi    = args.Nxi
tMax   = args.tMax
Nt     = args.Nt

print("="*70)
print("DREAM Quasilinear Diffusion Test - 476 MHz Whistler Wave")
print("="*70)
print(f"\nPlasma Parameters:")
print(f"  B0 = {B0} T")
print(f"  n_e = {n_desc}")
print(f"  T = {T_desc}")
print(f"  E = {E:.2f} V/m ")

# ============================================================================
# Set electric field and temperature
# ============================================================================
ds.eqsys.E_field.setPrescribedData(E)
if r_T is None:
    ds.eqsys.T_cold.setPrescribedData(T)
else:
    ds.eqsys.T_cold.setPrescribedData(T, radius=r_T)

# ---- optional density step at the wave-injection start -------------------
# After --start-inject-time the density is raised by --n-increase (fraction,
# e.g. 0.2 = +20%) and then held constant: the time factor is monotonic, so
# the density keeps its raised value also during the wave OFF half-cycles.
n_t = None
n_ion = n          # density passed to the ion species (2D table if ramped)
if args.n_increase != 0.0:
    if args.n_increase <= -1.0:
        raise SystemExit('--n-increase must be > -1 (fractional density change).')
    if not (0.0 <= args.start_inject_time < tMax):
        raise SystemExit(
            '--n-increase: --start-inject-time must lie within [0, tMax).')

    # A (nt, nr) table needs a radial grid; for the flat profile sample the
    # constant on the same grid as the quadratic profile.
    if not isinstance(n, np.ndarray):
        r_n = np.linspace(0.0, args.a, 201)
        n = np.full(r_n.shape, float(n))

    width = (args.n_increase_ramp_time
             if args.n_increase_ramp_time is not None else args.ramp_time)
    width = max(float(width), 1e-12)

    t_a = max(float(args.start_inject_time), 1e-9)
    t_b = min(t_a + width, tMax - 1e-12)
    if t_b <= t_a:
        raise SystemExit(
            '--n-increase: the density ramp does not fit before tMax '
            '(increase tMax or reduce --n-increase-ramp-time).')

    n_t = np.array([0.0, t_a, t_b, tMax])
    n_factor = np.array([1.0, 1.0, 1.0 + args.n_increase, 1.0 + args.n_increase])
    n_ion = np.outer(n_factor, n)      # (nt, nr); n stays the t=0 profile
    n_desc += (f'; +{100*args.n_increase:g}% between t = {t_a:g} and '
               f'{t_b:g} s, held afterwards')
    print(f"\nDensity step: +{100*args.n_increase:g}% at t = {t_a:g} s "
          f"(ramp {t_b - t_a:g} s), held constant until t = {tMax:g} s")

# Set ions (fully ionized deuterium)
ds.eqsys.n_i.addIon(name='D', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED,
                    n=n_ion, r=r_n, t=n_t)

# ============================================================================
# Runaway electron settings
# ============================================================================
# Disable Dreicer generation (kinetic simulation captures it naturally)
ds.eqsys.n_re.setDreicer(Runaways.DREICER_RATE_DISABLED)

# Enable/disable avalanche generation (kinetic model) — controlled by --source
if args.source == 'on':
    # HARDCODED: pCutAvalanche=2.0 avalanche cutoff momentum
    ds.eqsys.n_re.setAvalanche(avalanche=Runaways.AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI, pCutAvalanche=0.3)
else:
    ds.eqsys.n_re.setAvalanche(avalanche=Runaways.AVALANCHE_MODE_NEGLECT)

# Disable Compton and tritium generation
ds.eqsys.n_re.setCompton(Runaways.COMPTON_MODE_NEGLECT)
ds.eqsys.n_re.setTritium(Runaways.TRITIUM_MODE_NEGLECT)

# Collision settings
ds.collisions.bremsstrahlung_mode = Collisions.BREMSSTRAHLUNG_MODE_STOPPING_POWER
ds.collisions.collfreq_mode       = Collisions.COLLFREQ_MODE_FULL
ds.collisions.collfreq_type       = Collisions.COLLFREQ_TYPE_PARTIALLY_SCREENED 
ds.collisions.lnlambda            = Collisions.LNLAMBDA_ENERGY_DEPENDENT
ds.collisions.pstar_mode          = Collisions.PSTAR_MODE_COLLISIONLESS 

# ============================================================================
# Hot-tail grid settings
# ============================================================================
ds.hottailgrid.setNxi(Nxi)
ds.hottailgrid.setNp(Np_hot)
ds.hottailgrid.setPmax(pMax_hot)
# ds.hottailgrid.setTrappedPassingBoundaryLayerGrid(dxiMax = 0.05)

# ============================================================================
# Runaway electron grid settings
# ============================================================================
ds.runawaygrid.setEnabled(True)
ds.runawaygrid.setNxi(Nxi)
ds.runawaygrid.setNp(Np_re)
ds.runawaygrid.setPmax(pMax_re)
# ds.runawaygrid.setTrappedPassingBoundaryLayerGrid(dxiMax = 0.05)

# ============================================================================
# Initial distribution and physics terms
# ============================================================================
ds.eqsys.f_hot.setInitialProfiles(n0=n, T0=T, rn0=r_n, rT0=r_T)
ds.eqsys.f_hot.setBoundaryCondition(DistFunc.BC_F_0)
ds.eqsys.f_hot.setSynchrotronMode(DistFunc.SYNCHROTRON_MODE_INCLUDE)
ds.eqsys.f_hot.setAdvectionInterpolationMethod(DistFunc.AD_INTERP_UPWIND)
ds.eqsys.f_hot.setParticleSource(particleSource=FHot.PARTICLE_SOURCE_IMPLICIT)

# Set initial runaway electron distribution to zero
ds.eqsys.f_re.setInitialProfiles(n0=0, T0=T, rT0=r_T)
ds.eqsys.f_re.setBoundaryCondition(DistFunc.BC_F_0)
ds.eqsys.f_re.setSynchrotronMode(DistFunc.SYNCHROTRON_MODE_INCLUDE)
ds.eqsys.f_re.setAdvectionInterpolationMethod(DistFunc.AD_INTERP_UPWIND)

# ============================================================================
# QUASILINEAR DIFFUSION FROM WHISTLER WAVES (QUADRE parameters)
# ============================================================================
print(f"\nQuasilinear Diffusion Configuration:")
# NOTE: 476 MHz and k_par = -41 m^-1 are derived quantities, not inputs:
# k_par = k*cos(theta_k) per mode, and the frequency follows from the whistler
# dispersion at (k, theta_k) given B0 and n_e. Printed here for reference only.
print(f"  Wave frequency: 476 MHz")
print(f"  k_parallel: -41 m^-1")

# QUADRE wave parameters from simulation.log
# NOTE: k_main/ktheta_main are documentation only — the settings API reads
# just k_range/ktheta_range from this dict.
quadre_wave_params = {
    'k_main': 54.58,              # QUADRE nominal central wavenumber (m^-1), unused
    'ktheta_main': 2.42,          # QUADRE nominal central angle (rad), unused
    'k_range': [args.k_min, args.k_max],        # Wavenumber range (m^-1)
    'ktheta_range': [args.ktheta_min, args.ktheta_max]  # Angle range (rad)
}

print(f"  k range: [{args.k_min:.2f}, {args.k_max:.2f}] m^-1")
print(f"  θ_k range: [{args.ktheta_min:.2f}, {args.ktheta_max:.2f}] rad")

# Enable quasilinear diffusion on f_re (runaway electrons)
# This is the correct target because:
# - Whistler waves resonate with high-energy electrons (p ~ 16, ~7.7 MeV)
# - These are in the runaway energy range
# - Goal is to suppress runaway growth via wave-particle interactions
ds.eqsys.f_re.setQuasilinearDiffusion(
    enabled=True,
    density=n_core,
    quadre_params=quadre_wave_params,
    num_k=args.num_k,              # Match QUADRE discretization
    num_ktheta=args.num_ktheta,    # Match QUADRE discretization
    amplitude=args.amplitude,      # Wave amplitude (normalized units) - PHYSICAL VALUE from QUADRE (δB/B₀ ~ 10⁻⁵)
    harmonic_mode='both',  # HARDCODED: harmonic set n = -2,-1,0,+1,+2
    use_simple_dispersion=False,  # HARDCODED: False = full PDRK dispersion; True = simplified w = k|k_par|*w (debug)
    kpar_scaling=args.kpar_scaling,
    parametrization=args.parametrization,
    frequency_min=args.freq_min*1e6, frequency_max=args.freq_max*1e6,
    num_omega=args.num_omega,
    kpar_min=args.kpar_min, kpar_max=args.kpar_max, num_kpar=args.num_kpar,
    reference_B=args.reference_B, reference_density=args.reference_density, num_psi=args.num_psi,
    apply_parallel_cutoff=not args.no_cutoff,
    spectrum_dump_file=args.spectrum_dump,
    start_inject_time=args.start_inject_time,
    inject_cycle_duration=args.inject_cycle_duration,
    ramp_time=args.ramp_time
)

print(f"  ✓ Quasilinear diffusion enabled")
print(f"  - Spectrum: uniform grid")
print(f"  - Modes: {args.num_k} × {args.num_ktheta} = {args.num_k*args.num_ktheta}")
print(f"  - Harmonics: n ∈ {{-2, -1, 0, +1, +2}}")

# ============================================================================
# Radial grid setup (copied from generate_with_fre.py)
# ============================================================================
a = args.a   # Minor radius (meters)
R = args.R   # Major radius (meters)

ds.radialgrid.setType(RGrid.TYPE_ANALYTIC_TOROIDAL)
ds.radialgrid.setB0(B0)
ds.radialgrid.setShaping(psi=0.0001, GOverR0=B0)
ds.radialgrid.setMinorRadius(a)
ds.radialgrid.setMajorRadius(R)
ds.radialgrid.setWallRadius(a)
# ============================================================================
# Radial grid setup
# ============================================================================
# Custom radial grid: nr cells defined by nr+1 cell edges (flux surface
# boundaries). With nr=1 this is a single thin flux tube whose inner edge is
# r_inner>0 (so the cell is non-degenerate even for small a). With nr>1 the
# nr flux surfaces are uniformly spaced between r_inner and a.
nr = args.nr
r_inner = args.r_inner if args.r_inner is not None else min(0.01, 0.5 * a)
r_f = np.linspace(r_inner, a, nr + 1)          # nr+1 boundary points from near the axis to the edge (a)
ds.radialgrid.setNr(nr)
ds.radialgrid.setCustomGridPoints(r_f)
# Always report the radial grid explicitly, so there is no ambiguity about the
# domain: r_f are the nr+1 CELL EDGES, r are the nr CELL CENTRES (what is
# actually used for the flux-surface-averaged quantities).
print(f"\nRadial grid (nr = {nr}, domain r in [{r_f[0]:.4f}, {r_f[-1]:.4f}] m, dr = {r_f[1]-r_f[0]:.4f} m):")
print(f"  cell edges   r_f = {np.array2string(r_f, precision=4, separator=', ')}")
print(f"  cell centres r   = {np.array2string(0.5*(r_f[:-1]+r_f[1:]), precision=4, separator=', ')}")
if nr == 1:
    r_c = 0.5 * (r_f[0] + r_f[1])
    eps_c = r_c / R
    xi0_c = np.sqrt(2 * eps_c / (1 + eps_c))
    print(f"  NOTE: nr = 1 → this run is ONE flux tube spanning [{r_f[0]:.3f}, "
          f"{r_f[1]:.3f}] m; every quantity is evaluated at its centre "
          f"r = {r_c:.3f} m\n"
          f"        (eps = r/R0 = {eps_c:.3f}, trapped boundary xi0 = {xi0_c:.3f}). "
          f"This is NOT the edge r = a.\n"
          f"        For a specific radius use --nr with --r-inner "
          f"(e.g. edge: --nr 1 --r-inner {a - 0.01:.3f}).")
print(f"  NOTE: quasilinear operator: bounce-averaged (passing + trapped),"
      f" k_par scaling = {args.kpar_scaling}")
if nr > 1:
    print("  NOTE: the quasilinear operator uses the local B_min(r) and the local"
          "\n        density n_e(r) of each flux surface, so D_QL varies radially through"
          "\n        the resonance condition omega - k_par(r,theta) v_par - n*Omega_ce(B)/gamma = 0"
          "\n        (the wave spectrum and amplitude are still global). Radial differences"
          "\n        additionally come from toroidal geometry and any transport you add.")


# ============================================================================
# Radial transport settings (Rechester-Rosenbluth)
# ============================================================================
# dBOverB = 1e-5  # Magnetic perturbation strength (δB/B)
# ds.eqsys.f_re.transport.setMagneticPerturbation(dBOverB)
# ds.eqsys.f_re.transport.setBoundaryCondition(Transport.BC_F_0)

# ============================================================================
# Solver settings
# ============================================================================
# ds.solver.setType(Solver.NONLINEAR)
# ds.solver.tolerance.set(reltol=1e-4)
# ds.solver.setMaxIterations(maxiter=100)
ds.solver.setType(Solver.LINEAR_IMPLICIT)
ds.solver.preconditioner.setEnabled(True)
ds.solver.setVerbose(False)  # Disable verbose output for cleaner logs

# Include quantities needed for analysis. runaway/D** stores the net FVM
# diffusion coefficients (dominated by quasilinear diffusion during injection)
# so that plot_ql_diffusion_coefficients.py can show the real D.
ds.other.include('fluid', 'nu_s', 'nu_D', 'lnLambda',
                 'runaway/Dpp', 'runaway/Dpx', 'runaway/Dxp', 'runaway/Dxx')

# ============================================================================
# Time stepping
# ============================================================================
ds.timestep.setTmax(tMax)
ds.timestep.setNt(Nt)
ds.timestep.setNumberOfSaveSteps(Nt // 10)  # HARDCODED: save Nt//10 output frames

print(f"\nTime Stepping:")
print(f"  t_max = {tMax} s")
print(f"  Nt = {Nt}")
print(f"  dt = {tMax/Nt:.2e} s")

# ============================================================================
# Output settings
# ============================================================================
ds.output.setTiming(stdout=True, file=True)
ds.output.setFilename(args.output)

# Save settings: keep the local copy, and save a copy next to the output file
# so every run directory contains its own recipe (saved before the run starts,
# so it survives even if the simulation crashes).
# Save the recipe only next to the output (a copy in the current directory
# would just litter scripts/ and can go stale).
settings_file_run = os.path.join(os.path.dirname(args.output) or '.', 'quasilinear_whistler_settings.h5')
ds.save(settings_file_run)

# Write a plain-text parameter summary next to the output for quick reference
params_file_run = os.path.join(os.path.dirname(args.output) or '.', 'quasilinear_whistler_params.txt')
kpar_vals = [args.k_min * np.cos(args.ktheta_min), args.k_min * np.cos(args.ktheta_max),
             args.k_max * np.cos(args.ktheta_min), args.k_max * np.cos(args.ktheta_max)]
with open(params_file_run, 'w') as fh:
    print("=" * 60, file=fh)
    print("DREAM whistler quasilinear simulation - run parameters", file=fh)
    print("=" * 60, file=fh)
    print(f"output                = {args.output}", file=fh)
    print(f"settings (recipe)     = {settings_file_run}", file=fh)
    print("", file=fh)
    print("[Plasma]", file=fh)
    print(f"E                     = {E:g} V/m", file=fh)
    print(f"n                     = {n_desc}", file=fh)
    if args.n_increase != 0.0:
        print(f"density step          = +{100*args.n_increase:g}% at "
              f"t = {args.start_inject_time:g} s, held constant afterwards", file=fh)
    print(f"T                     = {T_desc}", file=fh)
    print(f"B0                    = {B0:g} T", file=fh)
    print("", file=fh)
    print("[Geometry]", file=fh)
    print(f"a                     = {a:g} m", file=fh)
    print(f"R                     = {R:g} m", file=fh)
    print(f"nr                    = {nr}", file=fh)
    print(f"r_f (cell edges)      = {np.array2string(r_f, precision=4, separator=', ')} m", file=fh)
    print(f"r (cell centres)      = {np.array2string(0.5*(r_f[:-1]+r_f[1:]), precision=4, separator=', ')} m", file=fh)
    print(f"dr                    = {r_f[1]-r_f[0]:.4f} m (uniform)", file=fh)
    if nr > 1:
        print("  NOTE: D_QL is uniform in r (single density/amplitude used for the "
              "dispersion relation); radial differences come only from toroidal geometry "
              "and any prescribed radial profiles / transport.", file=fh)
    print("", file=fh)
    print("[Time]", file=fh)
    print(f"tMax                  = {tMax:g} s", file=fh)
    print(f"Nt                    = {Nt}", file=fh)
    print(f"dt                    = {tMax / Nt:.3e} s", file=fh)
    print(f"saved frames          = {Nt // 10}", file=fh)
    print("", file=fh)
    print("[Grid]", file=fh)
    print(f"Np_hot                = {Np_hot}   (pMax_hot = {pMax_hot} m_e c)", file=fh)
    print(f"Np_re                 = {Np_re}   (pMax_re = {pMax_re} m_e c)", file=fh)
    print(f"Nxi                   = {Nxi}", file=fh)
    print("", file=fh)
    print("[Wave injection]", file=fh)
    print(f"amplitude             = {args.amplitude:.4e}   (normalized E_k; diffusion D ~ A^2)", file=fh)
    print(f"start_inject_time     = {args.start_inject_time} s", file=fh)
    print(f"inject_cycle_duration = {args.inject_cycle_duration} s (50% duty cycle)", file=fh)
    print(f"ramp_time             = {args.ramp_time} s", file=fh)
    print("", file=fh)
    print("[Wave spectrum]", file=fh)
    print(f"k range               = [{args.k_min:g}, {args.k_max:g}] m^-1", file=fh)
    print(f"ktheta range          = [{args.ktheta_min:g}, {args.ktheta_max:g}] rad", file=fh)
    print(f"num_k                 = {args.num_k}", file=fh)
    print(f"num_ktheta            = {args.num_ktheta}", file=fh)
    print(f"modes                 = {args.num_k * args.num_ktheta}", file=fh)
    print(f"k_par range (derived) = [{min(kpar_vals):.3f}, {max(kpar_vals):.3f}] m^-1   (k_par = k*cos(ktheta))", file=fh)
    print(f"parametrization       = {args.parametrization}", file=fh)
    if args.parametrization == 'omega_kpar':
        print(f"frequency band        = [{args.freq_min:g}, {args.freq_max:g}] MHz  (num_omega = {args.num_omega})", file=fh)
        print(f"k_par (at reference)  = [{args.kpar_min:g}, {args.kpar_max:g}] m^-1  (num_kpar = {args.num_kpar})", file=fh)
        print(f"reference_B           = {args.reference_B if args.reference_B > 0 else args.B0:g} T", file=fh)
        print(f"parallel cutoff       = {'off' if args.no_cutoff else 'on'}  (num_psi = {args.num_psi})", file=fh)
    print("", file=fh)
    print("[Physics]", file=fh)
    if args.source == 'on':
        print("avalanche source      = on (kinetic, pCutAvalanche = 2.0)", file=fh)
    else:
        print("avalanche source      = off", file=fh)
    print("harmonic_mode         = both (n = -2,-1,0,+1,+2)", file=fh)
    print("use_simple_dispersion = False (full Stix dispersion)", file=fh)
    print("synchrotron           = include (f_hot, f_re)", file=fh)
print(f"Parameter summary written to {params_file_run}")

print("\n" + "="*70)
print("✓ Settings saved successfully!")
print("="*70)
print(f"\nSettings file (with results): {settings_file_run}")
print(f"Output file: {args.output}")
print("\nTo run manually:")
print(f"  /data/zhzhou/DREAM/build/iface/dreami {settings_file_run}")
print("="*70)

# Run the simulation
print("\nRunning simulation...")
do = runiface(ds, args.output, quiet=False)

print("\n" + "="*70)
print("Simulation completed!")
print("="*70)
    