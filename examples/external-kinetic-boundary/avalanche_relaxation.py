#!/usr/bin/env python3
"""Compare two-way boundary models with a wide grid after a field quench."""

import argparse
from contextlib import closing
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.constants import c, e, m_e, physical_constants
from scipy.integrate import quad
from scipy.interpolate import PchipInterpolator
from scipy.special import lambertw

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO/'py'))

from DREAM import DREAMOutput, DREAMSettings
from DREAM.Formulas.Distributions import getAvalancheDistribution
import DREAM.Settings.CollisionHandler as Collisions
import DREAM.Settings.Equations.DistributionFunction as Dist
import DREAM.Settings.Equations.HotElectronDistribution as Hot
import DREAM.Settings.Equations.IonSpecies as Ions
import DREAM.Settings.Equations.RunawayElectrons as Runaways
import DREAM.Settings.Solver as Solver


P_CUT = 30
P_WIDE = 320
NE = 5e19  # m^-3
TE = 10.0  # eV
SEED = 1e14  # m^-3
SEED_FIELD = 10.0  # E / Ec in the initial avalanche distribution
RELAX_FIELD = 0.5  # E / Ec during relaxation
# Relativistic Coulomb logarithm for LNLAMBDA_CONSTANT.
LOG_LAMBDA = 14.6+0.5*np.log(TE/(NE/1e20))
CLASSICAL_RADIUS = physical_constants['classical electron radius'][0]
EC = 4*np.pi*CLASSICAL_RADIUS**2*c*NE*LOG_LAMBDA*m_e*c/e
MC2_MEV = m_e*c*c/e*1e-6
P_WIDTH = np.sqrt(6)*LOG_LAMBDA  # Z = 1
TMAX = P_WIDTH/(e*EC/(m_e*c)*(1-RELAX_FIELD))
NSTEPS = 200
DIAGNOSTICS = (
    'gammaExternal', 'gammaExternalIn', 'gammaExternalOut',
    'gammaExternalRequested', 'gammaExternalPos', 'gammaExternalNeg',
)
CUT_CASES = {
    'cell_center': ('cut-cell-center', Dist.EXTERNAL_KINETIC_BOUNDARY_EXPONENTIAL_CELL_CENTER),
    'extrapolation': ('cut-extrapolation', Dist.EXTERNAL_KINETIC_BOUNDARY_FLUX_EXTRAPOLATION),
}


def initial_distribution():
    """Discretize and normalize the high-field seed on the common momentum grid."""
    p_faces = np.r_[np.arange(0., 60.5, 0.5), np.arange(62., P_WIDE+2, 2.)]
    xi_faces = np.r_[np.linspace(-1., 0., 17)[:-1], 1-np.linspace(1., 0., 49)**2.5]
    p = (p_faces[1:]+p_faces[:-1])/2
    xi = (xi_faces[1:]+xi_faces[:-1])/2
    dp, dxi = np.diff(p_faces), np.diff(xi_faces)

    # Integrate the narrow exponential pitch profile over each cell.
    f = getAvalancheDistribution(p, xi_faces[1:], SEED_FIELD, Z=1, logLambda=LOG_LAMBDA)
    pitch_rate = (SEED_FIELD+1)*np.hypot(1, p)/2
    pitch_width = dxi[:, None]*pitch_rate
    f *= -np.expm1(-pitch_width)/pitch_width

    # Smoothly remove the low-momentum part outside the avalanche approximation.
    x = np.clip((p-2)/2, 0, 1)
    f *= x*x*(3-2*x)
    weight = 2*np.pi*p**2*dp*dxi[:, None]
    far_tail, _ = quad(lambda q: np.exp(-np.hypot(1, q)/P_WIDTH)/P_WIDTH, P_WIDE, np.inf)
    scale = SEED/(np.sum(f*weight)+far_tail)
    f *= scale
    far_tail *= scale
    cut = int(np.flatnonzero(p_faces == P_CUT)[0])
    outside = np.sum(f[:, cut:]*weight[:, cut:])+far_tail
    return p_faces, xi_faces, p, xi, f, cut, outside, far_tail


def run_cases(binary, directory):
    """Run each model from the same seed, reusing any saved outputs."""
    p_faces, xi_faces, p, xi, f, cut, outside, far_tail = initial_distribution()
    for name, model in (('wide', None), *CUT_CASES.values()):
        case = directory/name
        if (case/'output.h5').is_file():
            print(f'Reusing {name}', flush=True)
            continue
        if case.exists():
            raise ValueError(f'{case} exists without output.h5. Move the incomplete run aside before rerunning.')
        stop, n_ext = (p.size, far_tail) if model is None else (cut, outside)
        print(f'Running {name}', flush=True)
        ds = DREAMSettings()
        ds.radialgrid.setNr(1)
        ds.radialgrid.setMinorRadius(.5)
        ds.radialgrid.setWallRadius(.5)
        ds.radialgrid.setB0(1)
        ds.hottailgrid.setEnabled(True)
        ds.runawaygrid.setEnabled(False)
        ds.hottailgrid.setCustomGrid(p_f=p_faces[:stop+1], xi_f=xi_faces)
        ds.eqsys.n_i.addIon('H', Z=1, iontype=Ions.IONS_PRESCRIBED_FULLY_IONIZED,
                           n=NE, hydrogen=True)
        ds.eqsys.n_cold.setPrescribedData(NE)
        ds.eqsys.T_cold.setPrescribedData(TE)
        ds.eqsys.E_field.setPrescribedData(RELAX_FIELD*EC)
        ds.collisions.collfreq_mode = Collisions.COLLFREQ_MODE_SUPERTHERMAL
        ds.collisions.collfreq_type = Collisions.COLLFREQ_TYPE_COMPLETELY_SCREENED
        ds.collisions.lnlambda = Collisions.LNLAMBDA_CONSTANT
        ds.collisions.bremsstrahlung_mode = Collisions.BREMSSTRAHLUNG_MODE_NEGLECT
        ds.eqsys.n_re.setAvalanche(Runaways.AVALANCHE_MODE_NEGLECT)
        ds.eqsys.n_re.setInitialProfile(n_ext)

        dist = ds.eqsys.f_hot
        dist.setInitialValue(f[None, :, :stop], r=[.25], p=p[:stop], xi=xi)
        dist.setParticleSource(Hot.PARTICLE_SOURCE_ZERO)
        dist.setAdvectionInterpolationMethod(ad_int=Dist.AD_INTERP_UPWIND)
        dist.setSynchrotronMode(Dist.SYNCHROTRON_MODE_NEGLECT)
        dist.setBoundaryCondition(Dist.BC_F_0)
        if model is not None:
            dist.setExternalKineticBoundary(model=model)
            ds.other.include([f'fluid/{quantity}' for quantity in DIAGNOSTICS])
        ds.other.include('fluid/Ecfree')
        ds.solver.setType(Solver.NONLINEAR)
        ds.solver.setLinearSolver(Solver.LINEAR_SOLVER_LU)
        ds.timestep.setTmax(TMAX)
        ds.timestep.setNt(NSTEPS)
        ds.output.setFilename('output.h5')

        case.mkdir(parents=True)
        ds.save(str(case/'settings.h5'))
        with (case/'run.log').open('w') as log:
            result = subprocess.run([str(binary), 'settings.h5'], cwd=case,
                                    stdout=log, stderr=subprocess.STDOUT)
        if result.returncode:
            raise RuntimeError(f'DREAM exited with code {result.returncode}. See {case/"run.log"}.')


def read_case(directory, external):
    """Compute spectra and the particle budget above the common cut."""
    with closing(DREAMOutput(str(directory/'output.h5'), lazy=False, loadsettings=False)) as output:
        t = output.grid.t
        eq = output.eqsys
        grid = eq.f_hot.momentumgrid
        p, xi, faces = grid.p1, grid.p2, grid.p1_f
        index, = np.flatnonzero(np.isclose(faces, P_CUT, rtol=0, atol=1e-10))
        f = eq.f_hot[:, 0, :, :]
        density = f*grid.Vprime_VpVol[0]*grid.DP2[0]
        dp = np.diff(faces)
        if np.max(np.maximum(0, -density).sum(axis=1)@dp) > 1e-8*SEED:
            raise ValueError(f'{directory}: significant negative kinetic density.')
        spectrum = density.sum(axis=1)
        edge = density[:, :, index-1]
        stored = eq.n_re[:, 0]
        result = dict(
            t=t, p=p, xi=xi, cut=index, faces=faces, f_initial=f[0], spectrum=spectrum,
            outside=stored+spectrum[:, index:]@dp[index:], total=stored+spectrum@dp,
            stored=stored, edge=edge, edge_mean_pitch=(edge@xi)/edge.sum(axis=1),
            field_ratio=eq.E_field[1:, 0]/output.other.fluid.Ecfree[:, 0],
        )
        if external:
            result['positive'] = eq.n_external_pos[:, 0]
            result['negative'] = eq.n_external_neg[:, 0]
            for name in DIAGNOSTICS:
                result[name] = output.other.fluid[name][:, 0]

    if (t.size != NSTEPS+1 or np.any(np.diff(t) <= 0)
            or not np.isclose(t[-1], TMAX, rtol=1e-12, atol=0)):
        raise ValueError(f'{directory}: the time advance is incomplete.')
    if not all(np.isfinite(values).all() for values in result.values()):
        raise ValueError(f'{directory}: nonfinite output.')
    np.testing.assert_allclose(result['field_ratio'], RELAX_FIELD, rtol=2e-3)
    return result


def fit_exterior(cut):
    """Reconstruct the directional exponential spectra from saved snapshots."""
    h = P_CUT-cut['p'][-1]
    widths, anchors = [], []
    for sign, select in (('positive', cut['xi'] > 0), ('negative', cut['xi'] < 0)):
        n = cut[sign]
        anchor = np.maximum(0, cut['edge'][:, select]).sum(axis=1)
        valid = (anchor > 0) & (n > 0)
        width = np.zeros_like(n)
        width[valid] = h/lambertw(h*anchor[valid]/n[valid]).real
        widths.append(width)
        anchors.append(anchor)
    return widths, anchors


def check_cut(cut, wide, name):
    """Check that the cut case matches the reference and balances both inventories."""
    index = wide['cut']
    np.testing.assert_allclose(cut['t'], wide['t'], rtol=0, atol=1e-12)
    np.testing.assert_array_equal(cut['xi'], wide['xi'])
    np.testing.assert_array_equal(cut['faces'], wide['faces'][:index+1])
    np.testing.assert_allclose(cut['f_initial'], wide['f_initial'][:, :index], rtol=1e-12)
    np.testing.assert_allclose(cut['total'][0], SEED, rtol=1e-12)
    np.testing.assert_allclose(cut['outside'][0], wide['outside'][0], rtol=1e-12)
    dt = np.diff(cut['t'])
    positive, negative = cut['positive'], cut['negative']
    balance = max(np.max(np.abs(residual)) for residual in (
        cut['outside']-positive-negative,
        np.diff(positive)-dt*cut['gammaExternalPos'],
        np.diff(negative)-dt*cut['gammaExternalNeg'],
        dt*(cut['gammaExternal']-cut['gammaExternalOut']+cut['gammaExternalIn']),
    ))/SEED
    if balance > 1e-7 or min(positive.min(), negative.min()) < -1e-10*SEED:
        raise ValueError(f'{name}: failed signed exterior particle balance.')
    return float(balance)


def summarize(wide, cuts, widths):
    """Compare return rates, spectra diagnostics and balances across the cut."""
    np.testing.assert_allclose(wide['total'][0], SEED, rtol=1e-12)
    if wide['stored'].max() > 0.001*SEED:
        raise ValueError('The wide reference has appreciable population beyond its outer face.')

    balances = {name: check_cut(cut, wide, name) for name, cut in cuts.items()}
    dt = np.diff(wide['t'])
    n0 = wide['outside'][0]
    runs = {'wide': wide, **cuts}
    returned = {name: float(1-run['outside'][-1]/n0) for name, run in runs.items()}
    if min(returned.values()) <= 0:
        raise ValueError('Each run must exhibit net return across the cut.')
    return {
        'seed_E_over_Ec': SEED_FIELD,
        'relaxation_E_over_Ec': float(np.mean(wide['field_ratio'])),
        'duration_s': float(wide['t'][-1]),
        'initial_density_above_cut_fraction_of_seed': float(n0/SEED),
        'returned_fraction_of_initial_exterior': returned,
        'initial_net_inward_rate_over_initial_exterior_per_s': {
            name: float((run['outside'][0]-run['outside'][1])/(dt[0]*n0))
            for name, run in runs.items()
        },
        'max_exterior_difference_fraction_of_initial_exterior': {
            name: float(np.max(np.abs(cut['outside']-wide['outside']))/n0)
            for name, cut in cuts.items()
        },
        'fraction_of_requested_inflow_removed_by_limiter': {
            name: float(1-(dt@cut['gammaExternalIn'])/(dt@cut['gammaExternalRequested']))
            for name, cut in cuts.items()
        },
        'max_signed_boundary_balance_error_fraction_of_seed': balances,
        'max_wide_inventory_beyond_outer_face_fraction_of_seed': float(wide['stored'].max()/SEED),
        'final_total_fraction_of_seed': {
            name: float(run['total'][-1]/SEED) for name, run in runs.items()
        },
        'last_shared_cell_mean_pitch_initial_final': {
            name: run['edge_mean_pitch'][[0, -1]].tolist() for name, run in runs.items()
        },
        'positive_exterior_width_initial_final_mc': widths[0][[0, -1]].tolist(),
    }


def energy(p):
    return MC2_MEV*(np.hypot(1, p)-1)


def draw_spectrum(ax, p, dndp, color, style):
    """Interpolate the positive spectrum for display and convert dN/dp to dN/dE."""
    keep = (p >= 2) & (dndp > 0)
    x, y = p[keep], dndp[keep]
    p_plot = np.geomspace(x[0], x[-1], 900)
    log_density = PchipInterpolator(np.log(x), np.log(y))(np.log(p_plot))
    ax.plot(energy(p_plot), np.exp(log_density)*np.hypot(1, p_plot)
            /(MC2_MEV*p_plot*SEED), color=color, ls=style)


def plot(wide, cuts, widths, anchors, directory):
    """Plot particle return, the reconstructed spectra, and the edge pitch history."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    runs = {'wide': wide, **cuts}
    styles = {
        'wide': ('Wide reference', '-', '#394855'),
        'cell_center': ('Cell-center exponential', '--', '#007A6E'),
        'extrapolation': ('Flux extrapolation', '-.', '#AE5221'),
    }

    with plt.rc_context({
        'text.usetex': False, 'axes.spines.top': False, 'axes.spines.right': False,
        'legend.frameon': False, 'font.size': 11, 'axes.titlesize': 12,
        'axes.labelsize': 11, 'xtick.labelsize': 10, 'ytick.labelsize': 10,
        'legend.fontsize': 10, 'figure.titlesize': 15,
    }):
        fig, ((inventory, flux), (spectrum, pitch)) = plt.subplots(
            2, 2, figsize=(10.5, 7.3), layout='constrained')
        fig.suptitle(r'Avalanche-tail relaxation in hydrogen at $E=0.5\,E_c$', fontweight='bold')
        n0 = wide['outside'][0]
        t = wide['t']
        for name, run in runs.items():
            label, style, color = styles[name]
            n = run['outside']
            inventory.plot(t, n/n0, color=color, ls=style, label=label)
            flux.stairs(-np.diff(n)/(np.diff(t)*n0), t, baseline=None, color=color, ls=style)
            pitch.plot(t, 1-run['edge_mean_pitch'], color=color, ls=style)
        inventory.set(title='Exterior population', ylabel='Fraction of initial exterior', ylim=(0, 1.04))
        inventory.legend(loc='lower left')
        flux.set(title='Net rate across the cut', ylabel=r'Inward rate / initial exterior (s$^{-1}$)')
        pitch.set(title='Pitch in the last shared cell', ylabel=r'$1-\langle \xi_0\rangle$')
        for ax in (inventory, flux, pitch):
            ax.set_xlabel('Relaxation time (s)')
            ax.grid(axis='y', alpha=.23)

        snapshots = (0, NSTEPS//2, NSTEPS)
        colors = ('#536892', '#007A6E', '#AE5221')
        p_center = cuts['cell_center']['p'][-1]
        p_ext = np.r_[p_center, np.geomspace(P_CUT, P_WIDE, 240)]
        for it, color in zip(snapshots, colors):
            for name, run in runs.items():
                draw_spectrum(spectrum, run['p'], run['spectrum'][it], color, styles[name][1])
            exterior = np.zeros_like(p_ext)
            for width, anchor in zip(widths, anchors):
                if width[it] > 0:
                    exterior += anchor[it]*np.exp(-(p_ext-p_center)/width[it])
            if np.count_nonzero(exterior) > 1:
                draw_spectrum(spectrum, p_ext, exterior, color, ':')
        cut_energy = energy(P_CUT)
        spectrum.axvline(cut_energy, lw=.8, color='#7D8B96')
        spectrum.axvspan(cut_energy, energy(P_WIDE), color='#EEF3F6', zorder=0)
        spectrum.annotate(r'$p=30\,m_e c$', (cut_energy, .97), xycoords=spectrum.get_xaxis_transform(),
                          xytext=(5, 0), textcoords='offset points', va='top', fontsize=9)
        spectrum.set(title='Energy spectrum', xlabel='Kinetic energy (MeV)',
                     ylabel=r'Density / seed (MeV$^{-1}$)', xscale='log', yscale='log',
                     xlim=(energy(2), energy(P_WIDE)), ylim=(1e-6, .2))
        spectrum_labels = {'wide': 'Wide', 'cell_center': 'Exponential', 'extrapolation': 'Extrapolation'}
        handles = [Line2D([], [], color='#394855', ls=styles[name][1], label=spectrum_labels[name])
                   for name in runs]
        handles.append(Line2D([], [], color='#394855', ls=':', label='Analytic tail'))
        handles.extend(Line2D([], [], color=color, label=f'{t[it]:.2f} s')
                       for it, color in zip(snapshots, colors))
        spectrum.legend(handles=handles, ncols=2, fontsize=8)
        fig.savefig(directory/'relaxation.png', dpi=180)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='Directory for runs, figures and metrics')
    parser.add_argument('--binary', type=Path, default=REPO/'build/iface/dreami',
                        help='Path to the compiled dreami executable')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--analyze-only', action='store_true', help='Analyze existing outputs')
    mode.add_argument('--reuse', action='store_true', help='Reuse saved outputs and run missing cases')
    args = parser.parse_args()
    directory = args.directory.resolve()
    if not args.analyze_only:
        if directory.exists() and not args.reuse:
            parser.error(f'{directory} exists. Choose a new directory or use --reuse or --analyze-only.')
        binary = args.binary.resolve()
        if not binary.is_file():
            parser.error(f'{binary} is missing. Build dreami or pass --binary.')
        run_cases(binary, directory)

    wide = read_case(directory/'wide', external=False)
    cuts = {}
    for name, (case, _) in CUT_CASES.items():
        if name == 'cell_center' or (directory/case).exists():
            cuts[name] = read_case(directory/case, external=True)
    widths, anchors = fit_exterior(cuts['cell_center'])
    summary = json.dumps(summarize(wide, cuts, widths), indent=2)
    (directory/'summary.json').write_text(summary+'\n')
    plot(wide, cuts, widths, anchors, directory)
    print(summary)
    print(f'Figure and logs are in {directory}')


if __name__ == '__main__':
    main()
