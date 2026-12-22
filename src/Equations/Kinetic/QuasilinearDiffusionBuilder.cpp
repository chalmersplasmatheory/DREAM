/**
 * Builder for quasilinear diffusion equation terms.
 *
 * Constructs QuasilinearDiffusionTerm from Settings, using on-the-fly
 * resonance-based computation of diffusion coefficients.
 */

#include <string>
#include <vector>
#include <iostream>
#include <cmath>
#include <algorithm>

#include "DREAM/Equations/Kinetic/QuasilinearDiffusionBuilder.hpp"
#include "DREAM/Settings/Settings.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "DREAM/Settings/WaveSpectrum.hpp"
#include "DREAM/Equations/Kinetic/QuasilinearDiffusionTerm.hpp"
#include "DREAM/DREAMException.hpp"

using namespace DREAM;

QuasilinearDiffusionTerm *DREAM::ConstructQuasilinearDiffusionTerm(
    Settings *s, 
    const std::string& mod, 
    FVM::Grid *grid
) {
    enum OptionConstants::ql_diffusion_mode ql_mode =
        (enum OptionConstants::ql_diffusion_mode)s->GetInteger(mod + "/quasilinearmode");
    
    if (ql_mode == OptionConstants::QL_DIFFUSION_MODE_NEGLECT)
        return nullptr;
    
    // Read plasma parameters
    real_t B0 = s->GetReal("radialgrid/B0");
    real_t n_e = s->GetReal(mod + "/quasilinear/density");
    
    // Dispersion-relation selection (used by the spectrum inversion below and
    // by the quasi-linear term itself)
    const bool use_simple_dispersion =
        s->GetInteger(mod + "/quasilinear/use_simple_dispersion") != 0;

    // Create wave spectrum
    len_t num_k = s->GetInteger(mod + "/quasilinear/num_k");
    len_t num_ktheta = s->GetInteger(mod + "/quasilinear/num_ktheta");
    
    // ---- Wave-spectrum parametrization ---------------------------------
    // 1 = legacy (k, theta_k) grid (omega follows the local dispersion)
    // 2 = physical (omega, k_parallel) grid: the antenna frequency is fixed,
    //     k_parallel follows the toroidal mode number (k_par ~ B) and k_perp
    //     is obtained from the local cold-plasma dispersion relation.
    const int_t parametrization = (int_t)s->GetInteger(mod + "/quasilinear/parametrization");
    const bool omega_kpar = (parametrization == 2);

    real_t ref_B = s->GetReal(mod + "/quasilinear/reference_B");
    if (!(ref_B > 0))
        ref_B = B0;

    // Density at the reference point (the launcher, e.g. the plasma edge).
    real_t ref_ne = s->GetReal(mod + "/quasilinear/reference_density");
    if (!(ref_ne > 0))
        ref_ne = n_e;

    WaveSpectrum *spectrum = nullptr;

    if (omega_kpar) {
        real_t fmin = s->GetReal(mod + "/quasilinear/frequency_min");
        real_t fmax = s->GetReal(mod + "/quasilinear/frequency_max");
        len_t nomega = (len_t)s->GetInteger(mod + "/quasilinear/num_omega");
        real_t kpmin = s->GetReal(mod + "/quasilinear/kpar_min");
        real_t kpmax = s->GetReal(mod + "/quasilinear/kpar_max");
        len_t nkpar = (len_t)s->GetInteger(mod + "/quasilinear/num_kpar");

        if (nkpar < 1) nkpar = 1;
        if (nomega < 1) nomega = 1;

        spectrum = new WaveSpectrum(nkpar, nomega);

        WhistlerDispersion refDisp(ref_B, ref_ne, 1836.0, 1.0,
                                   use_simple_dispersion, false);

        const real_t df  = (nomega > 1) ? (fmax - fmin) / real_t(nomega - 1) : 0.0;
        real_t dkp = (nkpar > 1) ? (kpmax - kpmin) / real_t(nkpar - 1) : 0.0;
        if (!(dkp > 0)) {
            // single k_parallel: give it a nominal 10% spectral width so that
            // the k-space cell volume (the mode weight) is non-zero
            dkp = 0.1*std::abs(kpmin);
            std::cerr << "  WARNING: num_kpar = 1; using a nominal Delta k_parallel = "
                      << dkp << " m^-1 for the spectral weight" << std::endl;
        }
        // Spectral cell: a single frequency column carries the whole band.
        const real_t dw  = 2.0*M_PI*((nomega > 1) ? df : (fmax - fmin));
        if (!(dw > 0)) {
            throw DREAMException("Quasilinear: frequency_max must exceed frequency_min "
                                 "(a finite antenna bandwidth is required by the spectral measure).");
        }

        std::cerr << "Quasilinear spectrum: (omega,k_parallel) parametrization" << std::endl;
        std::cerr << "  reference point: B_ref = " << ref_B << " T, n_e = "
                  << ref_ne << " m^-3" << std::endl;
        std::cerr << "  " << nkpar << " x " << nomega << " = " << nkpar*nomega << " modes" << std::endl;
        std::cerr << "  frequency band = [" << fmin/1e6 << ", " << fmax/1e6 << "] MHz"
                  << " (num_omega = " << nomega << ")" << std::endl;
        std::cerr << "  k_parallel (at B_ref) = [" << kpmin << ", " << kpmax << "] m^-1" << std::endl;

        real_t kperp_min = 1e30, kperp_max = -1e30, k_min_ = 1e30, k_max_ = -1e30;
        real_t th_min = 1e30, th_max = -1e30;

        for (len_t i = 0; i < nkpar; i++) {
            real_t kpar = kpmin + real_t(i)*dkp;
            for (len_t j = 0; j < nomega; j++) {
                real_t freq = (nomega > 1) ? (fmin + real_t(j)*df) : 0.5*(fmin + fmax);
                real_t om   = 2.0*M_PI*freq;
                len_t m     = i*nomega + j;

                real_t kperp, theta, k;
                if (!refDisp.calculateKperpFromOmega(om, kpar, kperp, theta, k)) {
                    throw DREAMException(
                        "Quasilinear: the requested mode (omega = %.3e Hz, k_parallel = %.3e m^-1) "
                        "is beyond the parallel cutoff at the reference field B_ref = %.3f T. "
                        "Reduce |k_parallel| or the frequency band.",
                        freq, kpar, ref_B
                    );
                }

                // d(k_perp)/d(omega) at fixed k_parallel -> k-space cell volume
                real_t h = 1e-3*om;
                real_t kp_p, kp_m, th_dummy, k_dummy;
                bool ok_p = refDisp.calculateKperpFromOmega(om + h, kpar, kp_p, th_dummy, k_dummy);
                bool ok_m = refDisp.calculateKperpFromOmega(om - h, kpar, kp_m, th_dummy, k_dummy);
                real_t jac;
                if (ok_p && ok_m)
                    jac = (kp_p - kp_m) / (2.0*h);
                else if (ok_p)
                    jac = (kp_p - kperp) / h;
                else if (ok_m)
                    jac = (kperp - kp_m) / h;
                else
                    jac = 0.0;

                real_t weight = 2.0*M_PI*kperp*std::abs(jac)*dw*std::abs(dkp);

                // theta_k with the sign of k_parallel (pi - theta for kpar < 0)
                real_t theta_k = (kpar < 0) ? (M_PI - theta) : theta;

                spectrum->setModeAux(m, k, theta_k, om, kpar, weight);

                kperp_min = std::min(kperp_min, kperp);
                kperp_max = std::max(kperp_max, kperp);
                k_min_ = std::min(k_min_, k);   k_max_ = std::max(k_max_, k);
                th_min = std::min(th_min, theta_k); th_max = std::max(th_max, theta_k);
            }
        }

        std::cerr << "  reference-surface k_perp = [" << kperp_min << ", " << kperp_max
                  << "] m^-1, k = [" << k_min_ << ", " << k_max_ << "] m^-1" << std::endl;
        std::cerr << "  reference-surface theta_k = [" << th_min << ", " << th_max << "] rad" << std::endl;
    } else {
        spectrum = new WaveSpectrum(num_k, num_ktheta);

        enum OptionConstants::wave_spectrum_type spec_type =
            (enum OptionConstants::wave_spectrum_type)s->GetInteger(mod + "/quasilinear/spectrum_type");

        if (spec_type == OptionConstants::WAVE_SPECTRUM_UNIFORM) {
            real_t k_min = s->GetReal(mod + "/quasilinear/k_min");
            real_t k_max = s->GetReal(mod + "/quasilinear/k_max");
            real_t ktheta_min = s->GetReal(mod + "/quasilinear/ktheta_min");
            real_t ktheta_max = s->GetReal(mod + "/quasilinear/ktheta_max");
            spectrum->setUniformSpectrum(k_min, k_max, ktheta_min, ktheta_max);
        } else {
            std::cerr << "Warning: Only uniform spectrum type is currently supported for quasilinear diffusion." << std::endl;
            spectrum->setUniformSpectrum(35.0, 45.0, 0.1, 0.3);
        }
    }
    
    // Set amplitude for all modes
    real_t amplitude = s->GetReal(mod + "/quasilinear/amplitude");
    real_t start_inject_time = s->GetReal(mod + "/quasilinear/start_inject_time");
    real_t inject_cycle_duration = s->GetReal(mod + "/quasilinear/inject_cycle_duration");
    real_t ramp_time = s->GetReal(mod + "/quasilinear/ramp_time");
    len_t num_modes = spectrum->getNumModes();
    for (len_t m = 0; m < num_modes; m++) {
        spectrum->setAmplitude(m, amplitude);
    }
    
    // Interpret the k-spectrum as specified at B = B0 (the magnetic axis)
    // and scale k_parallel with the local field along the particle orbit
    // (k_parallel * R = const, toroidal mode number conservation)
    bool scale_kpar = s->GetInteger(mod + "/quasilinear/kpar_scaling") != 0;

    if (use_simple_dispersion) {
        std::cerr << "  Using simplified whistler dispersion relation" << std::endl;
    } else {
        std::cerr << "  Using full stix dispersion relation solver" << std::endl;
    }

    // (omega,k_parallel) parametrization: orbit-table and cutoff controls
    const len_t num_psi = (len_t)s->GetInteger(mod + "/quasilinear/num_psi");
    const bool apply_cutoff = s->GetInteger(mod + "/quasilinear/apply_parallel_cutoff") != 0;
    const std::string dump_file = s->GetString(mod + "/quasilinear/spectrum_dump_file");

    // Determine harmonic modes
    enum OptionConstants::ql_harmonic_mode hmode =
        (enum OptionConstants::ql_harmonic_mode)s->GetInteger(mod + "/quasilinear/harmonic_mode");
    
    std::vector<int> harmonicModes;
    if (hmode == OptionConstants::QL_HARMONIC_N_MINUS_1) {
        harmonicModes.push_back(-1);
    } else if (hmode == OptionConstants::QL_HARMONIC_N_PLUS_1) {
        harmonicModes.push_back(+1);
    } else if (hmode == OptionConstants::QL_HARMONIC_BOTH) {
        harmonicModes.push_back(-2);
        harmonicModes.push_back(-1);
        harmonicModes.push_back(0);
        harmonicModes.push_back(+1);
        harmonicModes.push_back(+2);
    }
    
    // Stage 0: the dispersion relation, resonance condition and coupling
    // strength are evaluated on every flux surface using the local minimum
    // magnetic field B_min(r) and the local density n_e(r). B0 and n_e are
    // only fallbacks for grids without magnetic/density profile information.
    QuasilinearDiffusionTerm *qlTerm = new QuasilinearDiffusionTerm(
        grid, spectrum, use_simple_dispersion, scale_kpar, B0, n_e, harmonicModes,
        start_inject_time, inject_cycle_duration, ramp_time,
        omega_kpar, ref_B, num_psi, apply_cutoff, dump_file
    );
    
    std::cerr << "Quasilinear diffusion enabled: " << num_modes << " modes, "
              << "n_e(r) from state (fallback " << n_e << " m^-3), "
              << "B_min(r) per flux surface (fallback B0=" << B0 << " T)" << std::endl;
    if (scale_kpar)
        std::cerr << "  k_parallel scaled with the local field: k_par = k_par,core * B(r,theta)/B0"
                  << " (spectrum interpreted at B0)" << std::endl;
    else
        std::cerr << "  k_parallel kept constant (spectrum interpreted as the local value)" << std::endl;
    std::cerr << "  Harmonic modes: n = ";
    for (size_t i = 0; i < harmonicModes.size(); i++) {
        std::cerr << harmonicModes[i];
        if (i < harmonicModes.size() - 1) std::cerr << ", ";
    }
    std::cerr << std::endl;
    
    return qlTerm;
}
