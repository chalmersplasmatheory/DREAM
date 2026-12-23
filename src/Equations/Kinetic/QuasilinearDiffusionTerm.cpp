/**
 * Implementation of QuasilinearDiffusionTerm.
 * 
 * Implements quasi-linear diffusion from wave-particle interactions
 * based on QUADRE implementation, converted from FEM to FVM.
 */

#include "DREAM/Equations/Kinetic/QuasilinearDiffusionTerm.hpp"
#include "DREAM/DREAMException.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/Grid/MomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/Grid/RadialGridGenerator.hpp"
#include "FVM/UnknownQuantityHandler.hpp"
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <gsl/gsl_poly.h>
#include <fstream>

using namespace DREAM;

/**
 * Constructor
 */
QuasilinearDiffusionTerm::QuasilinearDiffusionTerm(
    FVM::Grid *grid,
    WaveSpectrum *spectrum,
    bool use_simple_dispersion,
    bool scale_kpar,
    real_t fallback_B0,
    real_t fallback_density,
    const std::vector<int> &harmonicModes,
    real_t start_inject_time,
    real_t inject_cycle_duration,
    real_t ramp_time,
    bool omega_kpar,
    real_t ref_B,
    len_t num_psi,
    bool apply_cutoff,
    const std::string &dump_file
) : FVM::DiffusionTerm(grid),
    spectrum(spectrum),
    dispersion(nullptr),
    resonanceSolver(nullptr),
    coupling(nullptr),
    Bmin_r(nullptr),
    n_e_r(nullptr),
    nr_radius(0),
    use_simple_dispersion(use_simple_dispersion),
    scale_kpar(scale_kpar),
    fallback_B0(fallback_B0),
    fallback_density(fallback_density),
    harmonicModes(harmonicModes),
    omega_cache(nullptr),
    dispersion_cached(false),
    D_pp_cache(nullptr),
    D_pxi_pface_cache(nullptr),
    D_pxi_xface_cache(nullptr),
    D_xixi_cache(nullptr),
    nr_cached(0),
    np1_cached(0),
    np2_cached(0),
    first_rebuild_done(false),
    operator_cached(false),
    last_amplitudes(nullptr),
    num_modes_tracked(0),
    start_inject_time(start_inject_time),
    inject_cycle_duration(inject_cycle_duration),
    ramp_time(ramp_time),
    base_amplitude(spectrum ? spectrum->getAmplitude(0) : 1.0),
    omega_kpar(omega_kpar),
    ref_B(ref_B),
    num_psi(num_psi),
    apply_cutoff(apply_cutoff),
    dump_file(dump_file),
    psi_grid(nullptr),
    npsi_r(nullptr),
    wave_k(nullptr),
    wave_theta(nullptr),
    wave_kperp(nullptr),
    wave_vg(nullptr),
    wave_disp(nullptr),
    wave_coupling(nullptr),
    mode_weight(nullptr),
    wave_tables_built(false),
    nr_tables(0) {

    if (!(ref_B > 0))
        this->ref_B = fallback_B0;
    
    SetName("QuasilinearDiffusionTerm");

    // Build one dispersion/resonance/coupling set per flux surface, using
    // the local B_min(r) of each surface. The dispersion relation is only
    // evaluated in the first Rebuild(), where the density profile is also
    // known (see updateDensityProfile()).
    initializePerRadiusObjects();
}

/**
 * Destructor - free cached arrays
 */
QuasilinearDiffusionTerm::~QuasilinearDiffusionTerm() {
    deletePerRadiusObjects();
    deleteWaveTables();
    if (mode_weight) { delete[] mode_weight; mode_weight = nullptr; }

    if (omega_cache) delete[] omega_cache;
    if (D_pp_cache) delete[] D_pp_cache;
    if (D_pxi_pface_cache) delete[] D_pxi_pface_cache;
    if (D_pxi_xface_cache) delete[] D_pxi_xface_cache;
    if (D_xixi_cache) delete[] D_xixi_cache;
    if (last_amplitudes) delete[] last_amplitudes;
}

/**
 * Calculate effective wave amplitude at time t based on periodic injection schedule.
 * 
 * Features:
 * - After start_inject_time / at each ON cycle start: linear ramp-up over ramp_time
 * - OFF transitions: immediate step to 0
 * - 50% duty cycle (first half ON, second half OFF)
 */
real_t QuasilinearDiffusionTerm::calculateEffectiveAmplitude(real_t t) const {
    // Case 1: Injection hasn't started yet
    if (start_inject_time >= 0 && t < start_inject_time) {
        return 0.0;
    }
    
    // Time since injection started (or 0 if immediate)
    real_t t_local = (start_inject_time >= 0) ? (t - start_inject_time) : t;
    
    // Case 2: Continuous injection (no periodicity)
    if (inject_cycle_duration <= 0) {
        if (ramp_time > 0 && t_local < ramp_time)
            return base_amplitude * (t_local / ramp_time);
        return base_amplitude;
    }
    
    // Case 3: Periodic injection with 50% duty cycle
    real_t time_in_cycle = std::fmod(t_local, inject_cycle_duration);
    
    // First half of cycle: injection ON (with ramp-up at start)
    if (time_in_cycle < inject_cycle_duration / 2.0) {
        if (ramp_time > 0 && time_in_cycle < ramp_time)
            return base_amplitude * (time_in_cycle / ramp_time);
        return base_amplitude;
    }
    // Second half of cycle: injection OFF (immediate drop)
    else {
        return 0.0;
    }
}

/**
 * Get cached D_pp coefficient
 */
real_t QuasilinearDiffusionTerm::getD_pp(len_t ir, len_t i, len_t j) const {
    if (!D_pp_cache || ir >= nr_cached) return 0.0;
    len_t idx = ir * (np1_cached + 1) * np2_cached + i * np2_cached + j;
     return D_pp_cache[idx];
}

/**
 * Get cached D_pξ coefficient (ξ-face layout, for backward compatibility)
 */
real_t QuasilinearDiffusionTerm::getD_pxi(len_t ir, len_t i, len_t j) const {
    if (!D_pxi_xface_cache || ir >= nr_cached) return 0.0;
    len_t idx = ir * np1_cached * (np2_cached + 1) + i * (np2_cached + 1) + j;
    return D_pxi_xface_cache[idx];
}

/**
 * Get cached D_ξξ coefficient
 */
real_t QuasilinearDiffusionTerm::getD_xixi(len_t ir, len_t i, len_t j) const {
    if (!D_xixi_cache || ir >= nr_cached) return 0.0;
    len_t idx = ir * np1_cached * (np2_cached + 1) + i * (np2_cached + 1) + j;
    return D_xixi_cache[idx];
}

/**
 * Allocate one (dispersion, resonance solver, coupling) set per flux
 * surface.
 *
 * Stage 0 of the CQL3D-style local-geometry treatment: instead of using the
 * on-axis field B0 for every flux surface, each surface uses its own minimum
 * magnetic field B_min(r) (the field at the outer equatorial plane, where the
 * pitch coordinate xi0 is defined). The density initially falls back to the
 * scalar 'quasilinear/density' setting and is refreshed from the state in the
 * first Rebuild().
 */
void QuasilinearDiffusionTerm::initializePerRadiusObjects() {
    deletePerRadiusObjects();

    const len_t nr = grid->GetNr();
    FVM::RadialGrid *rg = grid->GetRadialGrid();

    dispersion      = new WhistlerDispersion*[nr];
    resonanceSolver = new ResonanceSolver*[nr];
    coupling        = new WaveParticleCoupling*[nr];
    Bmin_r = new real_t[nr];
    n_e_r  = new real_t[nr];
    nr_radius = nr;

    constexpr real_t e_charge   = 1.60217662e-19;
    constexpr real_t m_electron = 9.1094e-31;
    constexpr real_t epsilon_0  = 8.854187817e-12;

    // B_min is stored on the radial grid by the RadialGridGenerator and is
    // available once the grid has been built (before the equation system).
    const real_t *Bmin_all = (rg != nullptr) ? rg->GetBmin() : nullptr;

    for (len_t ir = 0; ir < nr; ir++) {
        real_t Bmin = (Bmin_all != nullptr) ? Bmin_all[ir] : 0.0;
        // Fall back to the on-axis field for grids without magnetic data
        // (e.g. the empty/cylindrical grid, where B_min == B0 anyway).
        if (!(Bmin > 0) || !std::isfinite(Bmin))
            Bmin = fallback_B0;
        Bmin_r[ir] = Bmin;
        n_e_r[ir]  = fallback_density;

        real_t omega_ce = e_charge * Bmin / m_electron;
        real_t omega_pe = std::sqrt(
            std::max(n_e_r[ir], (real_t)0.0) * e_charge*e_charge
            / (epsilon_0 * m_electron)
        );

        // Only report the plasma parameters once (for the innermost surface)
        const bool verbose = (ir == 0);
        dispersion[ir]      = new WhistlerDispersion(Bmin, n_e_r[ir], 1836.0, 1.0, use_simple_dispersion, verbose);
        resonanceSolver[ir] = new ResonanceSolver(omega_ce);
        coupling[ir]        = new WaveParticleCoupling(omega_pe, omega_ce, n_e_r[ir]);
    }

    dispersion_cached = false;

    if (!first_rebuild_done && nr > 0) {
        std::cerr << "Quasi-linear diffusion: using the local B_min(r) of each flux surface ("
                  << nr << " surface(s))";
        if (nr == 1)
            std::cerr << ": B_min = " << Bmin_r[0] << " T";
        else
            std::cerr << ": B_min in [" << Bmin_r[0] << ", " << Bmin_r[nr-1] << "] T";
        std::cerr << std::endl;
    }
}

/**
 * Free all per-flux-surface objects and their arrays.
 */
void QuasilinearDiffusionTerm::deletePerRadiusObjects() {
    const len_t nr = nr_radius;

    if (dispersion != nullptr) {
        for (len_t ir = 0; ir < nr; ir++)
            delete dispersion[ir];
        delete [] dispersion;
        dispersion = nullptr;
    }
    if (resonanceSolver != nullptr) {
        for (len_t ir = 0; ir < nr; ir++)
            delete resonanceSolver[ir];
        delete [] resonanceSolver;
        resonanceSolver = nullptr;
    }
    if (coupling != nullptr) {
        for (len_t ir = 0; ir < nr; ir++)
            delete coupling[ir];
        delete [] coupling;
        coupling = nullptr;
    }
    if (Bmin_r != nullptr) { delete [] Bmin_r; Bmin_r = nullptr; }
    if (n_e_r  != nullptr) { delete [] n_e_r;  n_e_r  = nullptr; }
    nr_radius = 0;
}

/**
 * Refresh the per-surface density from the 'n_cold' unknown and rebuild the
 * dispersion relation and coupling strength if the profile changed.
 *
 * The quasi-linear operator is cached after the first assembly, so the
 * density profile is effectively frozen at the time of the first Rebuild().
 */
void QuasilinearDiffusionTerm::updateDensityProfile(FVM::UnknownQuantityHandler *uqh) {
    if (uqh == nullptr || n_e_r == nullptr)
        return;
    if (!uqh->HasUnknown(OptionConstants::UQTY_N_COLD))
        return;

    const real_t *n_cold = uqh->GetUnknownData(OptionConstants::UQTY_N_COLD);
    if (n_cold == nullptr)
        return;

    const len_t nr = grid->GetNr();
    bool changed = false;
    for (len_t ir = 0; ir < nr; ir++) {
        real_t val = n_cold[ir];
        // Guard against uninitialised or non-positive values: keep the
        // settings value in that case.
        if (!(val > 0) || !std::isfinite(val))
            val = fallback_density;
        if (val != n_e_r[ir]) {
            n_e_r[ir] = val;
            changed = true;
        }
    }

    if (!changed)
        return;

    constexpr real_t e_charge   = 1.60217662e-19;
    constexpr real_t m_electron = 9.1094e-31;
    constexpr real_t epsilon_0  = 8.854187817e-12;

    real_t n_min = n_e_r[0], n_max = n_e_r[0];
    for (len_t ir = 0; ir < nr; ir++) {
        if (n_e_r[ir] < n_min) n_min = n_e_r[ir];
        if (n_e_r[ir] > n_max) n_max = n_e_r[ir];

        // The cyclotron frequency is unchanged (B_min(r) is fixed), so only
        // the dispersion relation and the coupling strength must be rebuilt.
        delete dispersion[ir];
        delete coupling[ir];

        real_t omega_ce = e_charge * Bmin_r[ir] / m_electron;
        real_t omega_pe = std::sqrt(
            std::max(n_e_r[ir], (real_t)0.0) * e_charge*e_charge
            / (epsilon_0 * m_electron)
        );

        dispersion[ir] = new WhistlerDispersion(
            Bmin_r[ir], n_e_r[ir], 1836.0, 1.0, use_simple_dispersion,
            (ir == 0)
        );
        coupling[ir] = new WaveParticleCoupling(omega_pe, omega_ce, n_e_r[ir]);
    }

    dispersion_cached = false;

    std::cerr << "Quasi-linear diffusion: using the density profile from the state, "
              << "n_e in [" << n_min << ", " << n_max << "] m^-3" << std::endl;
}

/**
 * Pre-calculate and cache dispersion relation for all wave modes on all
 * flux surfaces. This is done once at initialization (first Rebuild) to
 * avoid repeated dispersion-relation solves.
 */
void QuasilinearDiffusionTerm::precalculateDispersion() {
    const len_t numModes = spectrum->getNumModes();
    const len_t nr = grid->GetNr();
    
    if (omega_cache) delete[] omega_cache;
    omega_cache = new real_t[nr * numModes];
    
    std::cerr << "Pre-calculating dispersion relation for " << numModes
              << " wave modes on " << nr << " flux surface(s)..." << std::endl;
    
    for (len_t ir = 0; ir < nr; ir++) {
        for (len_t m = 0; m < numModes; m++) {
            real_t k = spectrum->getK(m);
            real_t theta_k = spectrum->getKtheta(m);
            
            omega_cache[ir*numModes + m] = dispersion[ir]->calculateOmega(k, theta_k);
        }

        // Display progress per flux surface (only for the first surface to
        // keep the output readable when several surfaces are used)
        if (ir == 0) {
            std::cerr << "  Dispersion: 100% complete (" << numModes
                      << " modes, r = 1/" << nr << ")" << std::endl;
        }
    }
    
    dispersion_cached = true;
    std::cerr << "✓ Dispersion relation cached successfully!" << std::endl;
}

/**
 * Rebuild diffusion term coefficients
 * 
 * IMPORTANT: The quasi-linear diffusion operator depends only on:
 *   1. Wave parameters (k, θ_k, ω) - fixed
 *   2. Plasma parameters (n_e(r), B_min(r)) - fixed after the first rebuild
 *   3. Momentum grid geometry (shape functions) - fixed
 * 
 * It does NOT depend on the distribution function f(p, ξ).
 * Therefore, we calculate it once and cache it for reuse.
 */
void QuasilinearDiffusionTerm::Rebuild(const real_t t, const real_t /*dt*/, FVM::UnknownQuantityHandler* uqh) {
    // ====================================================================
    // Update wave amplitude based on periodic injection schedule
    // ====================================================================
    real_t effective_amplitude = calculateEffectiveAmplitude(t);
    
    // Update spectrum amplitudes
    if (spectrum) {
        len_t numModes = spectrum->getNumModes();
        bool amplitude_changed = false;
        real_t prev_amp = spectrum->getAmplitude(0);
        
        for (len_t m = 0; m < numModes; m++) {
            real_t old_amp = spectrum->getAmplitude(m);
            if (std::abs(old_amp - effective_amplitude) > 1e-30) {
                spectrum->setAmplitude(m, effective_amplitude);
                amplitude_changed = true;
            }
        }
        
        if (amplitude_changed) {
            // Report only the first update and wave on/off transitions
            // (quiet during ramp steps to avoid one line per time step)
            bool crossed = (prev_amp > 1e-30) != (effective_amplitude > 1e-30);
            if (!first_rebuild_done || crossed)
                std::cerr << "Wave amplitude updated at t=" << t 
                          << " s: A = " << effective_amplitude << std::endl;
            // NOTE: no operator re-assembly here. The diffusion operator is
            // LINEAR in the wave amplitude (E_k^2 ~ amplitude), so the cached
            // operator is assembled once at a reference amplitude and scaled
            // by amp_scale when filling the FVM matrices below.
        }
    }
    
    const len_t nr = grid->GetNr();
    
    // Allocate or reallocate cache if needed (first time or grid size changed)
    if (!operator_cached || nr != nr_cached) {
        if (D_pp_cache) delete[] D_pp_cache;
        if (D_pxi_pface_cache) delete[] D_pxi_pface_cache;
        if (D_pxi_xface_cache) delete[] D_pxi_xface_cache;
        if (D_xixi_cache) delete[] D_xixi_cache;
        
        auto *mg = grid->GetMomentumGrid(0);
        np1_cached = mg->GetNp1();
        np2_cached = mg->GetNp2();
        
        D_pp_cache        = new real_t[nr * (np1_cached + 1) * np2_cached];
        D_pxi_pface_cache = new real_t[nr * (np1_cached + 1) * np2_cached];
        D_pxi_xface_cache = new real_t[nr * np1_cached * (np2_cached + 1)];
        D_xixi_cache      = new real_t[nr * np1_cached * (np2_cached + 1)];
        
        nr_cached = nr;
    }
    
    // Calculate or load diffusion coefficients for each radial point (only if not cached).
    // The operator is assembled ONCE at a fixed reference amplitude (linear in A),
    // then scaled per time step by amp_scale = A(t)/A_ref.
    if (!operator_cached) {
        // Stage 0: use the local density profile n_e(r) of this state
        // (B_min(r) was already used when the per-surface objects were built)
        updateDensityProfile(uqh);
        if (omega_kpar)
            buildWaveTables();
        else if (!dispersion_cached)
            precalculateDispersion();

        real_t A_ref = (base_amplitude > 0) ? base_amplitude : 1.0;
        // Temporarily set the spectrum to the reference amplitude for assembly
        if (spectrum) {
            len_t numModes = spectrum->getNumModes();
            for (len_t m = 0; m < numModes; m++)
                spectrum->setAmplitude(m, A_ref);
        }

        // Use REVERSE resonance solving method for grid-independent results
        for (len_t ir = 0; ir < nr; ir++) {
            calculateDiffusionCoefficientsReverse(ir);
        }

        // Restore the physical amplitude on the spectrum
        if (spectrum) {
            len_t numModes = spectrum->getNumModes();
            for (len_t m = 0; m < numModes; m++)
                spectrum->setAmplitude(m, effective_amplitude);
        }
        operator_ref_amplitude = A_ref;

        if (!first_rebuild_done)
            std::cerr << "✓ Quasi-linear diffusion operator computed on-the-fly (REVERSE method)" << std::endl;
    }
    
    // Mark operator as cached - no need to recalculate in future time steps
    operator_cached = true;

    // Scale factor from the cached (reference-amplitude) operator to the
    // current amplitude: D is exactly linear in the wave amplitude.
    real_t amp_scale = (operator_ref_amplitude > 0)
                       ? effective_amplitude / operator_ref_amplitude
                       : 0.0;
    
    // Fill FVM diffusion matrices
    // Similar to SynchrotronTerm pattern but using calculated D coefficients
    
    for (len_t ir = 0; ir < nr; ir++) {
        auto *mg = grid->GetMomentumGrid(ir);
        const len_t np1 = mg->GetNp1();
        const len_t np2 = mg->GetNp2();
        
        // Fill diffusion coefficient matrices with NaN check
        // D11 = D_pp (p-p diffusion at f1 grid points)
        for (len_t j = 0; j < np2; j++) {
            for (len_t i = 0; i < np1 + 1; i++) {
                real_t D_pp_val = amp_scale * getD_pp(ir, i, j);
                
                // Final safety check before filling FVM matrix
                if (std::isnan(D_pp_val) || std::isinf(D_pp_val)) {
                    std::cerr << "FATAL: Attempting to fill NaN/Inf into D11 at ir=" << ir 
                             << ", i=" << i << ", j=" << j << std::endl;
                    throw DREAM::DREAMException("NaN/Inf detected in D_pp during FVM matrix assembly");
                }
                
                D11(ir, i, j) += D_pp_val;
            }
        }
        
        // D22 = D_ξξ (ξ-ξ diffusion at f2 grid points)
        for (len_t j = 0; j < np2 + 1; j++) {
            for (len_t i = 0; i < np1; i++) {
                real_t D_xixi_val = amp_scale * getD_xixi(ir, i, j);
                
                // Final safety check
                if (std::isnan(D_xixi_val) || std::isinf(D_xixi_val)) {
                    std::cerr << "FATAL: Attempting to fill NaN/Inf into D22 at ir=" << ir 
                             << ", i=" << i << ", j=" << j << std::endl;
                    throw DREAM::DREAMException("NaN/Inf detected in D_xixi during FVM matrix assembly");
                }
                
                D22(ir, i, j) += D_xixi_val;
            }
        }
        
        // D12 = D_pξ at p-face (same grid as D11: (np1+1) × np2)
        for (len_t j = 0; j < np2; j++) {
            for (len_t i = 0; i < np1 + 1; i++) {
                real_t val = amp_scale * D_pxi_pface_cache[ir * (np1 + 1) * np2 + i * np2 + j];
                if (std::isnan(val) || std::isinf(val)) {
                    std::cerr << "FATAL: NaN/Inf in D12 (p-face) at ir=" << ir
                             << ", i=" << i << ", j=" << j << std::endl;
                    throw DREAM::DREAMException("NaN/Inf in D_pxi p-face during FVM assembly");
                }
                D12(ir, i, j) += val;
            }
        }
        
        // D21 = D_pξ at ξ-face (same grid as D22: np1 × (np2+1))
        for (len_t j = 0; j < np2 + 1; j++) {
            for (len_t i = 0; i < np1; i++) {
                real_t val = amp_scale * D_pxi_xface_cache[ir * np1 * (np2 + 1) + i * (np2 + 1) + j];
                if (std::isnan(val) || std::isinf(val)) {
                    std::cerr << "FATAL: NaN/Inf in D21 (ξ-face) at ir=" << ir
                             << ", i=" << i << ", j=" << j << std::endl;
                    throw DREAM::DREAMException("NaN/Inf in D_pxi ξ-face during FVM assembly");
                }
                D21(ir, i, j) += val;
            }
        }
        
        // ===== VALIDATION: Print diffusion coefficient stats =====
        // NOTE: This must be done AFTER filling the FVM matrices.
        // Print only when the wave amplitude is actually non-zero. If no waves
        // are injected (A = 0) the operator is identically zero by construction,
        // so the "all coefficients are zero" warning is meaningless — e.g. at
        // startup when injection has not begun yet (--start-inject-time).
        // Stats are printed once at the "off -> on" transition.
        // Caches hold the reference-amplitude operator; stats are scaled to
        // the current amplitude.
        bool wave_on_now = (spectrum ? spectrum->getAmplitude(0) : 0.0) > 1e-30;
        bool state_changed = (validation_state == -1) || ((validation_state == 1) != wave_on_now);
        if (ir == 0 && state_changed) {
            validation_state = wave_on_now ? 1 : 0;
        }
        if (ir == 0 && state_changed && wave_on_now) {
            auto *mg = grid->GetMomentumGrid(ir);
            const len_t np1 = mg->GetNp1();
            const len_t np2 = mg->GetNp2();
            
            real_t max_D11 = 0.0, max_D22 = 0.0, max_D12 = 0.0;
            real_t sum_D11 = 0.0, sum_D22 = 0.0, sum_D12 = 0.0;
            len_t count_nonzero_D11 = 0, count_nonzero_D22 = 0, count_nonzero_D12 = 0;
            
            // D11: p-face grid (np1+1) × np2 — read directly from cache
            for (len_t j = 0; j < np2; j++) {
                for (len_t i = 0; i < np1 + 1; i++) {
                    real_t val = std::abs(D_pp_cache[ir*(np1+1)*np2 + i*np2 + j]);
                    if (val > max_D11) max_D11 = val;
                    sum_D11 += val;
                    if (val > 1e-30) count_nonzero_D11++;
                }
            }
            
            // D22: xi-face grid np1 × (np2+1) — read directly from cache
            for (len_t j = 0; j < np2 + 1; j++) {
                for (len_t i = 0; i < np1; i++) {
                    real_t val = std::abs(D_xixi_cache[ir*np1*(np2+1) + i*(np2+1) + j]);
                    if (val > max_D22) max_D22 = val;
                    sum_D22 += val;
                    if (val > 1e-30) count_nonzero_D22++;
                }
            }
            
            // D12 p-face: (np1+1) × np2 — independent loop, includes boundary i=np1
            for (len_t j = 0; j < np2; j++) {
                for (len_t i = 0; i < np1 + 1; i++) {
                    real_t val = std::abs(D_pxi_pface_cache[ir*(np1+1)*np2 + i*np2 + j]);
                    if (val > max_D12) max_D12 = val;
                    sum_D12 += val;
                    if (val > 1e-30) count_nonzero_D12++;
                }
            }
            
            std::cerr << "\n=== QUASILINEAR DIFFUSION VALIDATION (r=1/" << grid->GetNr() << ") ===" << std::endl;
            std::cerr << "D11 (p-p): max=" << max_D11 * amp_scale << ", sum=" << sum_D11 * amp_scale
                      << ", nonzero=" << count_nonzero_D11 << "/" << ((np1+1)*np2) << std::endl;
            std::cerr << "D22 (ξ-ξ): max=" << max_D22 * amp_scale << ", sum=" << sum_D22 * amp_scale
                      << ", nonzero=" << count_nonzero_D22 << "/" << (np1*(np2+1)) << std::endl;
            std::cerr << "D12 (p-ξ): max=" << max_D12 * amp_scale << ", sum=" << sum_D12 * amp_scale
                      << ", nonzero=" << count_nonzero_D12 << "/" << ((np1+1)*np2) << std::endl;
            
            if (amp_scale * max_D11 < 1e-30 && amp_scale * max_D22 < 1e-30 && amp_scale * max_D12 < 1e-30) {
                std::cerr << "WARNING: All diffusion coefficients are essentially zero!" << std::endl;
                std::cerr << "  Possible causes:" << std::endl;
                std::cerr << "  1. Wave amplitude is too small" << std::endl;
                std::cerr << "  2. Resonance condition not satisfied in the momentum grid" << std::endl;
                std::cerr << "  3. Incorrect plasma parameters (B0, n_e, etc.)" << std::endl;
            } else {
                std::cerr << "✓ Quasilinear diffusion operator is NON-ZERO and active!" << std::endl;
                
                // Additional check: Verify FVM matrix values are finite
                bool fvm_matrix_ok = true;
                for (len_t j = 0; j < np2 && fvm_matrix_ok; j++) {
                    for (len_t i = 0; i < np1 + 1 && fvm_matrix_ok; i++) {
                        if (std::isnan(D11(ir, i, j)) || std::isinf(D11(ir, i, j))) {
                            std::cerr << "ERROR: D11 FVM matrix has NaN/Inf at i=" << i << ", j=" << j << std::endl;
                            fvm_matrix_ok = false;
                        }
                    }
                }
                for (len_t j = 0; j < np2 + 1 && fvm_matrix_ok; j++) {
                    for (len_t i = 0; i < np1 && fvm_matrix_ok; i++) {
                        if (std::isnan(D22(ir, i, j)) || std::isinf(D22(ir, i, j))) {
                            std::cerr << "ERROR: D22 FVM matrix has NaN/Inf at i=" << i << ", j=" << j << std::endl;
                            fvm_matrix_ok = false;
                        }
                        if (j < np2) {
                            if (std::isnan(D12(ir, i, j)) || std::isinf(D12(ir, i, j))) {
                                std::cerr << "ERROR: D12 FVM matrix has NaN/Inf at i=" << i << ", j=" << j << std::endl;
                                fvm_matrix_ok = false;
                            }
                        }
                    }
                }
                if (fvm_matrix_ok) {
                    std::cerr << "✓ FVM diffusion matrices validated (all finite)" << std::endl;
                } else {
                    std::cerr << "✗ FVM diffusion matrices contain invalid values!" << std::endl;
                }
            }
            std::cerr << "==========================================================\n" << std::endl;
        }
        first_rebuild_done = true;
    }
}

namespace {
/**
 * Magnetic geometry of a single flux surface, tabulated in the poloidal
 * angle theta in [0, pi].
 *
 * Throughout DREAM the minimum of |B| is assumed to be at theta = 0 (the
 * outer equatorial plane) and the maximum at theta = pi, with B(theta)
 * monotonically increasing in between (the code already requires a single
 * minimum and maximum of |B| along a field line).
 */
class QLOrbitGeometry {
private:
    static constexpr len_t NTAB = 1025;
    FVM::RadialGridGenerator *rgg;
    len_t ir;
    std::vector<real_t> theta_tab, psi_tab;

public:
    real_t Bmin, Bmax;

    QLOrbitGeometry(FVM::RadialGridGenerator *rgg_in, len_t ir_in, real_t Bmin_in, real_t Bmax_in)
        : rgg(rgg_in), ir(ir_in), Bmin(Bmin_in), Bmax(Bmax_in) {

        theta_tab.resize(NTAB);
        psi_tab.resize(NTAB);

        for (len_t k = 0; k < NTAB; k++) {
            real_t th = M_PI*real_t(k)/real_t(NTAB-1);
            theta_tab[k] = th;
            psi_tab[k]   = rgg->BAtTheta(ir, th)/Bmin;
        }

        // The inversion below assumes a monotonic B(theta) on [0, pi]. If
        // that is not the case, the table is sorted by psi (the mapping is
        // then no longer one-to-one and the result is only approximate).
        if (!std::is_sorted(psi_tab.begin(), psi_tab.end())) {
            std::vector<std::pair<real_t, real_t> > tmp(NTAB);
            for (len_t k = 0; k < NTAB; k++)
                tmp[k] = std::make_pair(psi_tab[k], theta_tab[k]);
            std::sort(tmp.begin(), tmp.end());
            for (len_t k = 0; k < NTAB; k++) {
                psi_tab[k]   = tmp[k].first;
                theta_tab[k] = tmp[k].second;
            }
        }
    }

    real_t B(real_t theta) const  { return rgg->BAtTheta(ir, theta); }
    real_t J(real_t theta) const  { return rgg->JacobianAtTheta(ir, theta); }
    real_t psi(real_t theta) const { return rgg->BAtTheta(ir, theta)/Bmin; }

    /**
     * Invert psi(theta) on [0, pi].
     */
    real_t thetaAtPsi(real_t psi_val) const {
        if (psi_val <= psi_tab.front()) return 0.0;
        if (psi_val >= psi_tab.back())  return M_PI;

        len_t lo = 0, hi = NTAB-1;
        while (hi - lo > 1) {
            len_t mid = (lo + hi)/2;
            if (psi_tab[mid] <= psi_val) lo = mid;
            else hi = mid;
        }
        real_t dp = psi_tab[hi] - psi_tab[lo];
        real_t f  = (dp > 0) ? (psi_val - psi_tab[lo])/dp : 0.0;
        return theta_tab[lo] + f*(theta_tab[hi] - theta_tab[lo]);
    }

    /**
     * sqrt(1 - a*psi) = |xi| (with a = 1 - xi0^2).
     */
    static real_t xiAbs(real_t psi_val, real_t a) {
        real_t v = 1.0 - a*psi_val;
        return (v > 0) ? std::sqrt(v) : 0.0;
    }

    /**
     * Bounce weight, proportional to the phase-space metric sqrt(g)
     * (the constants p^2/2 and 2*pi cancel in the bounce average).
     */
    real_t weight(real_t theta, real_t a) const {
        real_t xi = xiAbs(psi(theta), a);
        if (xi < 1e-10) xi = 1e-10;
        return B(theta)/xi*J(theta);
    }
};

/**
 * Bounce normalisation V = \oint dl/|v_parallel|, in units of the sqrt(g)
 * measure (i.e. V = \int w dtheta).
 *
 *  - Passing orbits: the orbit consists of two identical halves, so
 *    V = int_0^pi w dtheta and the numerator is accumulated over roots in
 *    [0, pi] only (the factor 2 cancels).
 *
 *  - Trapped orbits: the particle moves in both directions along the field
 *    line, and the bounce average is summed over sigma = +-1. With
 *    V = 2 int_0^{theta_b} w dtheta, the numerator (which contains both
 *    sigma) gives the correctly normalised average.
 */
real_t QLOrbitNormalization(const QLOrbitGeometry &geo, real_t xi0, bool trapped, real_t thetaB) {
    const real_t a = 1.0 - xi0*xi0;
    real_t V = 0;

    if (!trapped) {
        // Trapezoidal rule on [0, pi]. The integrand is smooth for passing
        // orbits away from the trapped boundary.
        const len_t n = 256;
        real_t wsum = 0;
        for (len_t k = 0; k <= n; k++) {
            real_t th = M_PI*real_t(k)/real_t(n);
            real_t w  = geo.weight(th, a);
            wsum += (k == 0 || k == n) ? 0.5*w : w;
        }
        V = wsum*(M_PI/real_t(n));
    } else {
        // Substitution theta = thetaB*(1-u^2), which removes the 1/sqrt
        // singularity of the weight at the turning point.
        const len_t n = 128;
        for (len_t k = 0; k < n; k++) {
            real_t u  = (real_t(k) + 0.5)/real_t(n);
            real_t th = thetaB*(1.0 - u*u);
            V += geo.weight(th, a)*2.0*thetaB*u;
        }
        V *= 1.0/real_t(n);
        V *= 2.0;   // two directions of motion
    }

    return V;
}

/**
 * Solve the resonance condition for psi = B/B_min,
 *
 *   R(psi) = omega*gamma - k_par*c*p*sigma*sqrt(1-a*psi) - n*omega_c,min*psi.
 *
 * Returns the number of roots (0, 1 or 2) written to psi_roots, or -1 if the
 * resonance condition is independent of psi and satisfied identically (which
 * happens only in degenerate cases, e.g. n = 0 and |xi0| = 1).
 */
int_t SolveQLResonancePsi(
    real_t omega, real_t gamma, real_t p, real_t kpar, real_t a, int_t sigma,
    real_t omega_c_min, int_t n, bool scaled, real_t kappa, real_t psi_roots[3]
) {
    const real_t c_light = 2.99792458e8;
    const real_t A  = kpar*c_light*p*real_t(sigma);   // reference k_par * v
    const real_t C  = real_t(n)*omega_c_min;          // multiplies psi
    const real_t wg = omega*gamma;

    // k_parallel is either constant (A) or proportional to B (kappa*A*psi)
    const real_t kA = scaled ? kappa*A : A;

    // ---- |xi0| = 1 (a = 0): R is linear in psi ----
    if (a < 1e-12) {
        if (!scaled) {
            if (std::abs(C) > 1e-30) {
                psi_roots[0] = (wg - A)/C;
                return 1;
            }
            if (std::abs(wg - A) < 1e-6*std::abs(wg) + 1e-30)
                return -1;
            return 0;
        } else {
            real_t den = kA + C;
            if (std::abs(den) > 1e-30) {
                psi_roots[0] = wg/den;
                return 1;
            }
            if (std::abs(wg) < 1e-6*(std::abs(kA) + std::abs(C)) + 1e-30)
                return -1;
            return 0;
        }
    }

    // ---- Landau/transit-time interaction (n = 0), k_par constant ----
    if (!scaled && std::abs(C) < 1e-30) {
        if (std::abs(A) < 1e-30)
            return 0;
        real_t s = wg/A;
        if (s < 0)
            return 0;
        psi_roots[0] = (1.0 - s*s)/a;
        return 1;
    }

    if (!scaled) {
        // R = wg - A*sqrt(1-a*psi) - C*psi  ->  quadratic in psi
        const real_t c2 = C*C;
        const real_t c1 = A*A*a - 2.0*wg*C;
        const real_t c0 = wg*wg - A*A;
        real_t disc = c1*c1 - 4.0*c2*c0;

        if (disc < 0)
            return 0;

        real_t sq = std::sqrt(disc);
        psi_roots[0] = (-c1 + sq)/(2.0*c2);
        psi_roots[1] = (-c1 - sq)/(2.0*c2);
        return 2;
    }

    // ---- k_par proportional to B: R = wg - kA*psi*sqrt(1-a*psi) - C*psi ----
    if (std::abs(kA) < 1e-30) {
        // R = wg - C*psi
        if (std::abs(C) > 1e-30) {
            psi_roots[0] = wg/C;
            return 1;
        }
        return (std::abs(wg) < 1e-30) ? -1 : 0;
    }

    // (wg - C*psi)^2 = kA^2 psi^2 (1 - a*psi)
    //  kA^2 a psi^3 + (C^2 - kA^2) psi^2 - 2 wg C psi + wg^2 = 0
    const real_t c3 = kA*kA*a;
    const real_t c2 = C*C - kA*kA;
    const real_t c1 = -2.0*wg*C;
    const real_t c0 = wg*wg;

    real_t x0, x1, x2;
    int_t nc = (int_t)gsl_poly_solve_cubic(c2/c3, c1/c3, c0/c3, &x0, &x1, &x2);

    psi_roots[0] = x0;
    if (nc > 1) psi_roots[1] = x1;
    if (nc > 2) psi_roots[2] = x2;

    return nc;
}

} // anonymous namespace

/**
 * Zero the cached coefficient arrays of one flux surface.
 */
void QuasilinearDiffusionTerm::zeroCoefficientCaches(len_t ir) {
    auto *mg = grid->GetMomentumGrid(ir);
    const len_t np1 = mg->GetNp1();
    const len_t np2 = mg->GetNp2();

    const len_t n1 = (np1 + 1)*np2;
    const len_t n2 = np1*(np2 + 1);

    for (len_t i = 0; i < n1; i++) {
        D_pp_cache[ir*n1 + i] = 0.0;
        D_pxi_pface_cache[ir*n1 + i] = 0.0;
    }
    for (len_t i = 0; i < n2; i++) {
        D_pxi_xface_cache[ir*n2 + i] = 0.0;
        D_xixi_cache[ir*n2 + i] = 0.0;
    }
}

/**
 * Average cell-centred coefficients onto the p- and xi-faces of the FVM
 * diffusion term.
 */
void QuasilinearDiffusionTerm::fillFacesFromCellCentres(
    len_t ir, const real_t *Dpp_cc, const real_t *Dpx_cc, const real_t *Dxx_cc
) {
    auto *mg = grid->GetMomentumGrid(ir);
    const len_t np1 = mg->GetNp1();
    const len_t np2 = mg->GetNp2();

    const len_t n1 = (np1 + 1)*np2;
    const len_t n2 = np1*(np2 + 1);

    // p-faces: D11 (D_pp) and D12 (D_p_xi)
    for (len_t j = 0; j < np2; j++) {
        for (len_t i = 0; i < np1 + 1; i++) {
            real_t dpp, dpx;
            if (i == 0) {
                dpp = Dpp_cc[j];
                dpx = Dpx_cc[j];
            } else if (i == np1) {
                dpp = Dpp_cc[(np1-1)*np2 + j];
                dpx = Dpx_cc[(np1-1)*np2 + j];
            } else {
                dpp = 0.5*(Dpp_cc[(i-1)*np2 + j] + Dpp_cc[i*np2 + j]);
                dpx = 0.5*(Dpx_cc[(i-1)*np2 + j] + Dpx_cc[i*np2 + j]);
            }
            D_pp_cache[ir*n1 + i*np2 + j] = dpp;
            D_pxi_pface_cache[ir*n1 + i*np2 + j] = dpx;
        }
    }

    // xi-faces: D22 (D_xi_xi) and D21 (D_xi_p)
    for (len_t j = 0; j < np2 + 1; j++) {
        for (len_t i = 0; i < np1; i++) {
            real_t dxx, dpx;
            if (j == 0) {
                dxx = Dxx_cc[i*np2];
                dpx = Dpx_cc[i*np2];
            } else if (j == np2) {
                dxx = Dxx_cc[i*np2 + np2-1];
                dpx = Dpx_cc[i*np2 + np2-1];
            } else {
                dxx = 0.5*(Dxx_cc[i*np2 + j-1] + Dxx_cc[i*np2 + j]);
                dpx = 0.5*(Dpx_cc[i*np2 + j-1] + Dpx_cc[i*np2 + j]);
            }
            D_xixi_cache[ir*n2 + i*(np2+1) + j] = dxx;
            D_pxi_xface_cache[ir*n2 + i*(np2+1) + j] = dpx;
        }
    }
}

/**
 * Calculate the quasi-linear diffusion coefficients on one flux surface.
 *
 * Dispatches to the bounce-averaged evaluation when the flux surface has a
 * magnetic mirror, and to the local (single-point) evaluation otherwise.
 */
void QuasilinearDiffusionTerm::calculateDiffusionCoefficientsReverse(len_t ir) {
    auto *mg = grid->GetMomentumGrid(ir);
    const len_t np1 = mg->GetNp1();
    const len_t np2 = mg->GetNp2();

    // Safety check: ensure grid dimensions match cached dimensions
    if (np1 != np1_cached || np2 != np2_cached) {
        std::cerr << "WARNING: Radial point " << ir << " has different grid dimensions ("
                  << np1 << "x" << np2 << ") than cached ("
                  << np1_cached << "x" << np2_cached << "). Skipping." << std::endl;
        return;
    }

    zeroCoefficientCaches(ir);

    FVM::RadialGrid *rg = grid->GetRadialGrid();
    const real_t Bmin = rg->GetBmin(ir);
    const real_t Bmax = rg->GetBmax(ir);
    const bool symmetric = rg->GetFluxSurfaceAverager()->isGeometrySymmetric();
    const bool hasMirror = (Bmin > 0) && (Bmax/Bmin - 1.0 > 1e-6);

    const len_t numModes = spectrum->getNumModes();

    const bool bounce = hasMirror && symmetric;

    if (!first_rebuild_done) {
        std::cerr << "  Assembling diffusion operator at r=" << ir+1 << "/" << grid->GetNr()
                  << " (" << numModes << " modes x " << harmonicModes.size()
                  << " harmonics, " << (bounce ? "bounce-averaged" : "local") << ")..." << std::endl;
        if (!bounce && hasMirror && !symmetric)
            std::cerr << "    NOTE: flux surface is not up-down symmetric; using the local"
                      << " (non-bounce-averaged) evaluation." << std::endl;
    }

    if (bounce)
        calculateBounceAveragedCoefficients(ir);
    else
        calculateLocalCoefficients(ir);
}

/**
 * Bounce-averaged quasi-linear coefficients (Stage 1).
 *
 * For every (p, xi0) grid point and every wave mode/harmonic, the resonance
 * condition
 *
 *   omega - k_parallel*v_parallel(theta) - n*Omega_ce(B(theta))/gamma = 0
 *
 * is solved for psi = B(theta)/B_min (a quadratic equation). A solution at
 * psi = psi_res means that the particle crosses the resonance at the
 * poloidal position(s) where |B| = psi_res*B_min. The local quasi-linear
 * coefficients are then averaged over the orbit with the bounce weight
 * proportional to sqrt(g) = (p^2/2) B/|xi| J.
 *
 * Passing orbits (|xi0| >= xi0_trapped): single direction of motion, the
 * resonance is crossed on both halves of the torus (factor 2 cancels against
 * the normalisation). Trapped orbits (|xi0| < xi0_trapped): both signs of
 * v_parallel are summed, and the orbit stops at the turning point
 * psi_turn = 1/(1 - xi0^2) where |xi| vanishes.
 *
 * The finite width of each mode in k-space (Delta k) regularises the
 * resonance delta function.
 */
void QuasilinearDiffusionTerm::calculateBounceAveragedCoefficients(len_t ir) {
    auto *mg = grid->GetMomentumGrid(ir);
    const len_t np1 = mg->GetNp1();
    const len_t np2 = mg->GetNp2();

    FVM::RadialGrid *rg = grid->GetRadialGrid();
    FVM::RadialGridGenerator *rgg = rg->GetRadialGridGenerator();

    const real_t Bmin = rg->GetBmin(ir);
    const real_t Bmax = rg->GetBmax(ir);
    const real_t psiMax = Bmax/Bmin;

    // If the spectrum is specified at the magnetic axis (B = B0), the local
    // parallel wavenumber is k_par(theta) = k_par,core * B(theta)/B0, i.e.
    // k_par*R = const. With psi = B/Bmin this is k_par = kappa*psi*k_par,core.
    const real_t kpar_ref_field = omega_kpar ? ref_B : fallback_B0;
    const real_t kpar_kappa = (scale_kpar && kpar_ref_field > 0)
                              ? Bmin/kpar_ref_field : 1.0;

    // Trapped-passing boundary in xi0
    real_t xi0T = 0.0;
    if (Bmin > 0 && Bmax > Bmin)
        xi0T = std::sqrt(std::max((real_t)0.0, 1.0 - Bmin/Bmax));

    QLOrbitGeometry geo(rgg, ir, Bmin, Bmax);

    const len_t numModes = spectrum->getNumModes();

    // Spectral measure, same convention as in calculateLocalCoefficients()
    len_t num_k = spectrum->getNumK();
    len_t num_ktheta = spectrum->getNumKtheta();
    real_t dk = num_k > 1 ? (spectrum->getK(1) - spectrum->getK(0)) : 1.0;
    real_t cos_theta_min = std::cos(spectrum->getKtheta(0));
    real_t cos_theta_max = std::cos(spectrum->getKtheta(num_k*(num_ktheta-1)));
    real_t dcos_theta = num_ktheta > 1 ? std::abs(cos_theta_max - cos_theta_min)/num_ktheta : 1.0;
    real_t cell_area = 2.0*M_PI*dk*dcos_theta;

    // For the (omega,k_parallel) spectrum the resonance window is set by the
    // parallel-wavenumber spacing (the frequency column barely moves p_res).
    real_t dk_mode = dk;
    if (omega_kpar) {
        len_t nw = spectrum->getNumKtheta();
        dk_mode = (spectrum->getNumModes() > nw)
                  ? std::abs(spectrum->getKpar(nw) - spectrum->getKpar(0)) : dk;
        if (!(dk_mode > 0)) dk_mode = dk;
    }

    constexpr real_t m_e      = 9.1094e-31;
    constexpr real_t c        = 2.99792458e8;
    constexpr real_t eps0     = 8.854187817e-12;
    constexpr real_t e_charge = 1.60217662e-19;

    const real_t omega_c_min = e_charge*Bmin/m_e;

    std::vector<real_t> Dpp(np1*np2, 0.0), Dpx(np1*np2, 0.0), Dxx(np1*np2, 0.0);

    len_t nResonances = 0;

    for (len_t j = 0; j < np2; j++) {
        const real_t xi0 = mg->GetP2(j);
        const real_t a   = 1.0 - xi0*xi0;

        const bool trapped = (std::abs(xi0) < xi0T);

        real_t psiTurn = psiMax;
        if (trapped) {
            if (!(a > 0))
                continue;       // deeply trapped at the bottom of the well
            psiTurn = 1.0/a;
            if (psiTurn > psiMax) psiTurn = psiMax;
        }

        const real_t thetaB = trapped ? geo.thetaAtPsi(psiTurn) : M_PI;
        if (trapped && thetaB < 1e-4)
            continue;           // orbit shrinks to a point

        const real_t V = QLOrbitNormalization(geo, xi0, trapped, thetaB);
        if (!(V > 1e-30))
            continue;

        const int_t sig0   = (xi0 >= 0) ? +1 : -1;
        const int_t nsigma = trapped ? 2 : 1;

        for (len_t i = 0; i < np1; i++) {
            const real_t p = mg->GetP1(i);
            if (!(p > 0))
                continue;

            const real_t gamma = std::sqrt(1.0 + p*p);
            const real_t u = p/gamma;   // v/c

            for (len_t m = 0; m < numModes; m++) {
                const real_t amplitude = spectrum->getAmplitude(m);
                if (amplitude < 1e-30)
                    continue;

                const real_t k       = spectrum->getK(m);
                const real_t theta_k = spectrum->getKtheta(m);
                const real_t omega   = omega_kpar ? spectrum->getOmega(m)
                                                  : omega_cache[ir*numModes + m];
                if (!(omega > 0))
                    continue;

                const real_t kpar = omega_kpar ? spectrum->getKpar(m)
                                               : k*std::cos(theta_k);
                real_t vg = 0.0;
                if (!omega_kpar)
                    vg = dispersion[ir]->calculateGroupVelocity(k, theta_k);

                for (int n : harmonicModes) {
                    for (int_t isig = 0; isig < nsigma; isig++) {
                        const int_t sigma = trapped ? ((isig == 0) ? +1 : -1) : sig0;
                        const real_t A = kpar*c*p*real_t(sigma);
                        const real_t C = real_t(n)*omega_c_min;

                        real_t psi_roots[3];
                        int_t nroots = SolveQLResonancePsi(
                            omega, gamma, p, kpar, a, sigma, omega_c_min, n,
                            scale_kpar, kpar_kappa, psi_roots
                        );

                        // Degenerate case: the resonance condition does not
                        // depend on psi and is satisfied along the whole
                        // orbit (only n = 0 with |xi0| = 1).
                        if (nroots < 0) {
                            const real_t xi_loc = real_t(sigma)*QLOrbitGeometry::xiAbs(1.0, a);

                            real_t k_l = k, th_l = theta_k, vg_l = vg, kperp_l = 0.0;
                            WhistlerDispersion *disp_l = dispersion[ir];
                            WaveParticleCoupling *coup_l = coupling[ir];
                            if (omega_kpar &&
                                !interpolateWave(ir, m, 1.0, k_l, th_l, kperp_l, vg_l,
                                                 disp_l, coup_l))
                                continue;

                            real_t bracket = 0.0, den = 1.0;
                            if (omega_kpar)
                                coup_l->calculateBracketAndDen(
                                    p, xi_loc, omega, k_l, th_l, vg_l, n, *disp_l,
                                    bracket, den
                                );
                            else
                                coup_l->calculateBracketAndDen(
                                    p, xi_loc, k_l, th_l, n, *disp_l, bracket, den
                                );
                            if (!(den > 0))
                                continue;

                            real_t E_k_sq = 4.0*amplitude*m_e*c*c/(eps0*den);
                            real_t contrib = bracket*E_k_sq
                                *(omega_kpar ? mode_weight[m] : k*k*cell_area);
                            if (!std::isfinite(contrib))
                                continue;

                            real_t kpar_loc = scale_kpar ? kpar_kappa*kpar : kpar;
                            real_t kpar_v_over_omega = kpar_loc*u*c/omega;
                            real_t geom = -xi_loc + kpar_v_over_omega;
                            real_t s2 = 1.0 - xi_loc*xi_loc;

                            Dpp[i*np2 + j] += s2*contrib;
                            Dpx[i*np2 + j] += std::sqrt(std::max((real_t)0.0, s2))*geom*contrib;
                            Dxx[i*np2 + j] += geom*geom*contrib;
                            nResonances++;
                            continue;
                        }

                        for (int_t r = 0; r < nroots; r++) {
                            const real_t psi_r = psi_roots[r];

                            if (!(psi_r >= 1.0) || !(psi_r <= psiTurn))
                                continue;

                            const real_t sq = QLOrbitGeometry::xiAbs(psi_r, a);
                            if (!(sq > 1e-8))
                                continue;

                            // Local parallel wavenumber at the resonance point
                            const real_t kpar_r = scale_kpar ? kpar_kappa*psi_r*kpar : kpar;

                            // Verify against the original (non-squared) equation
                            real_t R = omega*gamma - kpar_r*c*p*real_t(sigma)*sq - C*psi_r;
                            if (std::abs(R) > 1e-6*(std::abs(omega*gamma) + std::abs(C)*psi_r + std::abs(kpar_r*c*p)) + 1e-30)
                                continue;

                            const real_t xi_r = real_t(sigma)*sq;

                            // Local wave vector at the resonance point.  With
                            // the (omega,k_parallel) spectrum, k_perp follows
                            // from the local dispersion relation; points beyond
                            // the parallel cutoff have no wave and are skipped.
                            real_t k_l = k, th_l = theta_k, vg_l = vg, kperp_l = 0.0;
                            WhistlerDispersion *disp_l = dispersion[ir];
                            WaveParticleCoupling *coup_l = coupling[ir];
                            if (omega_kpar &&
                                !interpolateWave(ir, m, psi_r, k_l, th_l, kperp_l, vg_l,
                                                 disp_l, coup_l))
                                continue;

                            // Width of the resonance in psi, from the finite
                            // k-width of the mode: |R| < Delta k*|dR/dk|/2
                            const real_t dRdpsi = scale_kpar
                                ? -kpar_kappa*A*(sq - a*psi_r/(2.0*sq)) - C
                                : A*a/(2.0*sq) - C;
                            const real_t dRdk = scale_kpar
                                ? gamma*vg_l - kpar_kappa*psi_r*c*p*xi_r*std::cos(th_l)
                                : gamma*vg_l - c*p*xi_r*std::cos(th_l);
                            const real_t deltaR = dk_mode*std::abs(dRdk);
                            real_t dpsi = (std::abs(dRdpsi) > 1e-30)
                                          ? 0.5*deltaR/std::abs(dRdpsi)
                                          : 1e30;

                            real_t psi1 = psi_r - dpsi;
                            real_t psi2 = psi_r + dpsi;
                            if (psi1 < 1.0) psi1 = 1.0;
                            if (psi2 > psiTurn) psi2 = psiTurn;
                            if (!(psi2 > psi1))
                                continue;

                            // psi increases monotonically with theta on
                            // [0, pi], so psi1/psi2 map to theta1/theta2
                            const real_t theta1 = geo.thetaAtPsi(psi1);
                            const real_t theta2 = geo.thetaAtPsi(psi2);
                            if (!(theta2 > theta1))
                                continue;

                            // Integrate the bounce weight over the resonance
                            // window with a midpoint rule (avoids evaluating
                            // the singular weight exactly at a turning point)
                            const len_t NQ = 4;
                            const real_t dth = (theta2 - theta1)/real_t(NQ);
                            real_t wint = 0.0;
                            for (len_t q = 0; q < NQ; q++)
                                wint += geo.weight(theta1 + (real_t(q) + 0.5)*dth, a);
                            wint *= dth;

                            // Local coefficient at the centre of the window
                            const real_t psi_m = 0.5*(psi1 + psi2);
                            const real_t xi_m  = real_t(sigma)*QLOrbitGeometry::xiAbs(psi_m, a);

                            real_t bracket = 0.0, den = 1.0;
                            if (omega_kpar)
                                coup_l->calculateBracketAndDen(
                                    p, xi_m, omega, k_l, th_l, vg_l, n, *disp_l,
                                    bracket, den
                                );
                            else
                                coup_l->calculateBracketAndDen(
                                    p, xi_m, k_l, th_l, n, *disp_l, bracket, den
                                );
                            if (!(den > 0)) continue;

                            real_t E_k_sq = 4.0*amplitude*m_e*c*c/(eps0*den);
                            real_t contrib = bracket*E_k_sq
                                *(omega_kpar ? mode_weight[m] : k*k*cell_area);
                            if (!std::isfinite(contrib)) continue;

                            const real_t kpar_m = scale_kpar ? kpar_kappa*psi_m*kpar : kpar;
                            real_t kpar_v_over_omega = kpar_m*u*c/omega;
                            real_t geom = -xi_m + kpar_v_over_omega;
                            real_t s2 = 1.0 - xi_m*xi_m;

                            // Divide by the mode spacing: with the spectral
                            // measure Delta k already contained in cell_area,
                            // this makes the result independent of the
                            // discretization of the k-grid (delta limit).
                            real_t wgt = omega_kpar ? wint/V : wint/(V*dk);

                            // The local tensor is naturally expressed in the
                            // local (p,xi) basis, whereas the bounce-averaged
                            // equation is written in (p,xi0). Since the QL
                            // operator is the divergence of a flux, its
                            // components transform as a contravariant tensor,
                            //   D^{p xi0} = g*D^{p xi},  D^{xi0 xi0} = g^2*D^{xi xi},
                            // with g = dxi0/dxi = xi/(psi*xi0); D^{pp} is unchanged.
                            const real_t absxi0 = std::max(std::abs(xi0), (real_t)1e-12);
                            const real_t fb = std::sqrt(std::max((real_t)0.0, s2))/(psi_m*absxi0);

                            Dpp[i*np2 + j] += wgt*s2*contrib;
                            Dpx[i*np2 + j] += wgt*std::sqrt(std::max((real_t)0.0, s2))*geom*contrib*fb;
                            Dxx[i*np2 + j] += wgt*geom*geom*contrib*fb*fb;
                            nResonances++;
                        }
                    }
                }
            }
        }
    }

    fillFacesFromCellCentres(ir, Dpp.data(), Dpx.data(), Dxx.data());

    if (!first_rebuild_done)
        std::cerr << "  Total resonance points found: " << nResonances << std::endl;
}

/**
 * Local (single poloidal point) evaluation of the quasi-linear coefficients.
 *
 * This is the original REVERSE implementation: for each wave mode
 * (k, theta_k, n) the exact resonant momentum p is found for every pitch
 * angle xi0, and the contribution is distributed over the neighbouring
 * p-faces. The resonance condition is evaluated at B = B_min, i.e. at the
 * outer equatorial plane where xi0 is defined.
 *
 * It is exact when the flux surface has no magnetic mirror (B_max = B_min),
 * in which case the bounce average trivially reduces to this expression.
 */
void QuasilinearDiffusionTerm::calculateLocalCoefficients(len_t ir) {
    auto *mg = grid->GetMomentumGrid(ir);
    const len_t np1 = mg->GetNp1();
    const len_t np2 = mg->GetNp2();

    const len_t numModes = spectrum->getNumModes();

    // The spectrum is interpreted at B = B0 (magnetic axis). On a flux
    // surface without a mirror the local field is B_min, so the reference
    // k_parallel is rescaled by B_min/B0 (k_parallel*R = const).
    real_t kpar_scale_local = 1.0;
    if (scale_kpar && fallback_B0 > 0) {
        real_t Bmin = grid->GetRadialGrid()->GetBmin(ir);
        if (Bmin > 0)
            kpar_scale_local = Bmin/fallback_B0;
    }

    // Resonance width parameter (fraction of grid spacing)
    // This controls how wide the resonance peak is spread
    const real_t resonance_width_factor = 0.5;  // 50% of grid spacing
    
    // Progress tracking
    len_t mode_count = 0;
    int total_resonance_points = 0;
    
    // Quadrature weight for ∫ dk d(cos θ_k)
    len_t num_k = spectrum->getNumK();
    len_t num_ktheta = spectrum->getNumKtheta();
    real_t dk = num_k > 1 ? (spectrum->getK(1) - spectrum->getK(0)) : 1.0;
    real_t cos_theta_min = std::cos(spectrum->getKtheta(0));
    real_t cos_theta_max = std::cos(spectrum->getKtheta(num_k * (num_ktheta - 1)));
    real_t dcos_theta = num_ktheta > 1 ? std::abs(cos_theta_max - cos_theta_min) / num_ktheta : 1.0;
    real_t cell_area = 2.0 * M_PI * dk * dcos_theta;   // int d^3k = 2*pi*k^2*dk*dcos(theta) per mode
    
    // Loop over all wave modes
    for (len_t m = 0; m < numModes; m++) {
        real_t k = spectrum->getK(m);
        real_t theta_k = spectrum->getKtheta(m);
        real_t amplitude = spectrum->getAmplitude(m);
        
        if (amplitude < 1e-30) continue;  // Skip negligible modes

        // (omega,k_parallel) parametrization: use the wave vector obtained
        // from the local dispersion relation at psi = 1 (B = B_min).
        real_t vg_m = 0.0, kperp_m = 0.0;
        WhistlerDispersion *disp_m = dispersion[ir];
        WaveParticleCoupling *coup_m = coupling[ir];
        if (omega_kpar &&
            !interpolateWave(ir, m, 1.0, k, theta_k, kperp_m, vg_m, disp_m, coup_m))
            continue;
        
        mode_count++;
        
        // Display progress every 25% (first assembly only)
        if (!first_rebuild_done && (mode_count % (numModes / 4) == 0 || m == numModes - 1)) {
            int percent = static_cast<int>(mode_count * 100.0 / numModes);
            std::cerr << "    Mode progress: " << percent << "% (" << mode_count << "/" << numModes << ")" << std::endl;
        }
        
        // Use cached omega
        // Dispersion relation on this flux surface (uses the local B_min(r)
        // and n_e(r) of surface ir)
        real_t omega = omega_kpar ? spectrum->getOmega(m)
                                  : omega_cache[ir * numModes + m];
        if (!(omega > 0)) continue;
        
        real_t k_parallel = k*std::cos(theta_k);
        
        // Loop over harmonic numbers
        for (int n : harmonicModes) {
            // Sample pitch angle grid points
            for (len_t j = 0; j < np2; j++) {
                real_t xi = mg->GetP2(j);  // xi at cell center
                real_t xi_abs = std::abs(xi);
                
                // Avoid singularities at ξ = ±1
                if (xi_abs > 0.999) continue;
                
                // ⭐ REVERSE APPROACH: Solve for exact resonant p
                std::vector<real_t> resonant_ps = resonanceSolver[ir]->findResonantP(
                    k, theta_k, n, xi, *disp_m, 0.01, 100.0
                );
                
                // DEBUG: Resonance finding (disabled for cleaner output)
                // static std::map<int, int> debug_count_per_harmonic;
                // if (debug_count_per_harmonic.find(n) == debug_count_per_harmonic.end()) {
                //     debug_count_per_harmonic[n] = 0;
                // }
                // 
                // // Only print for xi close to ±1 (within 0.1)
                // bool xi_near_boundary = (std::abs(std::abs(xi) - 1.0) < 0.1);
                // 
                // if (xi_near_boundary && debug_count_per_harmonic[n] < 3 && ir == 0 && m == 0) {
                //     std::cerr << "DEBUG findResonantP: mode=" << m << ", k=" << k << ", theta_k=" << theta_k 
                //               << ", n=" << n << ", xi=" << xi 
                //               << ", found " << resonant_ps.size() << " solutions" << std::endl;
                //     for (auto p_res : resonant_ps) {
                //         std::cerr << "  -> p_res=" << p_res << std::endl;
                //     }
                //     debug_count_per_harmonic[n]++;
                // }
                
                if (resonant_ps.empty()) continue;  // No resonance for this (xi, n)
                
                // Process each resonant momentum
                for (real_t p_res : resonant_ps) {
                    total_resonance_points++;
                    
                    // Find which grid cell contains p_res
                    // p grid is from 0 to np1 (f1 flux faces)
                    len_t i_low = 0;
                    len_t i_high = np1;
                    
                    // Binary search to find the cell
                    while (i_low < i_high - 1) {
                        len_t i_mid = (i_low + i_high) / 2;
                        real_t p_mid = mg->GetP1_f(i_mid);
                        if (p_res < p_mid) {
                            i_high = i_mid;
                        } else {
                            i_low = i_mid;
                        }
                    }
                    
                    // Now p_res is between p[i_low] and p[i_high]
                    real_t p_low = mg->GetP1_f(i_low);
                    real_t p_high = mg->GetP1_f(i_high);
                    real_t dp = p_high - p_low;
                    
                    // Calculate distance from resonant point to grid nodes
                    real_t dist_to_low = std::abs(p_res - p_low);
                    real_t dist_to_high = std::abs(p_res - p_high);
                    
                    // Define resonance width (triangle base)
                    real_t resonance_width = resonance_width_factor * dp;
                    
                    // Calculate triangular weights
                    // Weight is maximum at p_res and decreases linearly to zero at p_res ± width
                    real_t weight_low = 0.0;
                    real_t weight_high = 0.0;
                    
                    if (dist_to_low < resonance_width) {
                        weight_low = 1.0 - dist_to_low / resonance_width;
                    }
                    if (dist_to_high < resonance_width) {
                        weight_high = 1.0 - dist_to_high / resonance_width;
                    }
                    
                    // Normalize weights so they sum to 1
                    real_t weight_sum = weight_low + weight_high;
                    if (weight_sum < 1e-10) continue;  // Too far from resonance
                    
                    weight_low /= weight_sum;
                    weight_high /= weight_sum;
                    
                    // Calculate bracket term and dielectric derivative den
                    real_t bracket = 0.0, den = 1.0;
                    if (omega_kpar)
                        coup_m->calculateBracketAndDen(
                            p_res, xi, omega, k, theta_k, vg_m, n, *disp_m,
                            bracket, den
                        );
                    else
                        coup_m->calculateBracketAndDen(
                            p_res, xi, k, theta_k, n, *disp_m, bracket, den
                        );
                    
                    // Wave electric field energy (paper convention):
                    // |E_kx|^2 = 4 * E_k * m_e c^2 / (eps0 * D), amplitude = E_k,
                    // and D = den (dielectric derivative with frozen polarization)
                    static constexpr real_t m_e = 9.1094e-31;
                    static constexpr real_t c = 2.99792458e8;
                    static constexpr real_t eps0 = 8.854187817e-12;
                    real_t E_k_sq = 4.0 * amplitude * m_e * c * c / (eps0 * den);
                    
                    // Full contribution: bracket × |E_k|² × k² × Δcosθ × weight
                    real_t contrib = bracket * E_k_sq
                        * (omega_kpar ? mode_weight[m] : k * k * cell_area)
                        * weight_sum;
                    
                    // Geometric factor at resonant point
                    real_t gamma = std::sqrt(1.0 + p_res * p_res);
                    real_t v_over_c = p_res / gamma;
                    real_t kpar_v_over_omega = k_parallel * v_over_c * c / omega;
                    real_t geom = -xi + kpar_v_over_omega;
                    real_t sqrt_1mxi2 = std::sqrt(1.0 - xi * xi);
                    real_t contrib_pxi   = sqrt_1mxi2 * geom * contrib;
                    real_t contrib_xixi  = geom * geom * contrib;
                    
                    // ---- D_pp: p-face (i_f, j), f1 grid ----
                    len_t idx_pp_low  = ir * (np1 + 1) * np2 + i_low  * np2 + j;
                    len_t idx_pp_high = ir * (np1 + 1) * np2 + i_high * np2 + j;
                    D_pp_cache[idx_pp_low]  += (1.0 - xi * xi) * contrib * weight_low;
                    D_pp_cache[idx_pp_high] += (1.0 - xi * xi) * contrib * weight_high;
                    
                    // ---- D_pξ: p-face (i_f, j), same face grid as D_pp ----
                    // Stencil reads D12 at interior p-faces (i_f < np1, 0 < j < np2-1)
                    len_t idx_pxi_p_low  = ir * (np1 + 1) * np2 + i_low  * np2 + j;
                    len_t idx_pxi_p_high = ir * (np1 + 1) * np2 + i_high * np2 + j;
                    D_pxi_pface_cache[idx_pxi_p_low]  += contrib_pxi * weight_low;
                    D_pxi_pface_cache[idx_pxi_p_high] += contrib_pxi * weight_high;
                    
                    // ---- D_ξξ and D_pξ: ξ-face (i_cell, j_f), f2 grid ----
                    // Resonance at cell center j sits between ξ-faces j and j+1.
                    // p_res is between p-faces i_low and i_high → cell center index = i_low
                    len_t i_cell = i_low;
                    len_t idx_xface_j   = ir * np1 * (np2 + 1) + i_cell * (np2 + 1) + j;
                    len_t idx_xface_jp1 = ir * np1 * (np2 + 1) + i_cell * (np2 + 1) + (j + 1);
                    D_xixi_cache[idx_xface_j]       += 0.5 * contrib_xixi;
                    D_xixi_cache[idx_xface_jp1]     += 0.5 * contrib_xixi;
                    D_pxi_xface_cache[idx_xface_j]  += 0.5 * contrib_pxi;
                    D_pxi_xface_cache[idx_xface_jp1] += 0.5 * contrib_pxi;
                }
            }
        }
    }
    
    if (!first_rebuild_done)
        std::cerr << "  Total resonance points found: " << total_resonance_points << std::endl;
    
    // Save current amplitudes for change detection (same as in calculateDiffusionCoefficients)
    if (!last_amplitudes || num_modes_tracked != numModes) {
        if (last_amplitudes) delete[] last_amplitudes;
        last_amplitudes = new real_t[numModes];
        num_modes_tracked = numModes;
    }
    for (len_t m = 0; m < numModes; m++) {
        last_amplitudes[m] = spectrum->getAmplitude(m);
    }
}

/**
 * Build the per-(flux surface, psi, mode) wave-vector table for the
 * (omega, k_parallel) parametrization.
 *
 * Physics: the antenna fixes the frequency omega and the parallel wavenumber
 * spectrum k_parallel,ref at the reference field B_ref.  The toroidal mode
 * number n_phi = k_parallel R is conserved, so at every point of the
 * discharge k_parallel(x) = k_parallel,ref B(x)/B_ref.  The perpendicular
 * wavenumber is NOT a free input: it follows from the local cold-plasma
 * dispersion relation n(omega,theta) cos(theta) = |k_parallel| c / omega,
 * evaluated with the local B and n_e.
 *
 * Along the particle orbit (psi = B/B_min) k_parallel grows while the
 * whistler branch shrinks, and the branch terminates where k_perp -> 0
 * (the parallel cutoff).  Points beyond it are stored as NaN and the
 * corresponding contributions are dropped in the bounce average.
 */
void QuasilinearDiffusionTerm::buildWaveTables() {
    deleteWaveTables();

    const len_t nr = grid->GetNr();
    FVM::RadialGrid *rg = grid->GetRadialGrid();
    const len_t numModes = spectrum->getNumModes();

    nr_tables = nr;
    psi_grid    = new real_t*[nr];
    npsi_r      = new len_t[nr];
    wave_k      = new real_t**[nr];
    wave_theta  = new real_t**[nr];
    wave_kperp  = new real_t**[nr];
    wave_vg     = new real_t**[nr];
    wave_disp   = new WhistlerDispersion**[nr];
    wave_coupling = new WaveParticleCoupling**[nr];

    if (mode_weight == nullptr)
        mode_weight = new real_t[numModes];
    for (len_t m = 0; m < numModes; m++) {
        real_t w = spectrum->hasModeAux() ? spectrum->getWeight(m) : 1.0;
        mode_weight[m] = (w > 0) ? w : 1.0;
    }

    constexpr real_t e_charge = 1.60217662e-19;
    constexpr real_t m_electron = 9.1094e-31;
    constexpr real_t epsilon_0 = 8.854187817e-12;

    real_t kperp_lo = 1e30, kperp_hi = -1e30;
    real_t psi_cut_lo = 1e30, psi_cut_hi = -1e30;
    len_t n_cut = 0;

    for (len_t ir = 0; ir < nr; ir++) {
        const real_t Bmin = Bmin_r[ir];
        real_t Bmax = (rg != nullptr) ? rg->GetBmax(ir) : Bmin;
        if (!(Bmax > Bmin)) Bmax = Bmin;
        const real_t psiMax = Bmax/Bmin;

        len_t np = (psiMax > 1.0 + 1e-6) ? num_psi : 1;
        if (np < 1) np = 1;
        npsi_r[ir] = np;

        psi_grid[ir]    = new real_t[np];
        wave_k[ir]      = new real_t*[np];
        wave_theta[ir]  = new real_t*[np];
        wave_kperp[ir]  = new real_t*[np];
        wave_vg[ir]     = new real_t*[np];
        wave_disp[ir]   = new WhistlerDispersion*[np];
        wave_coupling[ir] = new WaveParticleCoupling*[np];

        for (len_t j = 0; j < np; j++) {
            const real_t psi = (np > 1)
                ? (1.0 + real_t(j)*(psiMax - 1.0)/real_t(np - 1))
                : 1.0;
            const real_t B = Bmin*psi;
            psi_grid[ir][j] = psi;

            wave_disp[ir][j] = new WhistlerDispersion(
                B, n_e_r[ir], 1836.0, 1.0, use_simple_dispersion, false
            );

            const real_t omega_ce = e_charge*B/m_electron;
            const real_t omega_pe = std::sqrt(
                std::max(n_e_r[ir], (real_t)0.0)*e_charge*e_charge
                / (epsilon_0*m_electron)
            );
            wave_coupling[ir][j] = new WaveParticleCoupling(
                omega_pe, omega_ce, n_e_r[ir]
            );

            wave_k[ir][j]     = new real_t[numModes];
            wave_theta[ir][j] = new real_t[numModes];
            wave_kperp[ir][j] = new real_t[numModes];
            wave_vg[ir][j]    = new real_t[numModes];

            for (len_t m = 0; m < numModes; m++) {
                const real_t om  = spectrum->getOmega(m);
                real_t       kpar = spectrum->getKpar(m);
                if (scale_kpar)
                    kpar *= B/ref_B;

                real_t kperp = NAN, theta = NAN, k = NAN, vg = NAN;
                bool ok = wave_disp[ir][j]->calculateKperpFromOmega(
                    om, kpar, kperp, theta, k
                );

                if (!ok && !apply_cutoff) {
                    // For the comparison run without the cutoff: clamp
                    // |k_parallel| just below the parallel maximum.
                    real_t kpmax = wave_disp[ir][j]->maxKpar(om);
                    if (kpmax > 0) {
                        real_t kp_eff = (kpar >= 0 ? 1.0 : -1.0)*0.999*kpmax;
                        ok = wave_disp[ir][j]->calculateKperpFromOmega(
                            om, kp_eff, kperp, theta, k
                        );
                    }
                }

                if (ok) {
                    wave_k[ir][j][m]     = k;
                    wave_theta[ir][j][m] = (kpar < 0) ? (M_PI - theta) : theta;
                    wave_kperp[ir][j][m] = kperp;
                    wave_vg[ir][j][m]    = wave_disp[ir][j]->calculateGroupVelocityAtOmega(om, k, theta);
                    kperp_lo = std::min(kperp_lo, kperp);
                    kperp_hi = std::max(kperp_hi, kperp);
                } else {
                    wave_k[ir][j][m]     = NAN;
                    wave_theta[ir][j][m] = NAN;
                    wave_kperp[ir][j][m] = NAN;
                    wave_vg[ir][j][m]    = NAN;
                }
            }
        }

        // First psi at which some mode is cut off (for reporting)
        for (len_t m = 0; m < numModes; m++) {
            for (len_t j = 0; j < np; j++) {
                if (std::isnan(wave_k[ir][j][m])) {
                    if (psi_grid[ir][j] < psi_cut_lo) psi_cut_lo = psi_grid[ir][j];
                    if (psi_grid[ir][j] > psi_cut_hi) psi_cut_hi = psi_grid[ir][j];
                    n_cut++;
                    break;
                }
            }
        }

        std::cerr << "  Wave table: r=" << (rg ? rg->GetR(ir) : 0.0)
                  << " m, B_min=" << Bmin << " T, psi=[1, " << psiMax
                  << "], " << np << " psi points" << std::endl;
    }

    wave_tables_built = true;

    if (kperp_hi > kperp_lo)
        std::cerr << "  Local k_perp range over all surfaces/psi: ["
                  << kperp_lo << ", " << kperp_hi << "] m^-1" << std::endl;
    if (n_cut > 0)
        std::cerr << "  Parallel cutoff reached by " << n_cut << " (surface,mode) pairs,"
                  << " first at psi in [" << psi_cut_lo << ", " << psi_cut_hi << "]" << std::endl;

    if (!dump_file.empty())
        dumpWaveTables();
}

/**
 * Free the per-surface/per-psi wave-vector tables.
 */
void QuasilinearDiffusionTerm::deleteWaveTables() {
    if (psi_grid != nullptr) {
        for (len_t ir = 0; ir < nr_tables; ir++) {
            if (wave_disp != nullptr && wave_disp[ir] != nullptr) {
                for (len_t j = 0; j < npsi_r[ir]; j++)
                    delete wave_disp[ir][j];
                delete[] wave_disp[ir];
            }
            if (wave_coupling != nullptr && wave_coupling[ir] != nullptr) {
                for (len_t j = 0; j < npsi_r[ir]; j++)
                    delete wave_coupling[ir][j];
                delete[] wave_coupling[ir];
            }
            if (wave_k != nullptr && wave_k[ir] != nullptr) {
                for (len_t j = 0; j < npsi_r[ir]; j++) {
                    delete[] wave_k[ir][j];
                    delete[] wave_theta[ir][j];
                    delete[] wave_kperp[ir][j];
                    delete[] wave_vg[ir][j];
                }
                delete[] wave_k[ir];
                delete[] wave_theta[ir];
                delete[] wave_kperp[ir];
                delete[] wave_vg[ir];
            }
            delete[] psi_grid[ir];
        }
        delete[] psi_grid;
        delete[] npsi_r;
        delete[] wave_k;
        delete[] wave_theta;
        delete[] wave_kperp;
        delete[] wave_vg;
        delete[] wave_disp;
        delete[] wave_coupling;
        psi_grid = nullptr;
        npsi_r = nullptr;
        wave_k = nullptr;
        wave_theta = nullptr;
        wave_kperp = nullptr;
        wave_vg = nullptr;
        wave_disp = nullptr;
        wave_coupling = nullptr;
    }
    wave_tables_built = false;
    nr_tables = 0;
}

/**
 * Interpolate the local wave vector at psi for mode m on surface ir.
 * The table is linear in psi; the dispersion/coupling objects of the
 * bracketing node are returned so that the caller evaluates the coupling
 * with the local field.
 */
bool QuasilinearDiffusionTerm::interpolateWave(
    len_t ir, len_t m, real_t psi,
    real_t &k, real_t &theta, real_t &kperp, real_t &vg,
    WhistlerDispersion *&disp, WaveParticleCoupling *&coup
) const {
    const len_t np = npsi_r[ir];
    if (np < 1)
        return false;

    real_t p = psi;
    if (p < psi_grid[ir][0]) p = psi_grid[ir][0];
    if (p > psi_grid[ir][np-1]) p = psi_grid[ir][np-1];

    len_t j = 0;
    while (j + 2 < np && psi_grid[ir][j+1] < p) j++;

    if (np == 1 || j + 1 >= np) {
        k = wave_k[ir][j][m];
        if (std::isnan(k)) return false;
        theta  = wave_theta[ir][j][m];
        kperp  = wave_kperp[ir][j][m];
        vg     = wave_vg[ir][j][m];
        disp   = wave_disp[ir][j];
        coup   = wave_coupling[ir][j];
        return true;
    }

    const real_t p0 = psi_grid[ir][j];
    const real_t p1 = psi_grid[ir][j+1];
    const real_t k0 = wave_k[ir][j][m];
    const real_t k1 = wave_k[ir][j+1][m];
    if (std::isnan(k0) || std::isnan(k1))
        return false;

    const real_t t = (p1 > p0) ? (p - p0)/(p1 - p0) : 0.0;
    k     = k0 + t*(k1 - k0);
    theta = wave_theta[ir][j][m] + t*(wave_theta[ir][j+1][m] - wave_theta[ir][j][m]);
    kperp = wave_kperp[ir][j][m] + t*(wave_kperp[ir][j+1][m] - wave_kperp[ir][j][m]);
    vg    = wave_vg[ir][j][m] + t*(wave_vg[ir][j+1][m] - wave_vg[ir][j][m]);
    disp  = wave_disp[ir][j];
    coup  = wave_coupling[ir][j];
    return true;
}

/**
 * Write the local wave-vector table to a CSV file (one row per
 * surface/psi/mode).  Used to inspect the new spectrum.
 */
void QuasilinearDiffusionTerm::dumpWaveTables() const {
    std::ofstream f(dump_file);
    if (!f.is_open()) {
        std::cerr << "WARNING: could not open spectrum dump file '" << dump_file << "'" << std::endl;
        return;
    }

    FVM::RadialGrid *rg = grid->GetRadialGrid();
    const len_t numModes = spectrum->getNumModes();

    f << "ir,r,psi,B,m,kpar,kperp,k,theta,omega,weight,accessible\n";
    for (len_t ir = 0; ir < nr_tables; ir++) {
        const real_t r = rg ? rg->GetR(ir) : 0.0;
        for (len_t j = 0; j < npsi_r[ir]; j++) {
            const real_t psi = psi_grid[ir][j];
            const real_t B = Bmin_r[ir]*psi;
            for (len_t m = 0; m < numModes; m++) {
                real_t kpar = spectrum->getKpar(m);
                if (scale_kpar) kpar *= B/ref_B;
                const bool ok = !std::isnan(wave_k[ir][j][m]);
                f << ir << "," << r << "," << psi << "," << B << "," << m << ","
                  << kpar << "," << wave_kperp[ir][j][m] << ","
                  << wave_k[ir][j][m] << "," << wave_theta[ir][j][m] << ","
                  << spectrum->getOmega(m) << "," << mode_weight[m] << ","
                  << (ok ? 1 : 0) << "\n";
            }
        }
    }
    // Reference-surface spectrum (the antenna definition), rows with ir = -1
    if (omega_kpar) {
        WhistlerDispersion refDisp(ref_B, n_e_r[0], 1836.0, 1.0,
                                   use_simple_dispersion, false);
        for (len_t m = 0; m < numModes; m++) {
            const real_t om   = spectrum->getOmega(m);
            const real_t kpar = spectrum->getKpar(m);
            real_t kperp, theta, k;
            if (!refDisp.calculateKperpFromOmega(om, kpar, kperp, theta, k))
                continue;
            f << -1 << ",-1,1," << ref_B << "," << m << "," << kpar << ","
              << kperp << "," << k << ","
              << ((kpar < 0) ? (M_PI - theta) : theta) << ","
              << om << "," << mode_weight[m] << ",1\n";
        }
    }

    f.close();
    std::cerr << "  Wave-vector table written to " << dump_file << std::endl;
}
