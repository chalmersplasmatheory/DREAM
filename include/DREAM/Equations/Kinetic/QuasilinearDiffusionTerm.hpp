#ifndef _DREAM_EQUATIONS_KINETIC_QUASILINEARDIFFUSIONTERM_HPP
#define _DREAM_EQUATIONS_KINETIC_QUASILINEARDIFFUSIONTERM_HPP

#include "DREAM/Constants.hpp"
#include "DREAM/Equations/Kinetic/ResonanceSolver.hpp"
#include "DREAM/Equations/Kinetic/WaveParticleCoupling.hpp"
#include "DREAM/Equations/Kinetic/WhistlerDispersion.hpp"
#include "DREAM/Settings/WaveSpectrum.hpp"
#include "FVM/Equation/DiffusionTerm.hpp"
#include <vector>
#include <string>

namespace DREAM {
    /**
     * Quasi-linear diffusion term from wave-particle interactions.
     * 
     * Implements the diffusion operator:
     *   C[f] = ∂/∂p (D_pp ∂f/∂p + D_pξ ∂f/∂ξ)
     *        + 1/p² ∂/∂ξ (D_pξ p² ∂f/∂p + D_ξξ p² ∂f/∂ξ)
     * 
     * where diffusion coefficients are:
     *   D_pp  = Σ_{n,k} |Ψ_{n,k}|²
     *   D_pξ  = Σ_{n,k} |Ψ_{n,k}|² · (k_∥ v_⊥ / ω)
     *   D_ξξ  = Σ_{n,k} |Ψ_{n,k}|² · (k_∥ v_⊥ / ω)²
     * 
     * The sum is over all wave modes and harmonic numbers at resonance.
     */
    class QuasilinearDiffusionTerm : public FVM::DiffusionTerm {
    private:
        // Wave spectrum (identical on all flux surfaces in the present model)
        WaveSpectrum *spectrum;

        // Plasma response, evaluated separately on every flux surface:
        // the resonance condition uses the local B_min(r) of the surface
        // (Stage 0: instead of the on-axis field B0) and the whistler
        // dispersion uses the local electron density n_e(r).
        WhistlerDispersion **dispersion;      // [nr]
        ResonanceSolver   **resonanceSolver;  // [nr]
        WaveParticleCoupling **coupling;      // [nr]
        real_t *Bmin_r;                       // [nr] B_min used on each surface
        real_t *n_e_r;                        // [nr] density used on each surface
        len_t nr_radius;                      // number of surfaces in the arrays

        bool use_simple_dispersion;
        // Scale k_parallel with the local field, k_parallel(r,theta) =
        // k_parallel,core * B(r,theta)/B0 (i.e. k_parallel*R = const). The
        // spectrum is then interpreted as being specified at B = B0.
        bool scale_kpar;
        real_t fallback_B0;        // settings 'radialgrid/B0' (if B_min unavailable)
        real_t fallback_density;   // settings 'quasilinear/density'

        std::vector<int> harmonicModes;  // List of n values
        
        // Cached dispersion relation results (omega for each mode and surface)
        real_t *omega_cache;  // [nr][numModes]
        bool dispersion_cached;
        
        // Cached diffusion coefficients (for performance)
        real_t *D_pp_cache;        // [nr][np1+1][np2]  — p-face (D11)
        real_t *D_pxi_pface_cache; // [nr][np1+1][np2]  — p-face (D12)
        real_t *D_pxi_xface_cache; // [nr][np1][np2+1]  — ξ-face (D21)
        real_t *D_xixi_cache;      // [nr][np1][np2+1]  — ξ-face (D22)
        
        len_t nr_cached, np1_cached, np2_cached;
        bool first_rebuild_done;  // Flag: true after first Rebuild() call
        bool operator_cached;     // Flag: true if diffusion operator matrices are cached
        
        // Track wave amplitudes to detect changes
        real_t *last_amplitudes;  // [numModes] - stores amplitudes from last calculation
        len_t num_modes_tracked;

        // Rate-limited validation printing: report only on wave on/off transitions
        int validation_state = -1;  // -1 = never printed, 0 = wave off, 1 = wave on

        // Reference amplitude used in the cached operator assembly.
        // The operator is linear in the wave amplitude: D(t) = D_ref * A(t)/A_ref.
        real_t operator_ref_amplitude = 0;
        
        // Time-dependent amplitude control (periodic injection)
        real_t start_inject_time;        // Time to start injection (-1 = immediate)
        real_t inject_cycle_duration;    // Cycle duration (0 = continuous)
        real_t ramp_time;               // Ramp-up duration at start of each ON cycle (0 = immediate)
        real_t base_amplitude;           // Base amplitude when injection is ON

        // ---- (omega, k_parallel) parametrization -------------------------
        // In this mode the antenna frequency is FIXED, k_parallel follows the
        // toroidal mode number (k_parallel ~ B) and k_perp is obtained from
        // the local cold-plasma dispersion relation on every flux surface and
        // at every psi = B/B_min along the orbit.
        bool omega_kpar;
        real_t ref_B;                    // field at which the spectrum is given
        len_t num_psi;                   // psi points per flux surface
        bool apply_cutoff;               // honour the parallel cutoff
        std::string dump_file;           // optional CSV dump of the wave table

        real_t **psi_grid;               // [nr][npsi_r]
        len_t  *npsi_r;                  // [nr]
        real_t ***wave_k;                // [nr][npsi][numModes]
        real_t ***wave_theta;            // [nr][npsi][numModes]
        real_t ***wave_kperp;            // [nr][npsi][numModes]
        real_t ***wave_vg;               // [nr][npsi][numModes]
        WhistlerDispersion   ***wave_disp;      // [nr][npsi]
        WaveParticleCoupling ***wave_coupling;  // [nr][npsi]
        real_t *mode_weight;             // [numModes] (nullptr in the legacy mode)
        bool  wave_tables_built;
        len_t nr_tables;
        
    public:
        /**
         * Constructor (traditional on-the-fly computation).
         *
         * The dispersion relation, resonance solver and wave-particle
         * coupling are constructed per flux surface, using the local
         * minimum magnetic field B_min(r) and (optionally, at the first
         * rebuild) the local density n_e(r). The scalar arguments below
         * are only fallbacks used when those profiles are unavailable.
         */
        QuasilinearDiffusionTerm(
            FVM::Grid *grid,
            WaveSpectrum *spectrum,
            bool use_simple_dispersion,
            bool scale_kpar,
            real_t fallback_B0,
            real_t fallback_density,
            const std::vector<int> &harmonicModes,
            real_t start_inject_time = -1.0,
            real_t inject_cycle_duration = 0.0,
            real_t ramp_time = 0.0,
            bool omega_kpar = false,
            real_t ref_B = 0.0,
            len_t num_psi = 96,
            bool apply_cutoff = true,
            const std::string &dump_file = ""
        );
        
        ~QuasilinearDiffusionTerm();
        
        /**
         * Rebuild diffusion coefficients
         */
        void Rebuild(const real_t t, const real_t dt, FVM::UnknownQuantityHandler *uqh) override;
        

    private:
        /**
         * Allocate one (WhistlerDispersion, ResonanceSolver,
         * WaveParticleCoupling) set per flux surface, using B_min(r) and
         * the currently stored density profile n_e_r.
         */
        void initializePerRadiusObjects();

        /**
         * Free all per-flux-surface objects and the associated arrays.
         */
        void deletePerRadiusObjects();

        /**
         * Refresh n_e_r from the 'n_cold' unknown (if available) and rebuild
         * the per-surface dispersion/coupling objects when the density
         * profile has changed. This is a "Stage 0" approximation: the QL
         * coefficients still use the local density but the operator remains
         * bounce-averaged only through the FVM (Vp) metric.
         */
        void updateDensityProfile(FVM::UnknownQuantityHandler *uqh);

        /**
         * Pre-calculate and cache dispersion relation for all modes
         * (legacy (k,theta_k) parametrization)
         */
        void precalculateDispersion();

        /**
         * Build the per-(flux surface, psi, mode) wave-vector table used by
         * the (omega,k_parallel) parametrization: for every psi = B/B_min
         * along the orbit, invert the local cold-plasma dispersion relation
         * at the fixed frequency omega of the mode and at the local
         * k_parallel = k_parallel,ref * B/ref_B.  Entries beyond the parallel
         * cutoff are stored as NaN.
         */
        void buildWaveTables();

        /**
         * Free the per-surface/per-psi wave-vector tables.
         */
        void deleteWaveTables();

        /**
         * Interpolate the local wave vector at psi for mode m on surface ir.
         * Returns false when the point is outside the propagating region
         * (parallel cutoff), in which case the contribution must be skipped.
         */
        bool interpolateWave(len_t ir, len_t m, real_t psi,
                             real_t &k, real_t &theta, real_t &kperp,
                             real_t &vg,
                             WhistlerDispersion *&disp,
                             WaveParticleCoupling *&coup) const;

        /**
         * Write the local wave-vector table to dump_file (CSV).
         */
        void dumpWaveTables() const;
        
        /**
         * Calculate diffusion coefficients for one flux surface.
         *
         * Dispatches to either the local (single field value) or the
         * bounce-averaged evaluation, depending on whether the flux surface
         * has a magnetic mirror (B_max > B_min) and is up-down symmetric.
         */
        void calculateDiffusionCoefficientsReverse(len_t ir);

        /**
         * Local (single poloidal point) evaluation of the coefficients.
         * Solves the resonance condition for p at each (mode, xi0) using
         * B = B_min (Stage 0). Used when the flux surface has no magnetic
         * mirror, in which case it coincides with the bounce average.
         */
        void calculateLocalCoefficients(len_t ir);

        /**
         * Bounce-averaged evaluation of the coefficients (Stage 1).
         *
         * For every (p, xi0) grid point the resonance condition is solved
         * for the local field strength B(theta) = B_res, which fixes the
         * poloidal position(s) at which the particle crosses the resonance
         * along its orbit. The local QL coefficients are then averaged over
         * the orbit with the bounce weight dl/|v_parallel|, separately for
         * passing and trapped orbits.
         */
        void calculateBounceAveragedCoefficients(len_t ir);

        /**
         * Zero the cached coefficient arrays for the given flux surface.
         */
        void zeroCoefficientCaches(len_t ir);

        /**
         * Average cell-centred coefficients onto the p- and xi-faces used
         * by the FVM diffusion term.
         */
        void fillFacesFromCellCentres(
            len_t ir,
            const real_t *Dpp_cc, const real_t *Dpx_cc, const real_t *Dxx_cc
        );
        
        /**
         * Get cached diffusion coefficient D_pp at grid point
         */
        real_t getD_pp(len_t ir, len_t i, len_t j) const;
        
        /**
         * Get cached diffusion coefficient D_pξ at grid point
         */
        real_t getD_pxi(len_t ir, len_t i, len_t j) const;
        
        /**
         * Get cached diffusion coefficient D_ξξ at grid point
         */
        real_t getD_xixi(len_t ir, len_t i, len_t j) const;
        
    private:
        /**
         * Calculate effective wave amplitude at time t based on periodic injection schedule
         * @param t  Current simulation time
         * @return   Effective amplitude (0 or base_amplitude)
         */
        real_t calculateEffectiveAmplitude(real_t t) const;
    };
}

#endif /* _DREAM_EQUATIONS_KINETIC_QUASILINEARDIFFUSIONTERM_HPP */
