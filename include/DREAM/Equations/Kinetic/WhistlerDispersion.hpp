#ifndef _DREAM_EQUATIONS_KINETIC_WHISTLER_DISPERSION_HPP
#define _DREAM_EQUATIONS_KINETIC_WHISTLER_DISPERSION_HPP

#include "DREAM/Constants.hpp"
#include <vector>
#include <string>

namespace DREAM {
    /**
     * Class for solving whistler wave dispersion relations using 
     * the full cold plasma Stix dielectric tensor.
     * 
     * Solves the Appleton-Hartree dispersion relation:
     *   A·n⁴ - B·n² + C = 0
     * where n = kc/ω is the refractive index and A,B,C depend on
     * Stix parameters S, D, P.
     * 
     * For given (k, θ), uses numerical root-finding to invert the
     * dispersion relation and find ω.
     */
    class WhistlerDispersion {
    private:
        // Plasma parameters
        real_t B0;              // Background magnetic field (Tesla)
        real_t density;         // Electron density (m^-3)
        real_t ion_mass_ratio;  // Ion mass / electron mass (e.g., 1836 for protons)
        real_t Zeff;            // Effective ion charge
        
        // Derived parameters
        real_t omega_ce;       // Electron cyclotron frequency (rad/s)
        real_t omega_ci;       // Ion cyclotron frequency (rad/s)
        real_t omega_pe;       // Electron plasma frequency (rad/s)
        real_t omega_pi;       // Ion plasma frequency (rad/s)
        real_t v_A;            // Alfvén velocity (m/s)
        real_t w_factor;       // Simplified dispersion coefficient (legacy)
        
        // Method selection
        bool use_simple_dispersion;
        
        // Physical constants
        static constexpr real_t c = 2.99792458e8;
        static constexpr real_t epsilon0 = 8.854187817e-12;
        static constexpr real_t mu0 = 1.2566370614e-6;
        static constexpr real_t e_charge = 1.60217662e-19;
        static constexpr real_t m_electron = 9.1094e-31;
        
    public:
        WhistlerDispersion(real_t B0_val, real_t density_val, 
                          real_t ion_mass_ratio_val=1836.0, 
                          real_t Zeff_val=1.0,
                          bool use_simple=false,
                          bool verbose=true);
        
        ~WhistlerDispersion();
        
        /**
         * Calculate wave frequency omega for given (k, theta_k)
         * Uses full Stix tensor with numerical inversion, or simplified
         * formula if use_simple_dispersion=true.
         */
        real_t calculateOmega(real_t k, real_t theta) const;
        
        /**
         * Simplified whistler dispersion: ω = k|k_∥| * w
         */
        real_t calculateOmegaSimple(real_t k, real_t theta) const;
        
        /**
         * Inverse simplified dispersion: given ω and k_∥, find k_⊥
         *   ω = k|k_∥|w  =>  k = ω/(|k_∥|w),  k_⊥ = sqrt(k² - k_∥²)
         * Returns a negative value if |k_∥| exceeds the parallel cutoff.
         */
        real_t calculateKperpSimple(real_t omega, real_t k_par) const;

        /**
         * Invert the cold-plasma dispersion relation at FIXED frequency.
         *
         * Given the (fixed) wave frequency omega and the local parallel
         * wavenumber k_par (which follows from the toroidal mode number,
         * k_parallel prop. B), find the small-angle whistler solution
         *
         *   n(omega, theta) cos(theta) = |k_parallel| c / omega,
         *
         * with n^2 the largest positive root of the Appleton-Hartree
         * quadratic.  On return, `theta` is the (absolute) propagation angle
         * in (0, pi/2) and `k` the total wavenumber; the caller sets
         * theta_k = pi - theta when k_parallel < 0.
         *
         * Returns false when the injected branch does not exist, i.e. when
         * |k_parallel| >= k_parallel,max(omega) (the n_perp = 0 parallel
         * cutoff).  The near-resonance-cone branch (k_perp >> k_parallel) is
         * deliberately NOT selected: it is a different, quasi-electrostatic
         * mode that is not the injected one.
         */
        bool calculateKperpFromOmega(real_t omega, real_t kpar,
                                     real_t &kperp, real_t &theta,
                                     real_t &k) const;

        /**
         * Largest parallel wavenumber of the whistler branch at frequency
         * omega: k_parallel,max = n(theta=0) * omega/c.  Returns a negative
         * value when no whistler branch exists at this frequency.
         */
        real_t maxKpar(real_t omega) const;

        real_t calculateGroupVelocity(real_t k, real_t theta) const;

        /**
         * Group velocity d(omega)/dk at a KNOWN frequency, obtained from the
         * implicit function theorem applied to
         *   F(omega,k) = n^2(omega,theta) - (k c / omega)^2 = 0,
         * i.e. v_g = -(dF/dk)/(dF/domega) with dF/domega by a central
         * difference of n^2.  This avoids two additional `calculateOmega`
         * root finds, which matters when the velocity is needed for every
         * (surface, psi, mode) entry of the orbit table.
         */
        real_t calculateGroupVelocityAtOmega(real_t omega, real_t k, real_t theta) const;
        
        void calculatePolarization(real_t omega, real_t k, real_t theta,
                                  real_t &Ex_out, real_t &Ey_out, real_t &Ez_out) const;
        
        real_t calculateDenominator(real_t omega, real_t k, real_t theta) const;
        
        // Accessors
        real_t getOmegaCE() const { return omega_ce; }
        real_t getOmegaCI() const { return omega_ci; }
        real_t getOmegaPE() const { return omega_pe; }
        real_t getOmegaPI() const { return omega_pi; }
        real_t getB0() const { return B0; }
        real_t getDensity() const { return density; }
        
        bool isInWhistlerRange(real_t omega) const;
        void printInfo() const;
        
    private:
        void initializeParameters(bool verbose=true);
        
        /**
         * Calculate Stix parameters S, D, P for cold plasma
         */
        void calculateStixParameters(real_t omega, 
                                    real_t &S, real_t &D, real_t &P) const;
        
        /**
         * Solve Appleton-Hartree quadratic A·n⁴ - B·n² + C = 0
         * Returns all valid positive real roots for n²
         */
        std::vector<real_t> solveRefractiveIndex(real_t omega, real_t theta) const;

        /**
         * Largest positive n^2 root of the Appleton-Hartree quadratic,
         * without any heap allocation.  Returns a negative value when no
         * positive root exists.  Same branch as solveRefractiveIndex().
         */
        real_t refractiveIndexSquaredMax(real_t omega, real_t theta) const;
    };
}

#endif /* _DREAM_EQUATIONS_KINETIC_WHISTLER_DISPERSION_HPP */