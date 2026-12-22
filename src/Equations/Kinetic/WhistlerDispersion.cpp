/**
 * WhistlerDispersion class - Full Stix Dielectric Tensor Implementation
 * 
 * Solves the exact cold plasma dispersion relation using Stix parameters (S, D, P)
 * and the Appleton-Hartree quadratic equation for the refractive index.
 * 
 */

#include "DREAM/Equations/Kinetic/WhistlerDispersion.hpp"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <vector>
#include <complex>

using namespace DREAM;

/**
 * Constructor
 */
WhistlerDispersion::WhistlerDispersion(real_t B0_val, real_t density_val, 
                                      real_t ion_mass_ratio_val, 
                                      real_t Zeff_val,
                                      bool use_simple,
                                      bool verbose)
    : B0(B0_val), density(density_val), 
      ion_mass_ratio(ion_mass_ratio_val), Zeff(Zeff_val),
      use_simple_dispersion(use_simple) {
    
    initializeParameters(verbose);
}

/**
 * Destructor
 */
WhistlerDispersion::~WhistlerDispersion() {
}

/**
 * Initialize derived physical parameters
 */
void WhistlerDispersion::initializeParameters(bool verbose) {
    // Cyclotron frequencies (positive magnitudes)
    omega_ce = e_charge * B0 / m_electron;
    omega_ci = omega_ce / ion_mass_ratio;
    
    // Plasma frequencies
    omega_pe = std::sqrt(density * e_charge * e_charge / (epsilon0 * m_electron));
    
    // Ion density from quasi-neutrality: n_e = Zeff * n_i
    real_t n_ion = density / Zeff;
    real_t m_ion = ion_mass_ratio * m_electron;
    // Assuming singly charged ions for plasma frequency (Z=1 for density calc, Zeff for collisions)
    // If ions have charge Z_i, omega_pi^2 = n_i * (Z_i * e)^2 / (epsilon0 * m_i)
    // For simplicity and standard Stix, we assume Z_i = 1 for the ion species contributing to dispersion
    omega_pi = std::sqrt(n_ion * e_charge * e_charge / (epsilon0 * m_ion));
    
    // Alfvén velocity
    v_A = B0 / std::sqrt(mu0 * n_ion * m_ion);
    
    // Legacy w_factor (kept for backward compatibility if use_simple_dispersion=true)
    w_factor = omega_ce * c * c / (omega_pe * omega_pe);
    
    if (!verbose)
        return;

    if (use_simple_dispersion) {
        std::cout << "WhistlerDispersion initialized (SIMPLIFIED dispersion relation):" << std::endl;
        std::cout << "  Dispersion: ω = k|k_∥| * w" << std::endl;
    } else {
        std::cout << "WhistlerDispersion initialized (Full Stix Dielectric Tensor):" << std::endl;
        std::cout << "  B0 = " << B0 << " T" << std::endl;
        std::cout << "  n_e = " << density << " m^-3" << std::endl;
        std::cout << "  ω_ce = " << omega_ce/(2*M_PI)/1e9 << " GHz" << std::endl;
        std::cout << "  ω_pe = " << omega_pe/(2*M_PI)/1e9 << " GHz" << std::endl;
        std::cout << "  ω_ci = " << omega_ci/(2*M_PI)/1e6 << " MHz" << std::endl;
    }
}

/**
 * Calculate Stix parameters S, D, P for a given frequency omega.
 * Cold plasma approximation.
 */
void WhistlerDispersion::calculateStixParameters(real_t omega, real_t &S, real_t &D, real_t &P) const {
    real_t omega2 = omega * omega;
    
    // Electron contributions
    real_t denom_e = omega2 - omega_ce * omega_ce;
    // Avoid exact resonance singularity (though whistler is below omega_ce)
    if (std::abs(denom_e) < 1e-10 * omega2) denom_e = 1e-10 * omega2; 
    
    // Ion contributions
    real_t denom_i = omega2 - omega_ci * omega_ci;
    if (std::abs(denom_i) < 1e-10 * omega2) denom_i = 1e-10 * omega2;

    // S = 1 - sum( omega_ps^2 / (omega^2 - Omega_s^2) )
    S = 1.0 - (omega_pe * omega_pe) / denom_e - (omega_pi * omega_pi) / denom_i;
    
    // D = sum( (Omega_s / omega) * omega_ps^2 / (omega^2 - Omega_s^2) )
    // Note: Stix convention with positive cyclotron frequencies requires careful sign handling.
    // For electrons (charge -e), the contribution to D is negative.
    // For ions (charge +e), the contribution to D is positive.
    D = - (omega_ce / omega) * (omega_pe * omega_pe) / denom_e 
        + (omega_ci / omega) * (omega_pi * omega_pi) / denom_i;
        
    // P = 1 - sum( omega_ps^2 / omega^2 )
    P = 1.0 - (omega_pe * omega_pe) / omega2 - (omega_pi * omega_pi) / omega2;
}

/**
 * Calculate the refractive index squared (n^2) for a given omega and propagation angle theta.
 * Solves the Appleton-Hartree quadratic equation: A * n^4 - B * n^2 + C = 0
 * 
 * Returns the two roots. For Whistler waves, we typically want the fast/whistler branch.
 */
std::vector<real_t> WhistlerDispersion::solveRefractiveIndex(real_t omega, real_t theta) const {
    std::vector<real_t> n2_roots;
    
    real_t S, D, P;
    calculateStixParameters(omega, S, D, P);
    
    real_t sin_theta = std::sin(theta);
    real_t cos_theta = std::cos(theta);
    real_t sin2 = sin_theta * sin_theta;
    real_t cos2 = cos_theta * cos_theta;
    
    // Coefficients of the quadratic equation A*n^4 - B*n^2 + C = 0
    real_t A = S * sin2 + P * cos2;
    real_t B = (S * S - D * D) * sin2 + P * S * (1.0 + cos2);
    real_t C = P * (S * S - D * D);
    
    // Handle degenerate cases
    if (std::abs(A) < 1e-12) {
        if (std::abs(B) > 1e-12) {
            n2_roots.push_back(C / B);
        }
        return n2_roots;
    }
    
    real_t discriminant = B * B - 4.0 * A * C;
    
    if (discriminant < 0) {
        // No real roots (evanescent wave)
        return n2_roots;
    }
    
    real_t sqrt_disc = std::sqrt(discriminant);
    
    // Two roots for n^2
    real_t n2_1 = (B + sqrt_disc) / (2.0 * A);
    real_t n2_2 = (B - sqrt_disc) / (2.0 * A);
    
    if (n2_1 > 0) n2_roots.push_back(n2_1);
    if (n2_2 > 0 && std::abs(n2_2 - n2_1) > 1e-10) n2_roots.push_back(n2_2);
    
    return n2_roots;
}

/**
 * Calculate wave frequency omega for given (k, theta) using the full Stix tensor.
 * 
 * This is an inverse problem: given k and theta, find omega such that 
 * the refractive index n = k*c/omega matches the cold plasma dispersion.
 * 
 * We use a numerical root-finding approach (Bisection/Brent) on the function:
 * f(omega) = n^2(omega, theta) - (k*c/omega)^2 = 0
 */
real_t WhistlerDispersion::calculateOmega(real_t k, real_t theta) const {
    if (use_simple_dispersion) {
        return calculateOmegaSimple(k, theta);
    }
    
    // Target n^2 as a function of omega
    auto target_n2 = [&](real_t omega) -> real_t {
        real_t kc_omega = (k * c) / omega;
        return kc_omega * kc_omega;
    };
    
    // Residual function: difference between plasma n^2 and target n^2
    // We specifically look for the Whistler branch (Right-hand polarized, usually the larger n^2 root below omega_ce)
    auto residual = [&](real_t omega) -> real_t {
        if (omega <= 0 || omega >= omega_ce) return 1e10; // Whistler exists only for 0 < omega < omega_ce
        
        std::vector<real_t> n2_roots = solveRefractiveIndex(omega, theta);
        if (n2_roots.empty()) return 1e10;
        
        // Select the whistler branch (typically the larger n^2 root, which corresponds to the R-wave/fast mode below omega_ce)
        real_t n2_plasma = *std::max_element(n2_roots.begin(), n2_roots.end());
        
        return n2_plasma - target_n2(omega);
    };
    
    // Search bounds for omega
    // Whistler waves exist between ion cyclotron and electron cyclotron frequencies
    real_t omega_min = 10.0 * omega_ci; 
    real_t omega_max = 0.99 * omega_ce; // Avoid electron cyclotron resonance singularity
    
    // Check if a root exists in the interval
    real_t f_min = residual(omega_min);
    real_t f_max = residual(omega_max);
    
    if (f_min * f_max > 0) {
        // Fallback: If no sign change, try a denser scan to find a bracket
        const int scan_steps = 100;
        real_t d_omega = (omega_max - omega_min) / scan_steps;
        real_t f_prev = f_min;
        real_t w_prev = omega_min;
        bool found_bracket = false;
        
        for (int i = 1; i <= scan_steps; ++i) {
            real_t w_curr = omega_min + i * d_omega;
            real_t f_curr = residual(w_curr);
            if (f_prev * f_curr < 0) {
                omega_min = w_prev;
                omega_max = w_curr;
                f_min = f_prev;
                f_max = f_curr;
                found_bracket = true;
                break;
            }
            f_prev = f_curr;
            w_prev = w_curr;
        }
        
        if (!found_bracket) {
            // std::cerr << "Warning: No whistler root found for k=" << k << ", theta=" << theta*180/M_PI << " deg" << std::endl;
            return -1.0;
        }
    }
    
    // Bisection method to find the root
    const int max_iter = 60;
    const real_t tol = 1e-8 * omega_ce;
    real_t omega_mid = 0.5 * (omega_min + omega_max);
    
    for (int iter = 0; iter < max_iter; ++iter) {
        omega_mid = 0.5 * (omega_min + omega_max);
        real_t f_mid = residual(omega_mid);
        
        if (std::abs(f_mid) < 1e-6 || (omega_max - omega_min) < tol) {
            break;
        }
        
        if (f_min * f_mid < 0) {
            omega_max = omega_mid;
            f_max = f_mid;
        } else {
            omega_min = omega_mid;
            f_min = f_mid;
        }
    }
    
    return omega_mid;
}

/**
 * Legacy simplified dispersion (kept for fallback/testing)
 */
real_t WhistlerDispersion::calculateOmegaSimple(real_t k, real_t theta) const {
    real_t k_parallel = k * std::cos(theta);
    return k * std::abs(k_parallel) * w_factor;
}

/**
 * Group velocity d(omega)/dk, evaluated with a centred finite difference.
 * It enters the quasi-linear resonance denominator |v_g - v_parallel cos(theta_k)|
 * (the Jacobian of the resonance delta function in k-space).
 */
real_t WhistlerDispersion::calculateGroupVelocity(real_t k, real_t theta) const {
    real_t dk = 1e-2*std::abs(k);
    if (dk <= 0) dk = 1e-3;

    real_t klo = k - dk;
    if (klo <= 0) klo = 0.5*dk;
    real_t khi = k + dk;

    real_t wlo = calculateOmega(klo, theta);
    real_t whi = calculateOmega(khi, theta);

    return (whi - wlo)/(khi - klo);
}

// ... (Keep other utility methods like printInfo etc. as they were)
/**
 * Largest positive n^2 root of the Appleton-Hartree quadratic.
 * Allocation-free version of solveRefractiveIndex() (same branch).
 */
real_t WhistlerDispersion::refractiveIndexSquaredMax(real_t omega, real_t theta) const {
    real_t S, D, P;
    calculateStixParameters(omega, S, D, P);

    real_t sin_t = std::sin(theta);
    real_t cos_t = std::cos(theta);
    real_t sin2 = sin_t * sin_t;
    real_t cos2 = cos_t * cos_t;

    real_t A = S * sin2 + P * cos2;
    real_t B = (S * S - D * D) * sin2 + P * S * (1.0 + cos2);
    real_t C = P * (S * S - D * D);

    if (std::abs(A) < 1e-12) {
        if (std::abs(B) < 1e-12)
            return -1.0;
        real_t n2 = C / B;
        return (n2 > 0) ? n2 : -1.0;
    }

    real_t disc = B * B - 4.0 * A * C;
    if (disc < 0)
        return -1.0;

    real_t sq = std::sqrt(disc);
    real_t n2a = (B + sq) / (2.0 * A);
    real_t n2b = (B - sq) / (2.0 * A);
    real_t n2 = std::max(n2a, n2b);
    return (n2 > 0) ? n2 : -1.0;
}

/**
 * Largest parallel wavenumber of the whistler branch at frequency omega:
 *   k_parallel,max = n(theta=0) * omega / c
 * (the point where k_perp = 0).  Returns a negative value when the
 * frequency has no whistler branch.
 */
real_t WhistlerDispersion::maxKpar(real_t omega) const {
    if (!(omega > 0) || omega >= omega_ce)
        return -1.0;

    if (use_simple_dispersion) {
        // omega = k |k_par| w -> at theta = 0, k_par = k and
        // omega = k^2 w  =>  |k_par| = sqrt(omega/w)
        if (w_factor <= 0)
            return -1.0;
        return std::sqrt(omega / w_factor);
    }

    // n(theta -> 0): both roots of the Appleton-Hartree quadratic reduce to
    // the parallel (R/L) modes; take the whistler (larger n^2) one.
    real_t n2 = refractiveIndexSquaredMax(omega, 0.0);
    if (n2 <= 0)
        return -1.0;
    return std::sqrt(n2) * omega / c;
}

/**
 * Inverse of the simplified dispersion: omega = k |k_par| w.
 * Returns k_perp, or a negative value if |k_par| exceeds the cutoff.
 */
real_t WhistlerDispersion::calculateKperpSimple(real_t omega, real_t kpar) const {
    if (!(omega > 0) || !(w_factor > 0) || std::abs(kpar) < 1e-30)
        return -1.0;

    real_t k = omega / (std::abs(kpar) * w_factor);
    if (k <= std::abs(kpar))
        return -1.0;

    return std::sqrt(k * k - kpar * kpar);
}

/**
 * Invert the full dispersion relation at fixed frequency.
 *
 * We look for the small-angle (propagating, antenna-like) whistler branch:
 *   H(theta) = n(omega,theta) cos(theta) - |k_par| c / omega = 0.
 * H(0) = n(theta=0) - n_par > 0 as long as  n_par < k_parallel,max*..., and H
 * decreases to negative values as theta grows (n_par passes through its
 * minimum); the first sign change from + to - is therefore the physical
 * branch.  Beyond that minimum n_par grows again towards the resonance cone,
 * which gives a second, quasi-electrostatic root that we deliberately skip.
 *
 * Returns false when n_par exceeds n(theta=0) (parallel cutoff) or when no
 * sign change is found.
 */
bool WhistlerDispersion::calculateKperpFromOmega(real_t omega, real_t kpar,
                                                 real_t &kperp, real_t &theta,
                                                 real_t &k) const {
    kperp = -1.0; theta = -1.0; k = -1.0;

    if (!(omega > 0) || omega >= omega_ce || std::abs(kpar) < 1e-30)
        return false;

    // Simplified dispersion: closed form
    if (use_simple_dispersion) {
        real_t kp = calculateKperpSimple(omega, kpar);
        if (kp < 0)
            return false;
        k = std::sqrt(kp*kp + kpar*kpar);
        theta = std::acos(std::min((real_t)1.0, std::abs(kpar)/k));
        kperp = kp;
        return true;
    }

    real_t npar = std::abs(kpar) * c / omega;

    // Parallel cutoff: the branch ends where k_perp -> 0.
    real_t n2_0 = refractiveIndexSquaredMax(omega, 0.0);
    if (n2_0 <= 0)
        return false;
    real_t n0 = std::sqrt(n2_0);
    if (npar >= n0)
        return false;

    // Coarse scan for the first sign change of H(theta), theta in (0, pi/2).
    const int N = 64;
    real_t t_lo = 0.0, t_hi = -1.0;
    real_t h_prev = n0 - npar;      // H(0)

    for (int i = 1; i <= N; i++) {
        real_t th = 0.5*M_PI*real_t(i)/real_t(N);
        real_t n2 = refractiveIndexSquaredMax(omega, th);
        if (n2 <= 0)
            continue;               // numerical failure near the cone: skip
        real_t h = std::sqrt(n2)*std::cos(th) - npar;
        if (h_prev > 0.0 && h <= 0.0) {
            t_lo = 0.5*M_PI*real_t(i-1)/real_t(N);
            t_hi = th;
            break;
        }
        h_prev = h;
    }

    if (t_hi < 0.0) {
        // No sign change: either the branch minimum is above npar (no oblique
        // solution at this frequency) or the scan was too coarse.
        return false;
    }

    // Bisection on H(theta)
    for (int it = 0; it < 60; it++) {
        real_t tm = 0.5*(t_lo + t_hi);
        real_t n2 = refractiveIndexSquaredMax(omega, tm);
        if (n2 <= 0)
            return false;
        real_t h = std::sqrt(n2)*std::cos(tm) - npar;
        if (h > 0.0) t_lo = tm;
        else         t_hi = tm;
    }

    theta = 0.5*(t_lo + t_hi);
    real_t n2 = refractiveIndexSquaredMax(omega, theta);
    if (n2 <= 0)
        return false;

    real_t n = std::sqrt(n2);
    k = n * omega / c;
    real_t kp2 = k*k - kpar*kpar;
    kperp = (kp2 > 0) ? std::sqrt(kp2) : 0.0;
    return true;
}

/**
 * Group velocity at a known frequency, from the implicit function theorem:
 *   F(omega,k) = n^2(omega,theta) - (k c / omega)^2,
 *   v_g = -(dF/dk)/(dF/domega).
 * Only two extra evaluations of n^2 are required (for dF/domega).
 */
real_t WhistlerDispersion::calculateGroupVelocityAtOmega(real_t omega, real_t k, real_t theta) const {
    if (!(omega > 0) || !(k > 0))
        return 0.0;

    if (use_simple_dispersion) {
        // omega = k^2 |cos(theta)| w  ->  v_g = 2 k |cos(theta)| w
        return 2.0*k*std::abs(std::cos(theta))*w_factor;
    }

    real_t dFdk = -2.0*k*c*c/(omega*omega);

    real_t h = 1e-5*omega;
    real_t n2p = refractiveIndexSquaredMax(omega + h, theta);
    real_t n2m = refractiveIndexSquaredMax(omega - h, theta);
    if (n2p <= 0 || n2m <= 0)
        return 0.0;

    real_t dFdw = (n2p - n2m)/(2.0*h) + 2.0*k*k*c*c/(omega*omega*omega);
    if (std::abs(dFdw) < 1e-30)
        return 0.0;

    return -dFdk/dFdw;
}
