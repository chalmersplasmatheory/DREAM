#ifndef DREAM_MATCHED_AVALANCHE_HPP
#define DREAM_MATCHED_AVALANCHE_HPP

#include "DREAM/config.h"
#include <algorithm>
#include <cmath>
#include <stdexcept>

/**
 * Local stationary number rate. Field magnitudes in V/m, p in m_e*c,
 * rates in 1/s. The fitted coefficients refer to the Full Moller gain
 * with outflow loss. See doc/notes/matched_avalanche.tex for the model.
 */
namespace DREAM { namespace MatchedAvalanche {
    struct Background {
        real_t Ef, pm, width, chi; // FULL field, optimum and pitch response
        real_t fp, xiT, gb, accel, radiation; // e/(m_e*c) and synchrotron frequency
    };

    struct Marginal { real_t E0, G, ell; };
    struct Rate { real_t gamma, slope; };
    struct Collision { real_t D, S; }; // p^3 nu_D/gamma, p^3 nu_s/gamma^2
    struct High { real_t E, gamma, slope; };

    // K = 4*pi*r_e^2*c*n_tot. Sm excludes radiative losses.
    inline Marginal marginal(const Background& b, real_t Sm, real_t K) {
        const real_t F = b.accel*b.Ef, u = 1/std::hypot(1., b.pm);
        const real_t ell = std::sqrt(b.radiation*b.pm/F);
        const real_t C = .756 - .28*b.fp - .72*u - .12*ell - .28*std::log(Sm/(15*K));
        const real_t E0 = b.Ef*std::exp(-b.chi*b.chi*C)*(1-.60*b.chi*u*ell*ell);
        const real_t G = std::pow(K,.60)*std::pow(F,.40)/b.pm * std::exp(
            2.18 - 1.68*b.chi - .26*(1-b.fp)*std::log(b.width/.20) - 2*u*(1-u)
        );
        if (!(E0>0 && G>0 && std::isfinite(E0+G)))
            throw std::domain_error("invalid avalanche zero or marginal slope");
        return {E0,G,ell};
    }

    // Cache collision samples. A change of explicit birth density changes
    // neither the force calculation nor the high-field momentum.
    struct Point {
        real_t p, E, response, C;

        template<class Rates>
        Point(real_t p, const Background& b, const Rates& rates) : p(p) {
            const auto c = rates(p);
            const real_t F = std::sqrt(c.S*(c.D+4*c.S)/b.fp)/(p*p);
            E = F/b.accel;
            const real_t h = .001;
            const auto upper = rates(p*std::exp(h)), lower = rates(p*std::exp(-h));
            const real_t s = std::log(upper.S/lower.S)/(2*h);
            const real_t d = std::log(upper.D/lower.D)/(2*h);
            const real_t z = std::log(c.D/(3*c.S)), x = 1-b.fp;
            const real_t m = b.xiT*b.xiT-.90*x*x;

            // Sparse cubic fits to the reduced toroidal response. L is
            // log(prompt) + .03*C, centered at a representative birth rate.
            const real_t L =
                .010129-.018598*z+.15618*s-.077946*x+.37792*p*p-.25239*p*x
                +.051059*z*x-.12199*z*m+.20035*s*x-.88799*p*p*p-.24359*p*p*z
                -.35017*p*p*s+.693*p*p*x-.10811*p*z*d-.47522*p*x*x+.0063273*z*z*z
                -.022735*z*z*x-.20362*z*s*x+.20877*x*x*x+.57722*x*x*m;
            C = -.30876-.19539*z-.63148*x+1.91*d*x-14.732*p*p*p+32.603*p*p*x
                -21.849*p*x*x+.11746*z*z*x-.97841*z*x*x+4.1351*x*x*x;
            const real_t logh = .006269+.18987*z+.11918*z*z+1.1425*x*x+1.1665*p*p*z
                +.91442*p*p*d-.21512*p*z*z;
            const real_t rho = b.radiation*p*b.gb/F;
            response = std::exp(L-.03*C)*(1-rho*std::exp(logh));
        }

        real_t rate(const Background& b, real_t K) const {
            const real_t eta = K*b.gb/(p*p*b.accel*E);
            const real_t phi = .5*eta*(std::log(eta/2)+.5772156649015329-1.5)-eta*eta/6;
            const real_t den = 1-eta*(std::log(1/p)+C+phi);
            if (!(eta>0 && eta<.20 && den>0 && response>0 && std::isfinite(response+den)))
                throw std::domain_error("invalid high-field response");
            return K*response/(p*p*den);
        }
    };

    // The local right tangent is continued linearly to smaller fields.
    // The positive weights order the four rational Bezier controls.
    inline Rate connect(real_t E, const Background& b, const Marginal& m, const High& high) {
        if (E<=m.E0)
            return {(E-m.E0)*m.G/m.E0, m.G/m.E0};
        const real_t span = high.E-m.E0;
        const real_t Y = span/m.E0, d = Y*m.G/high.gamma, v = span*high.slope/high.gamma;
        real_t a = 1 + Y*std::exp(2.46-3.10*b.chi+1.12*m.ell)
            * std::pow(Y/5,-.20)*std::pow(b.pm/4,.58);
        real_t c = a*std::exp(.27-.35*b.chi-.53/d-.13*b.xiT*b.xiT);
        const real_t guard = std::max(1., d/a+v/c);
        a *= guard;
        c *= guard;
        const real_t t = (E-m.E0)/span, l = (high.E-E)/span;
        const real_t num = t*(d*l*l + (c-v)*t*l + t*t);
        const real_t den = l*l*l + a*t*l*l + c*t*t*l + t*t*t;
        // Derivative in nonnegative Bernstein terms, regular at the zero.
        const real_t w = d*l*l*l*l + 2*(c-v)*t*l*l*l
            + (3+std::max(0.,a*(c-v)-d*c))*t*t*l*l + 2*(a-d)*t*t*t*l + v*t*t*t*t;
        return {high.gamma*num/den, high.gamma*w/(span*den*den)};
    }

    struct Result { real_t zero, gamma, dE, dLogK; };

    template<class Rates>
    Result evaluate(real_t field, real_t pStar, Background b, real_t K, const Rates& rates) {
        const real_t E = std::abs(field);
        // The numerical passing-fraction integral can overshoot unity by
        // roundoff in cylindrical geometry. Keep this correction local.
        if (b.fp>1 && b.fp<=1+1e-10)
            b.fp = 1;
        // Small positive pStar is an extrapolation, not a singularity.
        if (!(pStar>0 && K>0 && b.Ef>0 && b.pm>0 && b.width>0 &&
            b.gb>0 && b.gb<=1+1e-10 && b.fp>0 && b.fp<=1 && b.xiT>=0 && b.xiT<1 && b.chi>0 && b.chi<1 &&
            std::isfinite(E+pStar+K)))
            throw std::domain_error("invalid background or field for matched avalanche");
        const real_t Sm = rates(b.pm).S;
        const Marginal m = marginal(b,Sm,K);
        const real_t join = .5, h = 2.e-4;
        const Point j(join,b,rates);
        if (!(j.E>std::max(m.E0,b.Ef)))
            throw std::domain_error("strong-field join must exceed both threshold fields");
        const bool strong = E>=j.E;
        const real_t p = strong ? pStar : join;
        const Point center = strong ? Point(p,b,rates) : j;
        const Point lo(p*std::exp(-h),b,rates), hi(p*std::exp(h),b,rates);
        auto at = [&](real_t N) {
            const High high = {center.E, center.rate(b,N),
                (lo.rate(b,N)-hi.rate(b,N))/(lo.E-hi.E)};
            if (!(lo.E>hi.E && high.gamma>0 && high.slope>0))
                throw std::domain_error("high-field branch must increase with field");
            if (strong)
                return Rate{high.gamma,high.slope};
            return connect(E,b,marginal(b,Sm,N),high);
        };
        const Rate r = at(K);
        // Only the explicit n_tot derivative. All background coefficients
        // are held fixed, as in the other fluid Jacobian blocks.
        const real_t eps = 1.e-5;
        const real_t dLogK = (at(K*(1+eps)).gamma-at(K*(1-eps)).gamma)/(2*eps);
        if (!(r.slope>0 && std::isfinite(r.slope+r.gamma+dLogK)))
            throw std::domain_error("invalid matched rate or derivative");
        return {m.E0,r.gamma,((field>0)-(field<0))*r.slope,dLogK};
    }
}}
#endif
