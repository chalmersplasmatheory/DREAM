// Steady, weak-field test-particle conductivity of a bounce-averaged
// Maxwell-Juttner distribution. This estimates the resolved continuum limit, not a particular
// advection stencil. Do not apply a Redl factor to this subtraction.
#pragma once

#include <gsl/gsl_eigen.h>
#include <gsl/gsl_integration.h>
#include <memory>
#include <utility>
#include <vector>
#include "DREAM/Constants.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "ThermalResponse.hpp"

namespace DREAM::ThermalResponse {
using Spectrum = std::vector<std::pair<double,double>>;

// Positive passing branch, x = xi_0, b = B/B_min, xi^2 = 1-b(1-x^2).
// The odd perturbation vanishes in the trapped region. In the weak form
// the mass is m=d<xi>/dx, and the diffusion metric is (1-x^2)<xi>/(2x).
// Integrating m by parts removes the integrable singularity at the separatrix.
inline Spectrum angularSpectrum(FVM::RadialGrid *grid, len_t ir) {
    const double cut = grid->GetXi0TrappedBoundary(ir);
    if (std::isinf(grid->GetR0()) || cut == 0.)
        return {{1., 1.}};
    if (!(cut > 0 && cut < 1))
        throw std::runtime_error("Invalid trapped-passing boundary.");

    constexpr int K = 8, points = 48;
    double mass[K*K]={}, stiffness[K*K]={}, source[K]={};
    // Integrated shifted Legendre basis. Only the first basis function is
    // nonzero at x=1, where <xi>=1.
    mass[0] = 1.;
    auto meanPitch = [](real_t b,real_t,real_t,void *data) -> real_t {
        return std::sqrt(std::max(0., 1.-b*(*static_cast<double*>(data))));
    };
    using Rule = std::unique_ptr<gsl_integration_glfixed_table,decltype(&gsl_integration_glfixed_table_free)>;
    Rule rule(gsl_integration_glfixed_table_alloc(points),gsl_integration_glfixed_table_free);
    if (!rule) throw std::runtime_error("Pitch quadrature allocation failed.");
    for (int k=0; k<points; k++) {
        double t, w;
        gsl_integration_glfixed_point(0.,1.,k,&t,&w,rule.get());
        const double y=t*t, x=cut+(1.-cut)*y;
        w*=2.*t*(1.-cut);
        double a=1.-x*x;
        const double mu=grid->CalculateFluxSurfaceAverage(
            ir,FVM::FLUXGRIDTYPE_DISTRIBUTION,meanPitch,&a
        );
        double P[K+1]={1.,2.*y-1.}, b[K]={y}, db[K]={1./(1.-cut)};
        for (int i=1;i<K;i++) {
            P[i+1]=((2*i+1)*P[1]*P[i]-i*P[i-1])/(i+1);
            b[i]=(P[i+1]-P[i-1])/(2.*(2*i+1));
            db[i]=P[i]/(1.-cut);
        }
        for (int i=0;i<K;i++) {
            source[i]+=w*x*b[i];
            for (int j=0;j<K;j++) {
                mass[i*K+j]-=w*mu*(db[i]*b[j]+b[i]*db[j]);
                stiffness[i*K+j]+=w*mu*a/(2.*x)*db[i]*db[j];
            }
        }
    }

    // Diagonalize the angular problem once per magnetic surface. Recompute
    // the mass normalization explicitly since the eigensolver overwrites B.
    double copy[K*K], roots[K], vectors[K*K];
    std::copy(mass,mass+K*K,copy);
    auto A=gsl_matrix_view_array(stiffness,K,K), B=gsl_matrix_view_array(copy,K,K);
    auto e=gsl_vector_view_array(roots,K);
    auto V=gsl_matrix_view_array(vectors,K,K);
    auto *ws=gsl_eigen_gensymmv_alloc(K);
    if (!ws) throw std::runtime_error("Pitch eigenproblem allocation failed.");
    const int status=gsl_eigen_gensymmv(&A.matrix,&B.matrix,&e.vector,&V.matrix,ws);
    gsl_eigen_gensymmv_free(ws);
    if (status) throw std::runtime_error("Unable to diagonalize bounce-averaged pitch operator.");
    Spectrum modes;
    for (int k=0;k<K;k++) {
        double norm=0., proj=0.;
        for (int i=0;i<K;i++) {
            proj+=source[i]*vectors[i*K+k];
            for (int j=0;j<K;j++)
                norm+=vectors[i*K+k]*mass[i*K+j]*vectors[j*K+k];
        }
        const double weight=3.*grid->GetFSA_B2(ir)*proj*proj/norm;
        if (!(norm>0 && roots[k]>0 && std::isfinite(weight)))
            throw std::runtime_error("Invalid angular conductivity mode.");
        modes.emplace_back(roots[k],weight);
    }
    return modes;
}

// Test-particle response, with the electron term proportional to n_cold
// and the ion and log terms evaluated from charge moments. In particular
// varying the bulk log does not change the estimate of the grid current.
inline double represented(double T,double nc,double ne,double Z,double L,double Lc,
    OptionConstants::collqty_lnLambda_type mode, const AtomicProjection &atoms,
    const Spectrum &modes, double *deriv
) {
    const bool constant=mode==OptionConstants::COLLQTY_LNLAMBDA_CONSTANT;
    const bool energy=mode==OptionConstants::COLLQTY_LNLAMBDA_ENERGY_DEPENDENT;
    const double f=nc/ne, base=constant?Lc:L;
    if (!(f>0 && base>0) || (!constant && !energy && mode!=OptionConstants::COLLQTY_LNLAMBDA_THERMAL))
        throw std::runtime_error("Invalid cold fraction or kinetic Coulomb logarithm.");

    const auto &m=atoms.speed.value, &dm=atoms.speed.slope;
    double q=0., slopeLog=0., slopeZ=0., electron=0., temp=0.;
    AtomicProjection::Sensitivities s;
    for (const auto &[lambda, weight] : modes) {
        double A[N*N], y[N];
        for (int ij=0;ij<N*N;ij++) {
            const double ee=base*(lambda*m.testPitch[ij]+m.testRadial[ij])
                +(energy ? lambda*m.logPitch[ij]+m.logRadial[ij] : 0.);
            const double ei=lambda*(base*m.lorentz[ij]+(energy?m.deltaEI[ij]:0.));
            A[ij]=f*ee+Z*ei+lambda*atoms.angular[ij]+atoms.energy[ij];
        }
        q+=weight*solve(A,y,m.drive);
        temp+=weight*dm.driveTerm(y);
        atoms.addMode(s,y,weight,lambda);
        for (int i=0;i<N;i++) for (int j=0;j<N;j++) {
            const int ij=i*N+j;
            const double pair=weight*y[i]*y[j];
            const double test=lambda*m.testPitch[ij]+m.testRadial[ij];
            const double dee=base*(lambda*dm.testPitch[ij]+dm.testRadial[ij])
                +(energy ? lambda*dm.logPitch[ij]+dm.logRadial[ij] : 0.);
            const double dei=lambda*(base*dm.lorentz[ij]+(energy?dm.deltaEI[ij]:0.));
            temp-=pair*(f*dee+Z*dei);
            slopeLog+=pair*(f*test+Z*lambda*m.lorentz[ij]);
            slopeZ+=pair*lambda*(base*m.lorentz[ij]+(energy?m.deltaEI[ij]:0.));
            electron+=pair*f*(base*test+(energy?lambda*m.logPitch[ij]+m.logRadial[ij]:0.));
        }
    }
    const double scale=4*M_PI*Constants::eps0*Constants::eps0*
        std::sqrt(32./(Constants::me*Constants::ec))/3.;
    const double sigma=scale*T*std::sqrt(T)*f*q;
    if (!(sigma>0 && std::isfinite(sigma)))
        throw std::runtime_error("Invalid represented conductivity.");
    const double dFree=-1.+(.5*slopeLog+electron+s.avg)/q;
    atoms.ionDerivatives(s,sigma,ne,Z,dFree,-slopeZ/q,q,deriv);
    deriv[atoms.nz]=sigma/T*(1.5+(temp-(constant?.5:1.)*slopeLog-s.dtemp)/q);
    deriv[atoms.nz+1]=sigma/nc*(1.-electron/q);
    return sigma;
}
}
