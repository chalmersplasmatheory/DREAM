// Experimental local response of an unresolved, nonrelativistic Maxwellian.
// The electron Landau block conserves momentum. Heavy scatterers are stationary.
#pragma once
#include "ThermalBasis.hpp"
#include <cmath>
#include <stdexcept>
#include <algorithm>
#include <cstddef>
namespace DREAM::ThermalResponse {
using namespace ThermalBasis;
using std::size_t;
constexpr int M=144;
constexpr double step=0.20;
inline double energy(int k) { return 1e-7*std::exp(step*(k+.5)); }
inline double *pitch(double *table,size_t nz,size_t j) { return table+nz+M*(1+2*j); }
inline double *radial(double *table,size_t nz,size_t j) { return pitch(table,nz,j)+M; }
inline size_t size(size_t nz) { return nz+(1+2*nz)*M; }

// In-place Cholesky solve using the lower triangle.
inline double solve(double *A,double *y) {
    for(int i=0;i<N;i++) {
        for(int j=0;j<=i;j++) {
            double q=A[i*N+j];
            for(int k=0;k<j;k++) q-=A[i*N+k]*A[j*N+k];
            if (i==j && !(q>0)) throw std::runtime_error("Invalid thermal collision matrix.");
            A[i*N+j]=(i==j)?std::sqrt(q):q/A[j*N+j];
        }
        y[i]=drive[i];
        for(int k=0;k<i;k++) y[i]-=A[i*N+k]*y[k];
        y[i]/=A[i*N+i];
    }
    double v=0;
    for(int i=N-1;i>=0;i--) {
        for(int k=i+1;k<N;k++) y[i]-=A[k*N+i]*y[k];
        y[i]/=A[i*N+i];
        v+=drive[i]*y[i];
    }
    return v;
}

struct Reference {
    // sigma = Braams(T,ne,Z) times optional Redl multiplier. Its logarithmic
    // partials are w.r.t. ln T, ln ne, Z and ln n_cold at fixed qR.
    double sigma, temp, free, charge, cold;
};

// Redl Eqs. 17-18. The usual DREAM qR is frozen in the Newton linearization.
// Use the high-collisionality limit at zero enclosed current.
inline void redl(Reference &ref,double T,double nc,double Z,double ft,double eps,double qR) {
    if (ft==0 || eps==0 || std::isinf(qR)) return;
    if (!(nc>0 && eps>0 && qR>0)) throw std::runtime_error("Invalid thermal geometry or density.");
    const double L=31.3-std::log(std::sqrt(nc)/T);
    const double nu=6.921e-18*nc*L*Z*qR/(eps*std::sqrt(eps)*T*T);
    if (!std::isfinite(nu) || !(nu>0)) throw std::runtime_error("Invalid Redl collisionality.");
    const double h=std::sqrt(std::max(0.,Z-1.));
    const double a=.25*(1.-.7*ft)*std::sqrt(nu);
    const double s=a*(1.+.45*h), d=.61*(1.-.41*ft)*nu/std::sqrt(Z);
    const double inv=1./(1.+s+d), X=ft*inv;
    const double F=1.-(1.+.21/Z)*X+X*X/Z*(.54-.33*X);
    const double p=(-1.+(-.21+1.08*X-.99*X*X)/Z)*(-X*inv)/F;
    const double logNu=p*(.5*s+d);
    ref.temp+=logNu*(1./L-2.);
    ref.cold+=logNu*(1.-.5/L);
    // sqrt(Z-1) has no finite right derivative at pure Z=1.
    // Keep the residual exact and cap only this Jacobian factor there.
    ref.charge+=logNu/Z + X*(.21-.54*X+.33*X*X)/(Z*Z*F)
        +p*(.225*a/std::max(h,1e-5)-.5*d/Z);
    ref.sigma*=F;
}

// One projection shared by both responses at this radius. The first nz
// table entries are charges, then M energies, then pairs of per-ion curves.
struct AtomicProjection {
    double D[M]={}, R[M]={}, B[M][N], V[M][N], U[M][N], w[M];
    double angular[N*N]={}, energy[N*N]={};
    const double T;
    const bool screened;
    const size_t nz;
    double *const table;
    int used=0;
    AtomicProjection(double T,double ne,bool screened,size_t nz,const double *dens,double *table)
        : T(T), screened(screened), nz(nz), table(table) {
        if (screened) {
            while(used<M && table[nz+used]/T<=100.) ++used;
            for(size_t j=0;j<nz;j++) {
                const double f=dens[j]/ne;
                const double *d=pitch(table,nz,j), *r=radial(table,nz,j);
                for(int k=0;k<used;k++) {
                    D[k]+=f*d[k];
                    R[k]+=f*r[k];
                }
            }
            for(int k=0;k<used;k++) {
                const double z=table[nz+k]/T, x=std::sqrt(z);
                w[k]=2*step/std::sqrt(3.141592653589793)*std::exp(-z);
                for(int i=0;i<N;i++) {
                    double b=0,v=0,u=0;
                    for(int j=N;j>=0;j--) {
                        u=u*x+2*v;
                        v=v*x+b;
                        b=b*x+(j>0?coeff[(j-1)*N+i]:0.);
                    }
                    B[k][i]=b; V[k][i]=v; U[k][i]=u;
                }
                for(int i=0;i<N;i++) for(int j=0;j<=i;j++)
                {
                    angular[i*N+j]+=w[k]*D[k]*B[k][i]*B[k][j];
                    energy[i*N+j]+=w[k]*R[k]*V[k][i]*V[k][j];
                }
            }
        }
    }

    // Contraction with the solution of one angular eigenmode. The
    // sensitivities to speed samples are accumulated before looping over ions.
    struct Sensitivities {
        double dr[M]={}, rr[M]={}, avg=0, dtemp=0;
    };
    void addMode(Sensitivities &s, const double *y, double weight, double lambda) const {
        auto &[dr,rr,avg,dtemp]=s;
        for(int k=0;k<used;k++) {
            double b=0,v=0,u=0;
            for(int i=0;i<N;i++) {
                b+=y[i]*B[k][i]; v+=y[i]*V[k][i]; u+=y[i]*U[k][i];
            }
            dr[k]+=weight*lambda*w[k]*b*b; rr[k]+=weight*w[k]*v*v;
            const double z=table[nz+k]/T;
            const double val=weight*w[k]*(lambda*D[k]*b*b+R[k]*v*v);
            avg+=val;
            dtemp+=z*val-weight*w[k]*std::sqrt(z)*v*(lambda*D[k]*b+R[k]*u);
        }
    }

    void ionDerivatives(const Sensitivities &s, double sigma, double ne, double Z,
                        double dFree, double dCharge, double q, double *deriv) const {
        for(size_t j=0;j<nz;j++) {
            double direct=0;
            const double *d=pitch(table,nz,j), *r=radial(table,nz,j);
            for(int k=0;k<used;k++) direct+=d[k]*s.dr[k]+r[k]*s.rr[k];
            const double z=table[j];
            deriv[j]=sigma/ne*(z*(dFree+(z-Z)*dCharge)-direct/q);
        }
    }
};

// The last two derivative columns are T and n_cold.
inline double evaluate(const Reference &ref,double T,double nc,double ne,double Z,
    double L,double baseLog,bool useRelLog,bool useEnergy,const AtomicProjection &atoms,double *deriv
) {
    if (!(ne>0 && T>0 && Z>0 && L>0 && baseLog>0 && T<=2000.))
        throw std::runtime_error("Thermal response outside its experimental domain.");
    double A[N*N],H[N*N],y[N],y0[N];
    for(int i=0;i<N*N;i++) {
        H[i]=landau[i]+Z*lorentz[i];
        A[i]=baseLog*H[i]+(useEnergy ? deltaEE[i]+Z*deltaEI[i] : 0.)
            +atoms.angular[i]+atoms.energy[i];
    }
    const double q0=solve(H,y0);
    const double q=solve(A,y);
    // Differentiate the two scalar responses with the two primal solutions.
    double p0=0,p=0,h=0;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) {
        const int ij=i*N+j;
        p0+=y0[i]*y0[j]*lorentz[ij];
        p+=y[i]*y[j]*(baseLog*lorentz[ij]+(useEnergy?deltaEI[ij]:0.));
        h+=y[i]*y[j]*(landau[ij]+Z*lorentz[ij]);
    }
    AtomicProjection::Sensitivities s;
    atoms.addMode(s,y,1.,1.);
    const size_t nz=atoms.nz;
    const double ratio=(!atoms.screened && !useEnergy && !useRelLog) ? 1. : L*q/q0;
    const double sigma=ref.sigma*ratio;
    if (!(sigma>0 && std::isfinite(sigma)))
        throw std::runtime_error("Nonpositive or nonfinite thermal conductivity.");
    const double dFree=ref.free-.5/L+(.5*h+s.avg)/q;
    const double dCharge=ref.charge+p0/q0-p/q;
    atoms.ionDerivatives(s,sigma,ne,Z,dFree,dCharge,q,deriv);
    deriv[nz]=sigma/T*(ref.temp+1./L-((useRelLog ? .5 : 1.)*h+s.dtemp)/q);
    deriv[nz+1]=(nc>0)?sigma*ref.cold/nc:0.;
    return sigma;
}
}
