/** Regression tests for limiter stencils in all three coordinate directions. */
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <vector>
#include "AdvectionTerm.hpp"
#include "GeneralAdvectionTerm.hpp"
#include "FVM/Grid/CylindricalRadialGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PCustomGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiCustomGridGenerator.hpp"

namespace {
    using namespace DREAM::FVM;
    using Face = AdvectionInterpolationCoefficient;
    using Row = std::array<real_t,4>;
    constexpr int n = 6;
    constexpr real_t tolerance = 1e-12;

    // All axes have the same number of cells. Probe a line at nonzero
    // transverse indices so that a history shared between radii also fails.
    struct Line {
        fluxGridType axis;
        Face interp;
        UnknownQuantityHandler unknowns;
        real_t *f;
        real_t velocity[n+1][n*(n+1)] = {};
        real_t *A[n+1];

        Line(Grid *g, fluxGridType axis, Face::adv_interpolation method)
            : axis(axis), interp(g,axis) {
            const len_t id = unknowns.InsertUnknown("f","test distribution",g);
            std::vector<real_t> initial(g->GetNCells(),1);
            unknowns.SetInitialValue(id,initial.data());
            f = unknowns.GetUnknownData(id);
            interp.SetUnknownId(id);
            interp.SetInterpolationMethod(method);
            interp.SetJacobianMode(DREAM::OptionConstants::AD_INTERP_JACOBIAN_FULL);
            for (int ir=0; ir<=n; ir++)
                A[ir] = velocity[ir];
        }

        real_t& cell(int k) {
            if (axis == FLUXGRIDTYPE_RADIAL) return f[k*n*n+2*n+2];
            if (axis == FLUXGRIDTYPE_P1) return f[2*n*n+2*n+k];
            return f[2*n*n+k*n+2];
        }

        Row row(int k, Face::adv_interp_mode mode=Face::AD_INTERP_MODE_FULL) {
            const auto *v = interp.GetCoefficient(axis==FLUXGRIDTYPE_RADIAL ? k : 2,
                axis==FLUXGRIDTYPE_P1 ? k : 2, axis==FLUXGRIDTYPE_P2 ? k : 2, mode);
            return {v[0],v[1],v[2],v[3]};
        }

        Row rebuild(int sign, real_t weight=1) {
            for (auto& plane : velocity)
                std::fill_n(plane,n*(n+1),sign);
            interp.SetCoefficient(A,nullptr,&unknowns,weight);
            return row(3);
        }
    };

    bool equal(const Row& a, const Row& b) {
        for (int k=0; k<4; k++)
            if (!(std::abs(a[k]-b[k]) < tolerance)) return false;
        return true;
    }

    bool history(Line& l, int sign) {
        for (int k=0; k<n; k++) l.cell(k) = k+10;
        // A geometry-only rebuild must not consume the initial upwind pass.
        l.interp.SetCoefficient(l.A);
        const Row upwind = sign>0 ? Row{0,1,0,0} : Row{0,0,1,0};
        if (!equal(l.rebuild(sign),upwind)) return false;
        const Row raw = l.rebuild(sign);
        // Change only a value outside the face's stencil.
        l.cell(sign>0 ? 0 : 1) = 25;
        if (equal(raw,upwind) || !equal(raw,l.rebuild(sign,.5))) return false;
        l.cell(sign>0 ? 3 : 2) = sign>0 ? 8 : 16;
        Row mix = l.rebuild(sign,.5);
        for (int k=0; k<4; k++)
            if (!(std::abs(mix[k]-.5*(raw[k]+upwind[k])) < tolerance)) return false;
        if (!equal(mix,l.row(3,Face::AD_INTERP_MODE_JACOBIAN))) return false;
        const Row reverse = l.rebuild(-sign,.5);
        if (!equal(reverse,l.rebuild(-sign))) return false;
        l.rebuild(0);
        for (int k=0; k<n; k++) l.cell(k) = k+10;
        const Row restarted = l.rebuild(-sign,.5);
        if (!equal(restarted,l.rebuild(-sign))) return false;
        // Preserve the flow direction across the rebuild. Otherwise the
        // reversal alone drops the previous weights and masks a stale grid.
        if (equal(l.rebuild(sign),upwind)) return false;
        l.interp.GridRebuilt();
        l.cell(sign>0 ? 3 : 2) = sign>0 ? 8 : 16;
        return equal(l.rebuild(sign,.5),upwind);
    }

    bool bounded(Line& l, int sign) {
        // Cell 2 is eight times as wide as either neighbour. Both signs
        // have theta=8/9. Pick slopes for which the downstream branch wins.
        const int face = sign>0 ? 3 : 2;
        l.rebuild(sign);
        for (int slope : {-1,1}) {
            l.cell(2-sign) = 2-slope;
            l.cell(2) = 2;
            l.cell(2+sign) = 2+.1*slope;
            l.rebuild(sign);
            const Row w = l.row(face);
            real_t value = 0;
            for (int k=0; k<4; k++)
                value += w[k]*l.cell(face-2+k);
            if (!(std::abs(value-l.cell(2+sign)) < tolerance)) return false;
            if (!equal(w,l.row(face,Face::AD_INTERP_MODE_JACOBIAN))) return false;
        }
        return true;
    }

    class DampingProbe : public DREAMTESTS::FVM::GeneralAdvectionTerm {
    public:
        DampingProbe(Grid *g) : GeneralAdvectionTerm(g) { fluxLimiterDampingFactor=.5; }
        real_t weight(UnknownQuantityHandler& u) {
            RebuildFluxLimiterDamping(1,.1,&u);
            return GetFluxLimiterDamping();
        }
    };
}

bool DREAMTESTS::FVM::AdvectionTerm::CheckInterpolation() {
    using namespace DREAM::FVM;
    const real_t edges[] = {0,.125,.1875,.6875,.75,.875,1};
    real_t xi[n+1];
    for (int k=0; k<=n; k++)
        xi[k] = 2*edges[k]-1;
    // The radial generator takes ownership of its input.
    real_t *r = new real_t[n+1];
    std::copy_n(edges,n+1,r);
    auto *rg = new RadialGrid(new CylindricalRadialGridGenerator(r,n,1));
    auto *gen = new PXiGrid::MomentumGridGenerator(new PXiGrid::PCustomGridGenerator(edges,n),
        new PXiGrid::XiCustomGridGenerator(xi,n));
    DREAM::FVM::Grid grid(rg,new PXiGrid::PXiMomentumGrid(gen,0,rg));
    grid.Rebuild(0);
    for (auto axis : {FLUXGRIDTYPE_RADIAL,FLUXGRIDTYPE_P1,FLUXGRIDTYPE_P2})
        for (auto method : {Face::AD_INTERP_SMART,Face::AD_INTERP_MUSCL})
            for (int sign : {-1,1}) {
                Line l(&grid,axis,method);
                if (!bounded(l,sign)) {
                    PrintError("Stretched face failed for axis %d, method %d, sign %d.",axis,method,sign);
                    return false;
                }
                Line fresh(&grid,axis,method);
                if (!history(fresh,sign)) {
                    PrintError("Limiter history failed for axis %d, method %d, sign %d.",axis,method,sign);
                    return false;
                }
            }

    DampingProbe probe(&grid);
    UnknownQuantityHandler u;
    for (int attempt=0; attempt<2; attempt++) {
        u.BeginNonlinearSolve();
        if (probe.weight(u)!=1 || probe.weight(u)!=.5) {
            PrintError("Damping history leaked between nonlinear solves with identical t and dt.");
            return false;
        }
    }
    // With unit flow and a constant distribution, every active interior
    // stencil must reproduce one. Unused stencils must stay cleared.
    for (len_t nx : {16,17}) {
        std::unique_ptr<Grid> g(InitializeGridGeneralRPXi(3,8,nx));
        UnknownQuantityHandler state;
        const len_t id = state.InsertUnknown("f","test distribution",g.get());
        std::vector<real_t> ones(g->GetNCells(),1);
        state.SetInitialValue(id,ones.data());
        bool sawInterior = false;
        for (auto axis : {FLUXGRIDTYPE_P1, FLUXGRIDTYPE_P2, FLUXGRIDTYPE_RADIAL}) {
            std::vector<real_t> plane(9*(nx+1),1);
            real_t *A[] = {plane.data(),plane.data(),plane.data(),plane.data()};
            for (auto method : {Face::AD_INTERP_CENTRED, Face::AD_INTERP_UPWIND,
                    Face::AD_INTERP_UPWIND_2ND_ORDER, Face::AD_INTERP_DOWNWIND,
                    Face::AD_INTERP_QUICK, Face::AD_INTERP_SMART, Face::AD_INTERP_MUSCL,
                    Face::AD_INTERP_OSPRE, Face::AD_INTERP_TCDF}) {
                Face face(g.get(),axis);
                face.SetUnknownId(id);
                face.SetInterpolationMethod(method);
                face.SetJacobianMode(DREAM::OptionConstants::AD_INTERP_JACOBIAN_FULL);
                face.SetCoefficient(A,nullptr,&state);
                face.SetCoefficient(A,nullptr,&state);
                face.SetCoefficient(A,nullptr,&state,.6);
                for (len_t j=1; j<nx; ++j) {
                    const bool mirror = g->IsNegativePitchTrappedIgnorableCell(1,j);
                    const bool interior = mirror && g->IsNegativePitchTrappedIgnorableCell(1,j-1);
                    sawInterior |= interior;
                    const bool skip = (axis==FLUXGRIDTYPE_P1 && mirror) ||
                                      (axis==FLUXGRIDTYPE_P2 && interior);
                    for (auto mode : {Face::AD_INTERP_MODE_FULL, Face::AD_INTERP_MODE_JACOBIAN}) {
                        const real_t *w = face.GetCoefficient(1,3,j,mode);
                        const real_t sum = w[0]+w[1]+w[2]+w[3];
                        if (skip ? (w[0] || w[1] || w[2] || w[3]) : !(std::abs(sum-1)<tolerance)) {
                            PrintError("Unexpected stencil at axis %d, method %d, pitch %d, mode %d.",
                                int(axis),int(method),int(j),int(mode));
                            return false;
                        }
                    }
                }
            }
        }
        if (!sawInterior) {
            PrintError("Test grid has no interior mirrored face.");
            return false;
        }
    }

    PrintOK("SMART and MUSCL limit stretched faces and relax each face independently");
    return true;
}
