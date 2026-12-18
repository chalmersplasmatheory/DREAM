/**
 * Implementation of tests for the combined advection & diffusion term.
 */

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>
#include "FVM/Grid/AnalyticBRadialGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiInsertBoundaryLayersGenerator.hpp"
#include "FVM/Equation/AdvectionDiffusionTerm.hpp"
#include "FVM/Matrix.hpp"
#include "FVM/Equation/BoundaryConditions/PXiInternalTrapping.hpp"
#include "FVM/Equation/Operator.hpp"
#include "AdvectionDiffusionTerm.hpp"
#include "GeneralAdvectionTerm.hpp"
#include "GeneralDiffusionTerm.hpp"
#include "GeneralAdvectionDiffusionTerm.hpp"


using namespace DREAMTESTS::FVM;

/**
 * Check if the implementation of the combined advection
 * & diffusion term preserves density.
 */
bool AdvectionDiffusionTerm::CheckConservativity(DREAM::FVM::Grid *grid) {
    bool isConservative = true;

    DREAM::FVM::Operator *Op = new DREAM::FVM::Operator(grid);
    Op->AddTerm(new GeneralAdvectionTerm(grid,1.0));
    Op->AddTerm(new GeneralDiffusionTerm(grid,1.0));
    if(grid->HasTrapped())
        Op->AddBoundaryCondition(new DREAM::FVM::BC::PXiInternalTrapping(grid,Op));
    Op->SetAdvectionBoundaryConditions(
        DREAM::FVM::AdvectionInterpolationCoefficient::AD_BC_DIRICHLET, 
        DREAM::FVM::AdvectionInterpolationCoefficient::AD_BC_DIRICHLET
    );

    const len_t ncells = grid->GetNCells();
    const len_t NNZ_PER_ROW = Op->GetNumberOfNonZerosPerRow();
    DREAM::FVM::Matrix *mat = new DREAM::FVM::Matrix(ncells, ncells, NNZ_PER_ROW);

    /**
     * Successively build
     *
     *   i = 0: Only r-terms
     *   i = 1: Only p1-terms
     *   i = 2: Only p2-terms
     *   i = 3: All terms
     */
    for (len_t i = 0; i < 6; i++) {
        Op->RebuildTerms(5-i, 0, nullptr);
        Op->SetMatrixElements(mat, nullptr);
        mat->Assemble();

        const real_t TOLERANCE = 2*NNZ_PER_ROW*ncells * std::numeric_limits<real_t>::epsilon();

        if (!IsConservative(mat, grid, TOLERANCE)) {
            const char *dim = (i==0?"r" : (i==1?"p1" : (i==2?"p2":"every")));
            this->PrintError("Combined advection-diffusion term is not conservative in '%s' component.", dim);

            isConservative = false;
        }
        mat->Zero();
    }

    delete mat;
    delete Op;

    return isConservative;
}

/**
 * Check that this term is evaluated correctly
 * (we only override it, but don't actually implement it)
 */
bool AdvectionDiffusionTerm::CheckValue(DREAM::FVM::Grid*) {
    return false;
}

/**
 * Isolate the face between radii 0 and 1. Both signs are passing at
 * radius 1 for the selected pitches, but trapped at radial face 2.
 */
bool AdvectionDiffusionTerm::CheckRadialReflection(DREAM::FVM::Grid *grid, bool advection) {
    DREAM::FVM::Operator op(grid);
    if (advection)
        op.AddTerm(new GeneralAdvectionTerm(grid, 1));
    else
        op.AddTerm(new GeneralDiffusionTerm(grid, 1));
    op.AddBoundaryCondition(new DREAM::FVM::BC::PXiInternalTrapping(grid, &op));
    op.RebuildTerms(100, 1, nullptr);

    const len_t np = grid->GetNp1(0), nxi = grid->GetNp2(0), n = grid->GetNCells();
    const len_t nnz = op.GetNumberOfNonZerosPerRow();
    DREAM::FVM::Matrix mat(n, n, nnz);
    op.SetMatrixElements(&mat, nullptr);
    mat.Assemble();
    if (!IsConservative(&mat, grid, 2*n*nnz*std::numeric_limits<real_t>::epsilon()))
        return false;

    bool tested = false;
    for (len_t j = 0; j < nxi/2; j++) {
        if (grid->IsNegativePitchTrappedIgnorableCell(1,j) ||
            !grid->GetVp_fr(1,0,j) || !grid->IsTrapped_fr(2,0,j))
            continue;

        tested = true;
        const len_t m = j*np, p = (nxi-1-j)*np, stride = nxi*np;
        const real_t neg = mat.GetElement(stride+m, m);
        const real_t pos = mat.GetElement(stride+p, p);
        if (!std::isfinite(neg-pos) || !pos || std::abs(neg-pos) > 1e-10*std::abs(pos) ||
            mat.GetElement(stride+p, m) || mat.GetElement(stride+m, p)) {
            PrintError("Radial %s mixes passing branches at j=%zu (negative %g, positive %g).",
                advection ? "advection" : "diffusion", (size_t)j, neg, pos);
            return false;
        }
    }
    if (!tested)
        PrintError("No passing pitch cell with a trapped outer face.");
    return tested;
}

/**
 * Isolate the two pitch faces in a circular field. Check the three
 * outgoing fluxes and differentiate them with respect to the coefficients.
 */
bool AdvectionDiffusionTerm::CheckTrappedPassingFaces() {
    namespace FV = DREAM::FVM;
    namespace PX = DREAM::FVM::PXiGrid;
    using Interp = FV::AdvectionInterpolationCoefficient;

    static const real_t r[] = {0,1}, one[] = {1,1}, zero[] = {0,0};
    auto *profiles = new FV::AnalyticBRadialGridGenerator::shape_profiles{
        2, 2, 2, 2, 2, one, r, zero, r, one, r, zero, r, zero, r
    };
    auto radial = std::make_unique<FV::RadialGrid>(
        new FV::AnalyticBRadialGridGenerator(1, 0.2, 0.4, 1, 128, profiles)
    );
    auto *generator = new PX::MomentumGridGenerator(
        new PX::PUniformGridGenerator(1, 0, 2),
        new PX::XiInsertBoundaryLayersGenerator(new PX::XiUniformGridGenerator(10), 0, true, true)
    );
    auto *mg = new PX::PXiMomentumGrid(generator, 0, radial.get());
    FV::Grid grid(radial.get(), mg);
    grid.SetTrappedPassingFaces(true,true);
    grid.Rebuild(0);
    const len_t n = mg->GetNp2();
    const real_t *x = mg->GetP2_f(), *dx = mg->GetDp2(), *V = grid.GetVp(0);
    const real_t T = radial->GetXi0TrappedBoundary(0);
    const len_t p = std::lower_bound(x,x+n,T)-x, m = n-p;
    if (p>=n || x[p]!=T || x[m]!=-T || V[m]!=0 || !(V[m-1]>0 && V[p]>0) ||
        std::abs(V[m-1]-V[p]) > 1e-8*V[p])
        return false;
    for (len_t ir=0; ir<=1; ir++)
        if (!std::binary_search(x,x+n+1,radial->GetXi0TrappedBoundary_fr(ir)))
            return false;

    // Independent midpoint quadrature at epsilon=0.3, p=1.
    real_t B=0, U=0, UB3=0;
    const len_t N = 4096;
    for (len_t k=0; k<N; k++) {
        const real_t t = M_PI*(k+0.5)/N;
        const real_t R = 1+0.3*std::cos(t), b = 1.3/R, u = std::sqrt(b)*std::cos(t/2);
        B += R*b;
        U += R*u;
        UB3 += R*u*b*b*b;
    }
    const real_t K = 2*M_PI*grid.GetVpVol(0)/N;
    for (len_t j : {m,p})
        if (!(std::abs(grid.PitchFluxMoment(0,0,j,FV::Grid::PITCH_XI)/(K*B)-1)<1e-5 &&
              std::abs(grid.PitchFluxMoment(0,0,j,FV::Grid::PITCH_XI2_OVER_B)/(K*U)-1)<1e-4 &&
              std::abs(grid.PitchFluxMoment(0,0,j,FV::Grid::PITCH_XI2_B2)/(K*UB3)-1)<1e-4))
            return false;

    FV::Operator op(&grid);
    op.AddTerm(new GeneralAdvectionTerm(&grid,1));
    op.AddTerm(new GeneralDiffusionTerm(&grid,1));
    auto *bc = new FV::BC::PXiInternalTrapping(&grid,&op);
    op.AddBoundaryCondition(bc);
    op.RebuildTerms(2,1,nullptr);
    auto *ad = op.GetAdvectionDiffusion();
    for (len_t j=0; j<=n; j++)
        ad->F2(0,0,j) = ad->D22(0,0,j) = 0;
    const len_t cell[] = {p,m-1,p-1};
    std::vector<real_t> f(n,0), da(n+1,0), dd(n+1,0);
    f[p] = 1.3; f[m-1] = 0.2; f[p-1] = 0.8;
    da[p] = 0.7; da[m] = 0.3; dd[p] = dd[m] = 0.12;
    const real_t *dA = da.data(), *dD = dd.data();
    for (auto method : {Interp::AD_INTERP_CENTRED,Interp::AD_INTERP_UPWIND,
                        Interp::AD_INTERP_TCDF,Interp::AD_INTERP_OSPRE}) {
        op.GetInterpolationCoeff2()->SetInterpolationMethod(method);
        auto evaluate = [&](real_t h) {
            ad->F2(0,0,p) = 1.2+h*da[p];
            ad->F2(0,0,m) = 0.8+h*da[m];
            ad->D22(0,0,p) = ad->D22(0,0,m) = 0.04+h*dd[p];
            std::vector<real_t> v(n,0);
            op.SetVectorElements(v.data(),f.data());
            return v;
        };
        const real_t h = 1e-5;
        auto left = evaluate(-h), right = evaluate(h), v = evaluate(0);
        std::vector<real_t> dv(n,0);
        bc->AddToVectorElements_c(dv.data(),f.data(),nullptr,nullptr,&dA,nullptr,
            nullptr,nullptr,nullptr,&dD,bc->JACOBIAN_SET_CENTER);
        FV::Matrix mat(n,n,op.GetNumberOfNonZerosPerRow());
        op.SetMatrixElements(&mat,nullptr);
        mat.Assemble();
        const real_t G[] = {0.08/dx[p],0.08/dx[m-1],0.16/dx[p-1]};
        const real_t a[] = {1.2,-0.8,-0.4};
        const bool up = method!=Interp::AD_INTERP_CENTRED;
        const real_t trace = (G[0]*f[p]+G[1]*f[m-1]+G[2]*f[p-1]+
            (up ? 0.8*f[m-1]+0.4*f[p-1] : 0))/(G[0]+G[1]+G[2]+(up ? 1.2 : 0));
        for (len_t s=0; s<3; s++) {
            const len_t j = cell[s];
            const real_t flux = a[s]*(up && s ? f[j] : trace)+G[s]*(trace-f[j]);
            real_t row = 0;
            for (len_t k : cell)
                row += mat.GetElement(j,k)*f[k];
            if (!(std::abs(V[j]*dx[j]*v[j]+flux)<1e-11 &&
                  std::abs(row-v[j])<1e-11 &&
                  std::abs(dv[j]-(right[j]-left[j])/(2*h))<1e-8))
                return false;
        }
    }

    // After the first (upwind) rebuild, still use upwind if
    // the second upstream cell lies across the junction. Reverse the flow
    // on the same grid so both limiting stencils are exercised.
    FV::UnknownQuantityHandler u;
    const len_t id = u.InsertUnknown("f","",&grid);
    std::vector<real_t> drift(n+1,1);
    real_t *A = drift.data();
    for (len_t j=0; j<n; j++)
        f[j] = 2+mg->GetP2(j);
    u.SetInitialValue(id,f.data());
    for (auto method : {Interp::AD_INTERP_TCDF,Interp::AD_INTERP_OSPRE}) {
        Interp interp(&grid,FV::FLUXGRIDTYPE_P2);
        interp.SetUnknownId(id);
        interp.SetInterpolationMethod(method);
        interp.SetCoefficient(&A,nullptr,&u);
        for (int sign : {1,-1}) {
            std::fill(drift.begin(),drift.end(),sign);
            interp.SetCoefficient(&A,nullptr,&u);
            // Both upstream cells are on the same branch at xi0=0.
            // The limiter must retain a nonzero second upstream weight.
            const real_t *mid = interp.GetCoefficient(0,0,(p+m)/2);
            if (!(std::abs(mid[sign>0 ? 0 : 3])>1e-14))
                return false;
            for (len_t face : {p,m}) {
                for (auto mode : {Interp::AD_INTERP_MODE_FULL,Interp::AD_INTERP_MODE_JACOBIAN}) {
                    const real_t *w = interp.GetCoefficient(0,0,sign>0 ? face+1 : face-1,mode);
                    for (len_t k=0; k<4; k++)
                        if (std::abs(w[k]-(k==(sign>0 ? 1u : 2u)))>1e-14)
                            return false;
                }
            }
        }
    }
    return true;
}

/**
 * Run all tests for this module.
 */
bool AdvectionDiffusionTerm::Run(bool) {
    bool success = true;

    if (!this->EquationTerm::CheckConservativity()) {
        this->PrintError("Conservativity test failed");
        success = false;
    } else
        this->PrintOK("The general combined advection-diffusion term conserves density.");

    if (CheckTrappedPassingFaces())
        PrintOK("Exact trapped-passing volumes, moments, fluxes and coefficient derivatives agree.");
    else {
        PrintError("Exact trapped-passing junction test failed.");
        success = false;
    }

    auto *grid = InitializeGridGeneralRPXi(4, 3, 32);
    bool adv = CheckRadialReflection(grid, true);
    bool diff = CheckRadialReflection(grid, false);
    delete grid;
    if (adv && diff)
        PrintOK("Passing rows keep their own radial flux when the next face is trapped.");
    else
        success = false;

    return success;
}

