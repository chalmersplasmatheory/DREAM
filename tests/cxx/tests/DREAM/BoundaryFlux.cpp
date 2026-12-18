/**
 * Tests that the flux across grid boundaries are evaluated
 * consistently.
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <memory>
#include "DREAM/Constants.hpp"
#include "DREAM/Equations/CollisionQuantityHandler.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransmission.hpp"
#include "FVM/Grid/AnalyticBRadialGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiInsertBoundaryLayersGenerator.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransport.hpp"
#include "DREAM/Equations/TransportBC.hpp"
#include "FVM/Equation/BoundaryConditions/PXiInternalTrapping.hpp"
#include "DREAM/Equations/Fluid/DensityFromBoundaryFluxPXI.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalLoss.hpp"
#include "FVM/Grid/Grid.hpp"
#include "FVM/Matrix.hpp"
#include "BoundaryFlux.hpp"
#include "../FVM/GeneralAdvectionTerm.hpp"
#include "../FVM/GeneralDiffusionTerm.hpp"


using namespace DREAMTESTS::_DREAM;
using namespace std;


/**
 * Check that the flux out of a P/XI grid, into a fluid
 * grid, is consistent.
 */
bool BoundaryFlux::CheckPXiToFluid() {
    bool success = true;
    const len_t nr = 30, np = 40, nxi = 10;

    DREAM::FVM::Grid *kineticGrid = this->InitializeGridRCylPXi(nr, np, nxi);
    DREAM::FVM::Grid *fluidGrid   = this->InitializeFluidGrid(nr);

    // Only advection term
    const char advCoeffs[4][10] = {"Fr", "F1", "F2", "Fr,F1,F2"};
    DREAM::FVM::Operator *eqn = new DREAM::FVM::Operator(kineticGrid);
    eqn->AddTerm(new FVM::GeneralAdvectionTerm(kineticGrid));

    for (len_t i = 0; i < 4; i++) {
        eqn->RebuildTerms(i, 0, nullptr);

        success = success && CheckPXiToFluid(eqn, advCoeffs[i], kineticGrid, fluidGrid);
    }

    delete eqn;

    // Only diffusion term
    const char diffCoeffs[6][20] = {"Drr", "D11", "D22", "D12", "D21", "all diff. coeffs."};
    eqn = new DREAM::FVM::Operator(kineticGrid);
    eqn->AddTerm(new FVM::GeneralDiffusionTerm(kineticGrid));

    for (len_t i = 0; i < 6; i++) {
        eqn->RebuildTerms(i, 0, nullptr);

        success = success && CheckPXiToFluid(eqn, diffCoeffs[i], kineticGrid, fluidGrid);
    }

    // XXX For some reason this test fails with suspiciously large errors
    // despite all the other tests passing with (relative) errors less than ~1e-12
    //
    // Combined advection & diffusion
    eqn->AddTerm(new FVM::GeneralAdvectionTerm(kineticGrid));
    // 100 = guaranteed set all coefficients non-zero
    eqn->RebuildTerms(100, 0, nullptr);
    success = success && CheckPXiToFluid(eqn, "all coefficients", kineticGrid, fluidGrid);

    delete eqn;

    return success;
}

/**
 * Check that the flux out of a P/XI grid, into a fluid grid,
 * is consistent. Do this for the specified equation.
 *
 */
bool BoundaryFlux::CheckPXiToFluid(
    const DREAM::FVM::Operator *eqn, const string& coeffnames,
    DREAM::FVM::Grid *kineticGrid, DREAM::FVM::Grid *fluidGrid
) {
    bool success = true;
    const len_t
        M = fluidGrid->GetNCells(),
        N = kineticGrid->GetNCells();

    DREAM::DensityFromBoundaryFluxPXI *dens =
        new DREAM::DensityFromBoundaryFluxPXI(fluidGrid, kineticGrid, eqn);

    DREAM::FVM::BC::PXiExternalLoss *loss =
        new DREAM::FVM::BC::PXiExternalLoss(kineticGrid, eqn, 0);

    // Construct test function
    real_t *f = new real_t[N];
    for (len_t i = 0; i < N; i++)
        f[i] = 1.0 + i;

    ///////////////////////////////////
    // MATRIX TEST
    ///////////////////////////////////
    // XXX here we explicitly assume that all momentum grids are the same
    DREAM::FVM::Matrix *densMat = new DREAM::FVM::Matrix(M, N, dens->GetNumberOfNonZerosPerRow());
    DREAM::FVM::Matrix *lossMat =
        new DREAM::FVM::Matrix(N, N, kineticGrid->GetMomentumGrid(0)->GetNp2());

    dens->Rebuild(0, 0, nullptr);
    loss->Rebuild(0, nullptr);

    // Construct matrices
    dens->SetMatrixElements(densMat, nullptr);
    loss->AddToMatrixElements(lossMat, nullptr);

    densMat->Assemble();
    lossMat->Assemble();

    // Apply operators to test function
    real_t *densI    = densMat->Multiply(N, f);
    real_t *lossGrid = lossMat->Multiply(N, f);

    // Integrate lost particles
    real_t *lossI = kineticGrid->IntegralMomentum(lossGrid);

    // Compare results for 'SetMatrixElements()' and 'AddToMatrixElements()'
    // in 'DensityFromBoundaryFluxPXI' and 'PXiExternalLoss' respectively
    success = success &&
        VerifyVectorsAreOpposite("Matrix calculations", coeffnames, M, N, densI, lossI);

    ///////////////////////////////////
    // VECTOR TEST
    ///////////////////////////////////
    for (len_t i = 0; i < M; i++)
        densI[i] = 0;
    for (len_t i = 0; i < N; i++)
        lossGrid[i] = 0;

    dens->SetVectorElements(densI, f);
    loss->AddToVectorElements(lossGrid, f);

    // Compare result of 'SetVectorElements()' in 'DensityFromBoundaryFluxPXI'
    // to the previously evaluated 'AddToMatrixElements()' in 'PXiExternalLoss'
    success = success &&
        VerifyVectorsAreOpposite("Matrix/vector calculations", coeffnames, M, N, densI, lossI);

    delete [] lossI;

    lossI = kineticGrid->IntegralMomentum(lossGrid);
    success = success && VerifyVectorsAreOpposite("Vector calculations", coeffnames, M, N, densI, lossI);

    delete [] densI;
    delete [] lossGrid;

    delete lossMat;
    delete densMat;
    delete loss;
    delete dens;

    return success;
}

/**
 * Check that the vectors are equal and opposite.
 */
bool BoundaryFlux::VerifyVectorsAreOpposite(
    const string& calcname, const string& coeffnames,
    const len_t NR, const len_t nCells, 
    const real_t *vec1, const real_t *vec2
) {
    const real_t TOLERANCE = nCells*std::numeric_limits<real_t>::epsilon();

    real_t maxDelta = 0;
    for (len_t ir = 0; ir < NR; ir++) {
        real_t Delta;
        if (vec2[ir] == 0)
            Delta = fabs(vec1[ir]);
        else
            // The fluxes are supposed to cancel (i.e. be equal and opposite)
            Delta = fabs(vec1[ir]/vec2[ir] + 1);

        if (Delta > TOLERANCE) {
            this->PrintError(
                "p/xi -> fluid: %s deviate at ir = " LEN_T_PRINTF_FMT " "
                "with %s =/= 0. Delta = %e.",
                calcname.c_str(), ir, coeffnames.c_str(), Delta
            );

            return false;
        }

        if (Delta > maxDelta)
            maxDelta = Delta;
    }
    
    return true;
}

/**
 * Compare against a face-by-face RR balance. On a symmetric pitch grid
 * the positive passing conductance applies to both signs. The two sides
 * of a face can have different mirror constraints.
 */
bool BoundaryFlux::CheckRadialRR(DREAM::FVM::Grid *grid, bool open) {
    const len_t nr = grid->GetNr(), np = grid->GetNp1(0), nxi = grid->GetNp2(0);
    const len_t n = grid->GetNCells(), stride = np*nxi;
    auto *rg = grid->GetRadialGrid();
    real_t t = 0;
    vector<real_t> dB(nr+1, 1e-4);
    dB[0] = 0;
    if (!open)
        dB[nr] = 0;
    auto *perturbation = new DREAM::FVM::Interpolator1D(
        1, nr+1, &t, dB.data(), DREAM::FVM::Interpolator1D::INTERP_LINEAR, false
    );
    DREAM::FVM::Operator op(grid);
    auto *rr = new DREAM::RechesterRosenbluthTransport(
        grid, DREAM::OptionConstants::MOMENTUMGRID_TYPE_PXI, perturbation
    );
    op.AddTerm(rr);
    op.AddBoundaryCondition(new DREAM::FVM::BC::PXiInternalTrapping(grid, &op));
    if (open)
        op.AddBoundaryCondition(new DREAM::TransportDiffusiveBC(grid, rr));
    op.RebuildTerms(0, 0, nullptr);

    // Independent passing data, with equal values in each trapped pair.
    auto row = [=](len_t ir, len_t j, len_t i) {
        if (grid->IsNegativePitchTrappedIgnorableCell(ir,j))
            j = nxi-1-j;
        return ir*stride+j*np+i;
    };
    vector<real_t> x(n), expected(n), residual(n);
    for (len_t ir = 0; ir < nr; ir++)
        for (len_t j = 0; j < nxi; j++)
            for (len_t i = 0; i < np; i++)
                x[ir*stride+j*np+i] = 1.2 + sin(0.7*row(ir,j,i));

    bool foldedInterior = false, foldedWall = false;
    for (len_t face = 1; face <= nr; face++) {
        const real_t dr = rg->GetDr_f(face == nr ? nr-2 : face-1);
        for (len_t j = 0; j < nxi; j++) {
            const len_t jp = max(j, nxi-1-j);
            if (grid->IsTrapped_fr(face,0,jp))
                continue;
            if (grid->IsNegativePitchTrappedIgnorableCell(face-1,j) &&
                rr->GetDiffusionCoeffRR(face)[jp*np] > 0) {
                if (face == nr)
                    foldedWall = true;
                else
                    foldedInterior = true;
            }
            for (len_t i = 0; i < np; i++) {
                const len_t left = row(face-1,j,i);
                const real_t right = face == nr ? 0 : x[row(face,j,i)];
                const real_t D = rr->GetDiffusionCoeffRR(face)[jp*np+i];
                const real_t flux = grid->GetVp_fr(face,i,jp)*D*(x[left]-right)/dr;
                expected[left] += flux;
                if (face < nr)
                    expected[row(face,j,i)] -= flux;
            }
        }
    }

    op.SetVectorElements(residual.data(), x.data());
    for (len_t k = 0; k < n; k++) {
        const len_t ir = k/stride;
        const real_t actual = residual[k]*grid->GetVp(ir)[k%stride]*rg->GetDr(ir);
        if (!isfinite(expected[k]) || !isfinite(actual) || abs(actual-expected[k]) > 1e-10*(1+abs(expected[k]))) {
            PrintError("RR flux imbalance at row %zu (got %g, expected %g).",
                (size_t)k, actual, expected[k]);
            return false;
        }
    }
    if (!foldedInterior || (open && !foldedWall)) {
        PrintError("Missing passing face sample on a mirrored cell.");
        return false;
    }
    return true;
}

/**
 * Isolate a trapped radial face with a passing inner centre. Each sign
 * must see half the folded measure and its own coefficient and value.
 * Check both the interior deposit and the wall sink on the same grid.
 */
bool BoundaryFlux::CheckTrappedRadialFlux(DREAM::FVM::Grid& grid, bool advection) {
    namespace FV = DREAM::FVM;
    const auto *mg = grid.GetMomentumGrid(0);
    const auto *rg = grid.GetRadialGrid();
    const len_t np = mg->GetNp1(), nx = mg->GetNp2(), n = grid.GetNCells();
    FV::Operator op(&grid);
    if (advection) {
        auto *a = new FVM::GeneralAdvectionTerm(&grid,1);
        op.AddTerm(a);
        op.AddBoundaryCondition(new DREAM::TransportAdvectiveBC(&grid,a));
    } else {
        auto *d = new FVM::GeneralDiffusionTerm(&grid,1);
        op.AddTerm(d);
        op.AddBoundaryCondition(new DREAM::TransportDiffusiveBC(&grid,d));
    }
    op.AddBoundaryCondition(new FV::BC::PXiInternalTrapping(&grid,&op));
    op.RebuildTerms(0,0,nullptr);
    auto *ad = op.GetAdvectionDiffusion();

    vector<real_t> x(n), expected(n), residual(n);
    for (len_t face=1; face<=grid.GetNr(); face++) {
        const len_t ir = face-1, j = grid.GetPassingFacePlus(ir);
        const len_t m = grid.GetMirroredPitchIndex(ir,j);
        const bool wall = face==grid.GetNr();
        if (!grid.IsTrapped_fr(face,0,j) || grid.IsTrapped(ir,0,m) ||
            grid.GetVp_fr(face,0,m)!=0 || !(grid.GetVp_fr(face,0,j)>0))
            return false;

        for (len_t k=0; k<nx; k++)
            for (len_t i=0; i<np; i++) {
                const real_t coeff = k==j ? 1 : (k==m ? 1.5 : 0);
                if (advection)
                    ad->Fr(face,i,k) = coeff;
                else
                    ad->Drr(face,i,k) = coeff;
            }

        // Two unequal passing values, zero in the receiving trapped cell.
        // On this uniform two-ring grid the interior drift is centred.
        const real_t rate = advection ? (wall ? 1 : 0.5) : 1/rg->GetDr_f(0);
        for (len_t i=0; i<np; i++) {
            for (len_t k : {j,m}) {
                const len_t idx = ir*nx*np+k*np+i;
                x[idx] = k==j ? 1 : 2;
                const real_t flux = grid.GetVp_fr(face,i,j)*rate*(k==j ? 1 : 3)/2;
                expected[idx] += flux/(grid.GetVp(ir,i,k)*rg->GetDr(ir));
                if (!wall)
                    expected[face*nx*np+j*np+i] -= flux/(grid.GetVp(face,i,j)*rg->GetDr(face));
            }
        }
    }

    op.SetVectorElements(residual.data(),x.data());
    FV::Matrix mat(n,n,op.GetNumberOfNonZerosPerRow());
    op.SetMatrixElements(&mat,nullptr);
    mat.Assemble();
    unique_ptr<real_t[]> y(mat.Multiply(n,x.data()));
    for (len_t k=0; k<n; k++) {
        const real_t tol = 1e-11*(1+abs(expected[k]));
        if (!(abs(residual[k]-expected[k])<tol && abs(y[k]-expected[k])<tol)) {
            PrintError("Trapped radial %s at row %zu: expected %g, vector %g, matrix %g.",
                advection ? "advection" : "diffusion", (size_t)k, expected[k], residual[k], y[k]);
            return false;
        }
    }
    return true;
}

/**
 * Resolve several pitch cells between two consecutive TP targets. Isolate
 * one radial face and check the odd and even parts as well as the plasma derivatives.
 */
bool BoundaryFlux::CheckRRTransmission() {
    namespace FV = DREAM::FVM;
    namespace PX = DREAM::FVM::PXiGrid;
    using Opt = DREAM::OptionConstants;
    const len_t nr = 2, np = 2;
    static const real_t r[] = {0,1}, one[] = {1,1}, zero[] = {0,0};
    auto *profiles = new FV::AnalyticBRadialGridGenerator::shape_profiles{
        2, 2, 2, 2, 2, one, r, zero, r, one, r, zero, r, zero, r
    };
    auto radial = make_unique<FV::RadialGrid>(
        new FV::AnalyticBRadialGridGenerator(nr, 0, 0.4, 1, 128, profiles)
    );
    auto *mg = new PX::PXiMomentumGrid(new PX::MomentumGridGenerator(
        new PX::PUniformGridGenerator(np, 0, 2),
        new PX::XiInsertBoundaryLayersGenerator(new PX::XiUniformGridGenerator(64), 0, true, true)
    ), 0, radial.get());
    FV::Grid grid(radial.get(), mg);
    grid.SetTrappedPassingFaces(true,true);
    grid.Rebuild(0);
    if (!CheckTrappedRadialFlux(grid,true) || !CheckTrappedRadialFlux(grid,false))
        return false;
    PrintOK("Both signs share the trapped radial flux in the interior and at the wall.");
    const len_t n = grid.GetNCells(), nx = mg->GetNp2(), stride = nx*np;

    unique_ptr<FV::Grid> fluid(InitializeFluidGrid(nr));
    FV::UnknownQuantityHandler u;
    const len_t nc = u.InsertUnknown(Opt::UQTY_N_COLD, "", fluid.get());
    const len_t tc = u.InsertUnknown(Opt::UQTY_T_COLD, "", fluid.get());
    const len_t ni = u.InsertUnknown(Opt::UQTY_ION_SPECIES, "", fluid.get(), 2);
    const len_t fh = u.InsertUnknown(Opt::UQTY_F_HOT, "", &grid);
    const real_t density[] = {0,0,1e21,1e21}, temperature[] = {10,10};
    u.SetInitialValue(ni,density);
    u.SetInitialValue(nc,density+nr);
    u.SetInitialValue(tc,temperature);
    vector<string> names{"D"}, empty;
    DREAM::IonHandler ions(radial.get(), &u, new len_t[1]{1}, 1, names, empty, empty);
    ions.Rebuild();
    DREAM::CollisionQuantityHandler cqh(&grid,&u,&ions,Opt::MOMENTUMGRID_TYPE_PXI,
        new DREAM::CollisionQuantity::collqty_settings);
    cqh.Rebuild();

    FV::Operator op(&grid);
    const real_t times[] = {0,1}, dBB[] = {0,0.004,0, 0,0,0};
    auto *db = new FV::Interpolator1D(2,nr+1,times,dBB,FV::Interpolator1D::INTERP_LINEAR,false);
    auto *bc = new DREAM::RechesterRosenbluthTransmission(&grid,cqh.GetNuD(),&u,true);
    real_t qR0 = 1;
    op.AddTerm(new DREAM::RechesterRosenbluthTransport(&grid,Opt::MOMENTUMGRID_TYPE_PXI,db,qR0,bc));
    op.AddBoundaryCondition(bc);
    op.AddBoundaryCondition(new FV::BC::PXiInternalTrapping(&grid,&op));
    op.RebuildTerms(0,0,&u);
    vector<real_t> x(n), v(n);
    for (len_t j=grid.GetPassingFacePlus(0); j<grid.GetPassingFacePlus(1); j++)
        for (len_t i=0; i<np; i++)
            x[j*np+i] = 1;
    op.SetVectorElements(v.data(),x.data());
    len_t open = 0, closed = 0;
    for (len_t j=grid.GetPassingFacePlus(0); j<grid.GetPassingFacePlus(1); j++) {
        // For circles r_*(xi) is known exactly. With f_+ = 1 and f_- = 0
        // the odd flux difference is C/d on either side of the radial face.
        const real_t xi = mg->GetP2(j);
        const real_t d = radial->GetR0()*xi*xi/(2-xi*xi) - radial->GetR(0);
        const bool passes = xi>radial->GetXi0TrappedBoundary_fr(1);
        passes ? open++ : closed++;
        for (len_t i=0; i<np; i++) {
            const len_t p = j*np+i, m = (nx-1-j)*np+i;
            const real_t a = grid.GetVp(0)[p]*v[p], b = grid.GetVp(0)[m]*v[m];
            const real_t c = grid.GetVp(1)[p]*v[stride+p];
            if (!(a>0 && b<0 && (passes ? c<0 : c==0) && abs(a+b+c)<1e-11*a))
                return false;

            const real_t momentum = mg->GetP1(i);
            const real_t vpar = DREAM::Constants::c*momentum*xi/sqrt(1+momentum*momentum);
            const real_t D = M_PI*radial->GetR0()*dBB[1]*dBB[1]*vpar;
            const real_t C = 2*M_PI*momentum*momentum*radial->GetVpVol_f(1)*radial->GetFSA_B_f(1)*D;
            if (!(abs((a-b)*radial->GetDr(0)*d-C)<1e-10*C)) {
                PrintError("Incorrect signed RR flux at xi0=%g, p=%g.",xi,momentum);
                return false;
            }
        }
    }
    if (open<2 || closed<2)
        return false;

    // Perturb the plasma at the passing centre, including the second
    // charge-state block of the ion density. Rebuild the collision data.
    for (len_t id : {nc,tc,ni}) {
        FV::Matrix jac(n,n,2*nr+1);
        op.SetJacobianBlock(fh,id,&jac,x.data());
        jac.Assemble();
        const len_t col = id==ni ? nr : 0;
        const real_t *base = id==ni ? density : (id==nc ? density+nr : temperature);
        auto evaluate = [&](real_t delta) {
            vector<real_t> perturbed(base,base+nr+col);
            perturbed[col] += delta;
            u.Store(id,perturbed.data(),0,false);
            ions.Rebuild();
            cqh.Rebuild();
            op.RebuildTerms(0,0,&u);
            vector<real_t> y(n);
            op.SetVectorElements(y.data(),x.data());
            return y;
        };
        const real_t h = 1e-5*base[col];
        auto lo = evaluate(-h), hi = evaluate(h);
        evaluate(0);
        real_t err = 0, norm = 0;
        for (len_t k=0; k<n; k++) {
            const real_t df = 2*h*jac.GetElement(k,col);
            err = max(err,abs(hi[k]-lo[k]-df));
            norm = max(norm,abs(df));
        }
        if (!(norm>0 && err<1e-6*norm)) {
            PrintError("RR transmission derivative %zu: error %g, scale %g.",(size_t)id,err,norm);
            return false;
        }
    }
    op.RebuildTerms(1,0,&u);
    fill(v.begin(),v.end(),0);
    op.SetVectorElements(v.data(),x.data());
    return all_of(v.begin(),v.end(),[](real_t z){return z==0;});
}

/**
 * Run this test.
 */
bool BoundaryFlux::Run(bool) {
    bool success = true;

    if (!CheckPXiToFluid()) {
        this->PrintError("p/xi -> fluid: Flux is not evaluated consistently");
        success = false;
    } else
        this->PrintOK("p/xi -> fluid: Flux is evaluated consistently");

    if (CheckRRTransmission())
        PrintOK("RR termination conserves particles and gives the expected odd flux and plasma derivatives.");
    else {
        PrintError("RR transmission test failed.");
        success = false;
    }

    auto *grid = InitializeGridGeneralRPXi(8, 3, 16);
    bool closed = CheckRadialRR(grid, false);
    bool open = CheckRadialRR(grid, true);
    delete grid;
    if (closed && open)
        PrintOK("Both passing signs contribute to the RR balance, including at the wall.");
    else
        success = false;

    return success;
}

