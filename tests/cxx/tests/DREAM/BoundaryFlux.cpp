/**
 * Tests that the flux across grid boundaries are evaluated
 * consistently.
 */

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include "DREAM/Equations/TransportBC.hpp"
#include "FVM/Grid/AnalyticBRadialGridGenerator.hpp"
#include "FVM/Grid/EmptyMomentumGrid.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransport.hpp"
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
 * A profile f = a-r has unit outward diffusive flux for D = 1.
 * Check the prescribed slope at the edge independently of the width
 * of the penultimate cell, including the case of just one cell.
 */
static bool CheckRadialBoundary(const vector<real_t>& faces) {
    namespace FV = DREAM::FVM;
    const len_t nr = faces.size()-1, ir = nr-1;
    static const real_t r[] = {0,1}, one[] = {1,1}, zero[] = {0,0};
    auto *profiles = new FV::AnalyticBRadialGridGenerator::shape_profiles{
        2, 2, 2, 2, 2, one, r, zero, r, one, r, zero, r, zero, r
    };
    FV::RadialGrid rg(new FV::AnalyticBRadialGridGenerator(faces.data(),nr,1,32,profiles));
    FV::Grid grid(&rg, new FV::EmptyMomentumGrid(&rg));
    grid.Rebuild(0);
    vector<real_t> x(nr), y(nr);
    for (len_t i = 0; i < nr; i++)
        x[i] = faces.back() - rg.GetR(i);

    DREAMTESTS::FVM::GeneralDiffusionTerm diff(&grid);
    diff.Drr(nr,0,0) = 1;
    DREAM::TransportDiffusiveBC bc(&grid,&diff);
    bc.AddToVectorElements(y.data(),x.data());
    FV::Matrix jac(nr,nr,1);
    bc.AddToJacobianBlock(0,0,&jac,x.data());
    jac.Assemble();
    const real_t area = grid.GetVp_fr(nr,0,0);
    const real_t volume = grid.GetVp(ir)[0]*rg.GetDr(ir);
    if (!(abs(y[ir]*volume/area-1)<1e-12 &&
          abs(jac.GetElement(ir,ir)*x[ir]*volume/area-1)<1e-12))
        return false;

    // Advection still uses the interior upwind value on outflow.
    DREAMTESTS::FVM::GeneralAdvectionTerm adv(&grid);
    DREAM::TransportAdvectiveBC outflow(&grid,&adv);
    for (real_t speed : {-2.0,2.0}) {
        adv.Fr(nr,0,0) = speed;
        y[ir] = 0;
        outflow.AddToVectorElements(y.data(),x.data());
        if (!(abs(y[ir]*volume/area-max(speed,real_t(0))*x[ir])<1e-12))
            return false;
    }

    if (nr > 1) {
        // A constant profile should give no diffusive loss with DF_CONST.
        DREAM::TransportDiffusiveBC extrapolate(
            &grid, &diff, DREAM::TransportDiffusiveBC::TRANSPORT_BC_DF_CONST
        );
        fill(x.begin(),x.end(),1);
        y[ir] = 0;
        extrapolate.AddToVectorElements(y.data(),x.data());
        if (!(abs(y[ir]*volume/area)<1e-12))
            return false;
    }
    return true;
}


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
        // The F0 boundary value lies on the outer face.
        const real_t dr = face == nr
            ? rg->GetR_f(nr) - rg->GetR(nr-1)
            : rg->GetDr_f(face-1);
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
 * Run this test.
 */
bool BoundaryFlux::Run(bool) {
    bool success = true;

    if (CheckRadialBoundary({0,0.6}) && CheckRadialBoundary({0,0.2,0.4,0.6})
            && CheckRadialBoundary({0,0.1,0.5,0.6}))
        PrintOK("Radial transport uses the prescribed boundary at the plasma edge.");
    else {
        PrintError("Incorrect flux through the outer radial face.");
        success = false;
    }

    if (!CheckPXiToFluid()) {
        this->PrintError("p/xi -> fluid: Flux is not evaluated consistently");
        success = false;
    } else
        this->PrintOK("p/xi -> fluid: Flux is evaluated consistently");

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

