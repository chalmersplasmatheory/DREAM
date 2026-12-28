/**
 * Implementation of tests for the combined advection & diffusion term.
 */

#include <cmath>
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
 * Run all tests for this module.
 */
bool AdvectionDiffusionTerm::Run(bool) {
    bool success = true;

    if (!this->EquationTerm::CheckConservativity()) {
        this->PrintError("Conservativity test failed");
        success = false;
    } else
        this->PrintOK("The general combined advection-diffusion term conserves density.");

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

