/**
 * Pitch grid generator that builds a grid with another generator and
 * inserts cells around the trapped-passing boundaries into it (see
 * XiBoundaryLayers).
 */

#include <cmath>
#include <vector>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/PXiGrid/XiBoundaryLayers.hpp"
#include "FVM/Grid/PXiGrid/XiInsertBoundaryLayersGenerator.hpp"


using namespace DREAM::FVM;
using namespace DREAM::FVM::PXiGrid;


/**
 * Constructor.
 *
 * generator:          Generator of the grid into which the boundary layers
 *                     are inserted (deleted with this object).
 * boundaryLayerWidth: Nominal width of the boundary layer cells.
 * exact:              Insert faces instead of layers (width ignored).
 * radial:             Also align with the radial flux grid in exact mode.
 */
XiInsertBoundaryLayersGenerator::XiInsertBoundaryLayersGenerator(
    XiGridGenerator *generator, const real_t boundaryLayerWidth, bool exact, bool radial
) : generator(generator), boundaryLayerWidth(boundaryLayerWidth),
    nxi(generator->GetNxi()), exact(exact), radial(radial) {}

/**
 * Destructor.
 */
XiInsertBoundaryLayersGenerator::~XiInsertBoundaryLayersGenerator() {
    delete this->generator;
}

/**
 * Build the grid with the given generator, and insert the boundary layers
 * at the trapped-passing boundaries of the radial grid 'rg'.
 */
bool XiInsertBoundaryLayersGenerator::Rebuild(
    const real_t t, const len_t ri, MomentumGrid *mg, const RadialGrid *rg
) {
    this->generator->Rebuild(t, ri, mg, rg);

    // The generators may give the end faces with round-off errors (e.g.
    // 1 - 2e-16 for the bi-uniform grid)
    const real_t *f = mg->GetP2_f();
    std::vector<real_t> given(f, f + mg->GetNp2()+1);
    if (std::abs(given.front()+1) > 1e-10 || std::abs(given.back()-1) > 1e-10)
        throw FVMException("XiInsertBoundaryLayersGenerator: The pitch grid must span [-1, 1].");
    given.front() = -1;
    given.back() = 1;

    const std::vector<real_t> faces = exact ?
        XiBoundaryLayers::InsertFaces(given, rg->GetXi0TrappedBoundary(), rg->GetNr(),
            radial ? rg->GetXi0TrappedBoundary_fr() : nullptr) :
        XiBoundaryLayers::Insert(given, rg->GetXi0TrappedBoundary(), rg->GetNr(), boundaryLayerWidth);
    this->nxi = faces.size()-1;

    real_t
        *xi    = new real_t[this->nxi],
        *xi_f  = new real_t[this->nxi+1],
        *dxi   = new real_t[this->nxi],
        *dxi_f = nullptr;

    for (len_t i = 0; i < this->nxi+1; i++)
        xi_f[i] = faces[i];
    for (len_t i = 0; i < this->nxi; i++) {
        dxi[i] = xi_f[i+1]-xi_f[i];
        xi[i]  = 0.5 * (xi_f[i+1] + xi_f[i]);
    }
    if (this->nxi > 1) {
        dxi_f = new real_t[this->nxi-1];
        for (len_t i = 0; i < this->nxi-1; i++)
            dxi_f[i] = xi[i+1] - xi[i];
    }

    mg->InitializeP2("xi", this->nxi, xi, xi_f, dxi, dxi_f);

    return true;
}
