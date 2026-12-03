/**
 * Implementation of a custom pitch (xi) grid generator, which can insert
 * cells around the trapped-passing boundaries (see XiBoundaryLayers).
 */

#include "FVM/Grid/MomentumGrid.hpp"
#include "FVM/Grid/MomentumGridGenerator.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/Grid/PXiGrid/XiBoundaryLayers.hpp"
#include "FVM/Grid/PXiGrid/XiCustomGridGenerator.hpp"


using namespace DREAM::FVM::PXiGrid;

/**
 * Constructor.
 *
 *              xi_f_in: grid points on the pitch flux grid
 *                  nxi: Number of points on (cell) grid.
 * insertBoundaryLayers: If true, insert a narrow cell around each
 *                       trapped-passing boundary (see XiBoundaryLayers).
 *                       The number of cells is then known only after
 *                       the grid has been built.
 *   boundaryLayerWidth: Nominal width of the boundary layer cells.
 */
XiCustomGridGenerator::XiCustomGridGenerator(
    const real_t *xi_f_in, const len_t nxi,
    const bool insertBoundaryLayers, const real_t boundaryLayerWidth
) : xif_provided(xi_f_in, xi_f_in+nxi+1), nxi(nxi),
    insertBoundaryLayers(insertBoundaryLayers),
    boundaryLayerWidth(boundaryLayerWidth) {}


/***********************************
 * PUBLIC METHODS                  *
 ***********************************/
/**
 * Re-build the given momentum grid using this
 * grid generator.
 *
 * mg: Momentum grid to re-build.
 * rg: Radial grid on which this momentum grid lives (only used for
 *     inserting the trapped-passing boundary layers).
 *
 * (All other parameters are unused).
 */
bool XiCustomGridGenerator::Rebuild(const real_t, const len_t, MomentumGrid *mg, const RadialGrid *rg) {
    std::vector<real_t> faces = this->xif_provided;
    if (this->insertBoundaryLayers)
        faces = XiBoundaryLayers::Insert(
            faces, rg->GetXi0TrappedBoundary(), rg->GetNr(), this->boundaryLayerWidth
        );
    this->nxi = faces.size()-1;

    real_t
        *xi    = new real_t[this->nxi],
        *xi_f  = new real_t[this->nxi+1],
        *dxi   = new real_t[this->nxi],
        *dxi_f = nullptr;

    // Build flux grid
    for (len_t i = 0; i < this->nxi+1; i++)
        xi_f[i] = faces[i];

    for (len_t i = 0; i < this->nxi; i++)
        dxi[i] = xi_f[i+1]-xi_f[i];

    // Build cell grid
    for (len_t i = 0; i < this->nxi; i++)
        xi[i] = 0.5 * (xi_f[i+1] + xi_f[i]);

    if (this->nxi > 1) {
        dxi_f = new real_t[this->nxi-1];
        for (len_t i = 0; i < this->nxi-1; i++)
            dxi_f[i] = xi[i+1] - xi[i];
    }

    mg->InitializeP2("xi", this->nxi, xi, xi_f, dxi, dxi_f);

    initialized = true;
    return true;
}

