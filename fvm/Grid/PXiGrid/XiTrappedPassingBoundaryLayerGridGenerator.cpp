/**
 * This grid automatically sets up a xi grid based on the location
 * of the trapped-passing boundaries at each radius.
 */

#include <algorithm>
#include <cmath>
#include <vector>
#include "FVM/Grid/PXiGrid/XiTrappedPassingBoundaryLayerGridGenerator.hpp"


using namespace DREAM::FVM::PXiGrid;
using namespace std;

/**
 * Constructor.
 *
 * dxiMax:             Maximum allowed grid spacing dxi: if this spacing is
 *                     exceeded after placing points on the trapped-passing
 *                     boundary, will fill in the gap by adding one or more grid
 *                     points (uniformly) in the gaps.
 * nxiPass:            Number of grid cells in pitch to be contained between the
 *                     largest xi0Trapped and xi0=+/-1.
 * nxiTrap:            Number of grid cells in pitch to be contained between the
 *                     (in absolute value) minimum xi0Trapped and xi0.
 * boundaryLayerWidth: Width in pitch of the grid cell containing each
 *                     trapped-passing boundary, typically << 1.
 * dxiPassMin:         If > 0, refine the passing region towards xi0 = 1
 *                     (see PassingRegionFaces()). If 0, the passing region
 *                     is uniform with nxiPass cells.
 * passGrowth:         Size ratio of neighbouring cells in the refined part
 *                     of the passing region (> 1).
 * refineNegative:     If true, also refine the passing region towards
 *                     xi0 = -1 in the same way. Otherwise, the region
 *                     [-1, -max(xi0Trapped)) has nxiPass uniform cells.
 */
XiTrappedPassingBoundaryLayerGridGenerator::XiTrappedPassingBoundaryLayerGridGenerator(
    const real_t dxiMax, const len_t nxiPass, const len_t nxiTrap,
    const real_t boundaryLayerWidth, const real_t dxiPassMin,
    const real_t passGrowth, const bool refineNegative
) : dxiMax(dxiMax), nxiPass(nxiPass), nxiTrap(nxiTrap),
    boundaryLayerWidth(boundaryLayerWidth), dxiPassMin(dxiPassMin),
    passGrowth(passGrowth), refineNegative(refineNegative) {

    if (dxiPassMin < 0 || (dxiPassMin > 0 && dxiPassMin < DXI_PASS_MIN_LOWER))
        throw FVMException(
            "XiTrappedPassingBoundaryLayerGridGenerator: 'dxiPassMin' must be 0 "
            "(no refinement) or >= %e. Given: %e.", DXI_PASS_MIN_LOWER, dxiPassMin
        );
    if (dxiPassMin > 0 && passGrowth <= 1)
        throw FVMException(
            "XiTrappedPassingBoundaryLayerGridGenerator: 'passGrowth' must be > 1."
        );
}

/**
 * Generate the cell faces of the passing region (xiT, 1], in decreasing
 * order starting with xi0 = 1. The face at xiT itself is not included (in
 * the full grid, the region is closed by the boundary layer around xiT).
 *
 * Without refinement (dxiPassMin = 0), the region consists of nxiPass
 * uniform cells of width du = (1-xiT)/nxiPass (cells wider than dxiMax are
 * split later, in Rebuild(), like all other cells of the grid).
 *
 * With refinement, the largest allowed cell width is
 * du = min((1-xiT)/nxiPass, dxiMax), so that no passing cell is split
 * afterwards (which would make the cell widths jump). The cell at xi0 = 1
 * has width dxiPassMin and the following cells grow by the factor
 * passGrowth. The remainder of the region, [xiT, x], is split into
 * ceil((x-xiT)/du) uniform cells (of width <= du). A refined cell is only
 * added if it is narrower than du and the uniform cells that would remain
 * are at least as wide as it, so that the cell widths never decrease away
 * from xi0 = 1. At the transition, the width can increase by up to a
 * factor ~2*passGrowth.
 *
 * xiT:        Largest trapped-passing boundary (lower end of the region).
 * nxiPass:    Number of uniform cells without refinement.
 * dxiPassMin: Width of the cell at xi0 = 1 (0: no refinement).
 * passGrowth: Size ratio of neighbouring refined cells (> 1).
 * dxiMax:     Largest allowed cell width. With refinement, no passing cell
 *             is made wider than this. Without refinement, it is not used
 *             here, and cells wider than dxiMax are split in Rebuild().
 * nRefined:   If not nullptr, set to the number of refined cells.
 */
vector<real_t> XiTrappedPassingBoundaryLayerGridGenerator::PassingRegionFaces(
    const real_t xiT, const len_t nxiPass, const real_t dxiPassMin,
    const real_t passGrowth, const real_t dxiMax, len_t *nRefined
) {
    // Largest allowed cell width. With refinement, it is slightly smaller
    // than dxiMax, so that round-off never makes Rebuild() split a cell.
    real_t du = (1-xiT) / nxiPass;
    if (dxiPassMin > 0)
        du = std::min(du, dxiMax*(1-1e-9));

    // Number of uniform cells (of width <= du) needed for the width R
    // (the small offset prevents round-off from adding a cell when R/du is
    // an integer, as it is without refinement)
    auto nUniform = [du](const real_t R) {
        return std::max<len_t>(1, (len_t)std::ceil(R/du - 1e-10));
    };

    vector<real_t> faces;
    real_t x = 1;
    len_t nref = 0;

    // Refined part
    if (dxiPassMin > 0) {
        for (real_t w = dxiPassMin; w < du; w *= passGrowth) {
            const real_t R = x - w - xiT;   // Width remaining after this cell
            if (R <= 0 || R/nUniform(R) < w)
                break;

            faces.push_back(x);
            x -= w;

            if (++nref > MAX_REFINED_CELLS)
                throw FVMException(
                    "XiTrappedPassingBoundaryLayerGridGenerator: More than %lu"
                    " refined pitch cells in the passing region (dxiPassMin = %e, "
                    "passGrowth = %f). Increase 'dxiPassMin' or 'passGrowth'.",
                    (unsigned long)MAX_REFINED_CELLS, dxiPassMin, passGrowth
                );
        }

        if (nref == 0)
            throw FVMException(
                "XiTrappedPassingBoundaryLayerGridGenerator: The passing region could not "
                "be refined, since 'dxiPassMin' (%e) is too large compared with the width of "
                "the largest passing cells, min((1-max(xi0Trapped))/nxiPass, dxiMax) = %e. "
                "Decrease 'dxiPassMin' (or increase 'NxiInvGammaMax'), or increase 'NxiPass' "
                "or 'dxiMax'.",
                dxiPassMin, du
            );
    }

    // Uniform part: [xiT, x] (without refinement, x = 1 and this gives
    // the faces 1 - i*du, i = 0, ..., nxiPass-1)
    const real_t rem = x - xiT;
    const len_t n = nUniform(rem);
    for (len_t i = 0; i < n; i++)
        faces.push_back(x - i*rem / n);

    if (nRefined != nullptr)
        *nRefined = nref;

    return faces;
}

/**
 * Re-build the given momentum grid using this grid generator.
 *
 * mg: Momentum grid to re-build.
 * rg: Radial grid on which this momentum grid lives.
 */
bool XiTrappedPassingBoundaryLayerGridGenerator::Rebuild(
    const real_t, const len_t, MomentumGrid *mg, const RadialGrid *rg
) {
    const len_t nr = rg->GetNr();
    const real_t *xi0Trapped = rg->GetXi0TrappedBoundary();
    vector<real_t> xi_f;

    // Locate max and min boundaries...
    real_t xi0Trapped_max=0, xi0Trapped_min=1;
    for (len_t ir = 0; ir < nr; ir++) {
        if (xi0Trapped[ir] > xi0Trapped_max)
            xi0Trapped_max = xi0Trapped[ir];
        if (xi0Trapped[ir] < xi0Trapped_min)
            xi0Trapped_min = xi0Trapped[ir];
    }

    // Insert passing region points [1, +xi0Trapped) and (-xi0Trapped, -1]...
    const vector<real_t> passing = PassingRegionFaces(
        xi0Trapped_max, nxiPass, this->dxiPassMin, this->passGrowth, this->dxiMax
    );
    for (const real_t x : passing)
        xi_f.push_back(+x);

    // The counter-passing region is the mirror image of the co-passing
    // region, unless only xi0 = 1 is refined
    const bool mirror = (this->dxiPassMin <= 0 || this->refineNegative);
    const vector<real_t> counterPassing = mirror ? passing :
        PassingRegionFaces(xi0Trapped_max, nxiPass, 0, this->passGrowth, this->dxiMax);
    for (const real_t x : counterPassing)
        xi_f.push_back(-x);

    // Insert lowest part of trapped region (if any)
    if (nxiTrap > 1 && xi0Trapped_min > 0) {
        for (len_t i = 1; i < nxiTrap; i++) {
            real_t x = i * xi0Trapped_min / nxiTrap;
            xi_f.push_back(x);
            xi_f.push_back(-x);
        }
    }

    // Add xi=0
    xi_f.push_back(0.0);

    // Add cells around each trapped-passing boundary...
    for (len_t ir = 0; ir < nr; ir++) {
        if (xi0Trapped[ir] > 0) {
            real_t xiAdd1 = xi0Trapped[ir] + 0.5*this->boundaryLayerWidth;
            real_t xiAdd2 = xi0Trapped[ir] - 0.5*this->boundaryLayerWidth;

            xi_f.push_back(-xiAdd1);
            xi_f.push_back(xiAdd1);
            xi_f.push_back(-xiAdd2);
            xi_f.push_back(xiAdd2);
        }
    }

    std::sort(xi_f.begin(), xi_f.end());

    // Add additional points if the resulting spacing
    // exceeds the desired dxiMax...
    for (vector<real_t>::iterator it = xi_f.begin()+1; it != xi_f.end(); it++) {
        real_t dxi = *it - *(it-1);
        int_t N = (int_t)std::ceil(dxi / this->dxiMax);

        if (N > 1) {
            real_t x1 = *(it-1), x2 = *it;
            it -= 1;
            for (int_t i = 1; i < N+1; i++)
                it = xi_f.insert(it+1, x1 + i*(x2-x1)/(N+1));

            it++;
        }
    }

    // Set arrays...
    this->nxi = xi_f.size()-1;
    real_t
        *_xi   = new real_t[this->nxi],
        *_xi_f = new real_t[this->nxi+1],
        *dxi   = new real_t[this->nxi],
        *dxi_f = nullptr;

    for (len_t i = 0; i < this->nxi+1; i++)
        _xi_f[i] = xi_f[i];
    for (len_t i = 0; i < this->nxi; i++)
        dxi[i] = _xi_f[i+1] - _xi_f[i];
    for (len_t i = 0; i < this->nxi; i++)
        _xi[i] = 0.5*(_xi_f[i+1]+_xi_f[i]);

    if (this->nxi > 1) {
        dxi_f = new real_t[this->nxi-1];
        for (len_t i = 0; i < this->nxi-1; i++)
            dxi_f[i] = _xi[i+1] - _xi[i];
    }

    mg->InitializeP2("xi", this->nxi, _xi, _xi_f, dxi, dxi_f);

    initialized = true;
    return true;
}

