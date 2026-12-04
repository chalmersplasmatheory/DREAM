#ifndef _DREAM_FVM_P_XI_GRID_XI_BOUNDARY_LAYERS_HPP
#define _DREAM_FVM_P_XI_GRID_XI_BOUNDARY_LAYERS_HPP

#include <vector>
#include "FVM/config.h"

namespace DREAM::FVM::PXiGrid {
    /**
     * Insertion of narrow cells around the trapped-passing boundaries into
     * a given pitch grid (see XiBoundaryLayers.cpp).
     */
    class XiBoundaryLayers {
    public:
        // In units of the boundary layer width w: boundaries closer than
        // this share a cell, and boundary layer cells closer than this to
        // each other or to xi0 = +/-1 are joined to them
        static constexpr real_t MIN_GAP = 0.5;

        static bool HasBoundaryLayers(
            const real_t *xi_f, const len_t nxi, const real_t *xi0Trapped,
            const len_t nr
        );

        static bool IsSymmetricInTrappedRegion(
            const real_t *xi_f, const len_t nxi, const real_t *xi0Trapped,
            const len_t nr, const real_t tol=1e-12
        );

        static std::vector<real_t> Insert(
            const std::vector<real_t>& xi_f, const real_t *xi0Trapped,
            const len_t nr, const real_t width
        );
    };
}

#endif/*_DREAM_FVM_P_XI_GRID_XI_BOUNDARY_LAYERS_HPP*/
