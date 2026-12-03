#ifndef _DREAM_FVM_P_XI_GRID_XI_BOUNDARY_LAYERS_HPP
#define _DREAM_FVM_P_XI_GRID_XI_BOUNDARY_LAYERS_HPP

#include <vector>
#include "FVM/config.h"

namespace DREAM::FVM::PXiGrid {
    /**
     * Insertion of narrow cells around the trapped-passing boundaries into
     * a given pitch grid (see XiBoundaryLayers.cpp). All distances below
     * are in units of the boundary layer width w.
     */
    class XiBoundaryLayers {
    public:
        // Boundaries closer than this are put in the same cell
        static constexpr real_t MERGE_DISTANCE = 0.5;
        // Largest distance between the outermost boundaries in one cell
        static constexpr real_t MAX_CLUSTER_SPAN = 0.5;
        // Gaps narrower than this between two boundary layer cells, or
        // between a boundary layer cell and xi0 = +/-1, are closed by
        // widening the boundary layer cells
        static constexpr real_t CLOSE_GAP = 0.5;

        // The face of the given grid nearest to a boundary layer cell, at the
        // distance d, is kept if d >= KEEP_RATIO*D, where D is the width of
        // the cell on its other side. (A ratio, not in units of w.)
        static constexpr real_t KEEP_RATIO = 1.0;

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
