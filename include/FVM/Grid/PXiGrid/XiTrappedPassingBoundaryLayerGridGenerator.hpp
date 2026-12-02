#ifndef _DREAM_FVM_P_XI_GRID_XI_TRAPPED_PASSING_BOUNDARY_LAYER_GRID_GENERATOR_HPP
#define _DREAM_FVM_P_XI_GRID_XI_TRAPPED_PASSING_BOUNDARY_LAYER_GRID_GENERATOR_HPP

#include <limits>
#include <vector>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/MomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/Grid/PXiGrid/XiGridGenerator.hpp"

namespace DREAM::FVM::PXiGrid {
    class XiTrappedPassingBoundaryLayerGridGenerator : public XiGridGenerator {
    private:
        real_t dxiMax;
        len_t nxiPass, nxiTrap;
        real_t boundaryLayerWidth;
        // Refinement of the passing region towards xi = 1
        real_t dxiPassMin, passGrowth;
        bool refineNegative;

        len_t nxi = 0;

        bool initialized = false;
    public:
        XiTrappedPassingBoundaryLayerGridGenerator(
            const real_t dxiMax=2, const len_t nxiPass=1, const len_t nxiTrap=1,
            const real_t boundaryLayerWidth=1e-3, const real_t dxiPassMin=0,
            const real_t passGrowth=1.2, const bool refineNegative=false
        );

        // Smallest allowed dxiPassMin (> 0), to avoid faces that coincide
        // in floating-point arithmetic
        static constexpr real_t DXI_PASS_MIN_LOWER = 1e-10;
        // Largest allowed number of refined cells in the passing region
        static constexpr len_t MAX_REFINED_CELLS = 1000;

        static std::vector<real_t> PassingRegionFaces(
            const real_t xiT, const len_t nxiPass, const real_t dxiPassMin,
            const real_t passGrowth,
            const real_t dxiMax=std::numeric_limits<real_t>::infinity(),
            len_t *nRefined=nullptr
        );

        virtual len_t GetNxi() const override { return this->nxi; }

        virtual bool NeedsRebuild(const real_t, const bool) override { return (!initialized); }
        virtual bool Rebuild(const real_t, const len_t, MomentumGrid*, const RadialGrid*) override;
    };
}

#endif/*_DREAM_FVM_P_XI_GRID_XI_TRAPPED_PASSING_BOUNDARY_LAYER_GRID_GENERATOR_HPP*/
