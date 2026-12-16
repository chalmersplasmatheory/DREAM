#ifndef _DREAM_FVM_P_XI_GRID_XI_INSERT_BOUNDARY_LAYERS_GENERATOR_HPP
#define _DREAM_FVM_P_XI_GRID_XI_INSERT_BOUNDARY_LAYERS_GENERATOR_HPP

#include "FVM/Grid/MomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/Grid/PXiGrid/XiGridGenerator.hpp"

namespace DREAM::FVM::PXiGrid {
    /**
     * Pitch grid generator that builds a grid with another generator and
     * inserts cells around the trapped-passing boundaries into it (see
     * XiBoundaryLayers).
     */
    class XiInsertBoundaryLayersGenerator : public XiGridGenerator {
    private:
        XiGridGenerator *generator;
        real_t boundaryLayerWidth;
        len_t nxi;
        bool exact, radial;

    public:
        XiInsertBoundaryLayersGenerator(XiGridGenerator*, const real_t boundaryLayerWidth,
            bool exact=false, bool radial=false);
        virtual ~XiInsertBoundaryLayersGenerator();

        // The number of cells is known only after the grid has been built
        virtual len_t GetNxi() const override { return this->nxi; }

        virtual bool NeedsRebuild(const real_t t, const bool rGridRebuilt) override
        { return this->generator->NeedsRebuild(t, rGridRebuilt); }
        virtual bool Rebuild(const real_t, const len_t, MomentumGrid*, const RadialGrid*) override;
    };
}

#endif/*_DREAM_FVM_P_XI_GRID_XI_INSERT_BOUNDARY_LAYERS_GENERATOR_HPP*/
