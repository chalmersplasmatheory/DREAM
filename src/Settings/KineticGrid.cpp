/**
 * Routines for constructing kinetic (i.e. hot-tail and runaway)
 * grids.
 */

#include <algorithm>
#include <string>
#include "DREAM/IO.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PBiUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PCustomGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiBoundaryLayers.hpp"
#include "FVM/Grid/PXiGrid/XiInsertBoundaryLayersGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiCustomGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiBiUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiBiUniformThetaGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiUniformThetaGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiTrappedPassingBoundaryLayerGridGenerator.hpp"


using namespace DREAM;
using namespace std;

// Module names (to cause compile-time errors if
// misspelled, instead of run-time errors)
#define HOTTAILGRID "hottailgrid"
#define RUNAWAYGRID "runawaygrid"


/**
 * Define options common to all kinetic grids. This method
 * is called by 'DefineOptions_HotTailGrid()' and
 * 'DefineOptions_RunawayGrid()'.
 *
 * mod: Name of the module owning the setting.
 * s:   Settings object to define settings in.
 */
void SimulationGenerator::DefineOptions_KineticGrid(const string& mod, Settings *s) {
    s->DefineSetting(mod + "/enabled", "Indicates whether this momentum grid is used in the simulation", (bool)false, true);
    s->DefineSetting(mod + "/type", "Momentum grid type", (int_t)OptionConstants::MOMENTUMGRID_TYPE_PXI);

    // p/xi grid
    s->DefineSetting(mod + "/np", "Number of distribution grid points in p", (int_t)1);
    s->DefineSetting(mod + "/nxi", "Number of distribution grid points in xi", (int_t)1);
	s->DefineSetting(mod + "/pmin", "Minimum momentum on the (flux) grid", (real_t)0.0);
    s->DefineSetting(mod + "/pmax", "Maximum momentum on the (flux) grid", (real_t)0.0);
    s->DefineSetting(mod + "/pgrid", "Type of momentum grid to generate", (int_t)OptionConstants::PXIGRID_PTYPE_UNIFORM);
    s->DefineSetting(mod + "/xigrid", "Type of pitch grid to generate", (int_t)OptionConstants::PXIGRID_XITYPE_UNIFORM);

    // nonuniform p grid
    s->DefineSetting(mod + "/npsep", "Number of distribution grid points for pmin<p<psep", (int_t)0);
    s->DefineSetting(mod + "/npsep_frac", "Fraction of distribution grid points for pmin<p<psep", (real_t)0.0);
    s->DefineSetting(mod + "/psep", "Separating momentum on the biuniform (flux) grid", (real_t)0.0);
    
    // nonuniform xi grid
    s->DefineSetting(mod + "/nxisep", "Number of distribution grid points for xisep<xi<1", (int_t)0);
    s->DefineSetting(mod + "/nxisep_frac", "Fraction of distribution grid points for xisep<xi<1", (real_t)0.0);
    s->DefineSetting(mod + "/xisep", "Separating pitch on the biuniform (flux) grid", (real_t)-1.0);

    // custom grids
    s->DefineSetting(mod + "/p_f",  "Grid points of the momentum flux grid", 0, (real_t*) nullptr);
    s->DefineSetting(mod + "/xi_f", "Grid points of the pitch flux grid", 0, (real_t*) nullptr);
    s->DefineSetting(mod + "/tpfaces", "Align pitch faces with trapped-passing boundaries (0 off, 1 centres, 2 centres and radial faces)", (int_t)0);
    s->DefineSetting(mod + "/insertboundarylayers", "Insert a cell of width 'boundarylayerwidth' around each trapped-passing boundary into the pitch grid", (bool)false);
   
   // trapped grid
   s->DefineSetting(mod + "/dximax", "Maximum allowed grid spacing (trapped/passing grid)", (real_t)2);
   s->DefineSetting(mod + "/nxipass", "Number of grid points between xi0Trapped_max and +1", (int_t)1);
   s->DefineSetting(mod + "/nxitrap", "Number of grid points between 0 and xi0Trapped_min", (int_t)1);
   s->DefineSetting(mod + "/boundarylayerwidth", "Width of the grid cell containing each trapped-passing boundary (typically << 1)", (real_t)1e-3);
}

/**
 * Define options applicable to the hot-tail grid.
 *
 * s:   Settings object to define settings in.
 */
void SimulationGenerator::DefineOptions_HotTailGrid(Settings *s) {
    DefineOptions_KineticGrid(HOTTAILGRID, s);
}

/**
 * Define options applicable to the runaway grid.
 *
 * s:   Settings object to define settings in.
 */
void SimulationGenerator::DefineOptions_RunawayGrid(Settings *s) {
    DefineOptions_KineticGrid(RUNAWAYGRID, s);
}


/*******************************
 * GRID CONSTRUCTION           *
 *******************************/
/**
 * Construct the hot-tail grid according to the
 * given specification 's'.
 *
 * s:     Settings object specifying how to construct the
 *        hot-tail grid.
 * rgrid: Radial grid to use for defining the hot-tail grid.
 * type:  On return, contains the exact type of the constructed
 *        momentum grid.
 */
FVM::Grid *SimulationGenerator::ConstructHotTailGrid(
    Settings *s, FVM::RadialGrid *rgrid,
    enum OptionConstants::momentumgrid_type *type
) {
    bool enabled = s->GetBool(HOTTAILGRID "/enabled");

    if (!enabled)
        return nullptr;

    *type = (enum OptionConstants::momentumgrid_type)s->GetInteger(HOTTAILGRID "/type");

    FVM::MomentumGrid *mg;
    switch (*type) {
        case OptionConstants::MOMENTUMGRID_TYPE_PXI:
            mg = Construct_PXiGrid(s, HOTTAILGRID, 0.0, rgrid);
            break;

        // XXX WARNING: The runaway grid assumes that the first coordinate
        // on this grid is 'p'!

        default:
            throw SettingsException(
                "Unrecognized momentum grid type specified to hot-tail grid: " INT_T_PRINTF_FMT ".",
                *type
            );
    }

    auto *grid = new FVM::Grid(rgrid, mg);
    const int_t faces = s->GetInteger(HOTTAILGRID "/tpfaces");
    grid->SetTrappedPassingFaces(faces != 0, faces == 2);
    return grid;
}

/**
 * Construct the runaway grid according to the
 * given specification 's'.
 *
 * s:           Settings object specifying how to construct the
 *              runaway grid.
 * rgrid:       Radial grid to use for defining the runaway grid.
 * hottailGrid: Hot-tail grid to use for defining the runaway grid
 *              (can be 'nullptr').
 * type:        On return, contains the exact type of the constructed
 *              momentum grid.
 */
FVM::Grid *SimulationGenerator::ConstructRunawayGrid(
    Settings *s, FVM::RadialGrid *rgrid, FVM::Grid *hottailGrid,
    enum OptionConstants::momentumgrid_type *type
) {
    bool enabled = s->GetBool(RUNAWAYGRID "/enabled");

    if (!enabled)
        return nullptr;

    *type = (enum OptionConstants::momentumgrid_type)s->GetInteger(RUNAWAYGRID "/type");

    FVM::MomentumGrid *mg;
    real_t pmin;
    switch (*type) {
        case OptionConstants::MOMENTUMGRID_TYPE_PXI:
            if (hottailGrid == nullptr)
                pmin = s->GetReal(RUNAWAYGRID "/pmin");
            else
                pmin = hottailGrid->GetMomentumGrid(0)->GetP1_f(
                    hottailGrid->GetMomentumGrid(0)->GetNp1()
                );
            mg = Construct_PXiGrid(s, RUNAWAYGRID, pmin, rgrid);
            break;

        default:
            throw SettingsException(
                "Unrecognized momentum grid type specified to runaway grid: " INT_T_PRINTF_FMT ".",
                *type
            );
    }

    auto *grid = new FVM::Grid(rgrid, mg);
    const int_t faces = s->GetInteger(RUNAWAYGRID "/tpfaces");
    grid->SetTrappedPassingFaces(faces != 0, faces == 2);
    return grid;
}

/**
 * Construct a p/xi momentum grid.
 *
 * s:    Settings object specifying how to construct the grid.
 * mod:  Name of the module to load settings from.
 * pmin: Minimum momentum value on (flux) grid.
 */
FVM::PXiGrid::PXiMomentumGrid *SimulationGenerator::Construct_PXiGrid(
    Settings *s, const string& mod, const real_t pmin,
    FVM::RadialGrid *rgrid
) {
    int_t  np   = s->GetInteger(mod + "/np");
    int_t  nxi  = s->GetInteger(mod + "/nxi");
    real_t pmax = s->GetReal(mod + "/pmax");

    enum OptionConstants::pxigrid_ptype pgrid   = (enum OptionConstants::pxigrid_ptype)s->GetInteger(mod+"/pgrid");
    enum OptionConstants::pxigrid_xitype xigrid = (enum OptionConstants::pxigrid_xitype)s->GetInteger(mod+"/xigrid");

    // Verify grid limits
    if (pmax <= pmin)
        throw SettingsException(
            "%s: PMAX must be strictly greater than PMIN.",
            mod.c_str()
        );
    
    FVM::PXiGrid::PGridGenerator *pgg;
    FVM::PXiGrid::XiGridGenerator *xgg;

    // Construct P grid generator
    switch (pgrid) {
        case OptionConstants::PXIGRID_PTYPE_UNIFORM:
            pgg = new FVM::PXiGrid::PUniformGridGenerator(np, pmin, pmax);
            break;

        case OptionConstants::PXIGRID_PTYPE_BIUNIFORM: {
            real_t psep = s->GetReal(mod + "/psep");
            len_t npSep = s->GetInteger(mod + "/npsep", false);
            real_t npSep_frac = s->GetReal(mod + "/npsep_frac", false);

            if (npSep > 0) {
                pgg = new FVM::PXiGrid::PBiUniformGridGenerator(np, (len_t)npSep, pmin, psep, pmax);
                s->MarkUsed(mod + "/npsep");
            } else if (npSep_frac > 0) {
                pgg = new FVM::PXiGrid::PBiUniformGridGenerator(np, (real_t)npSep_frac, pmin, psep, pmax);
                s->MarkUsed(mod + "/npsep_frac");
            } else
                throw SettingsException("%s: Neither 'npsep' nor 'npsep_frac' have been specified.", mod.c_str());
        } break;

        case OptionConstants::PXIGRID_PTYPE_CUSTOM:{
            len_t len_pf;
            const real_t *p_f = s->GetRealArray(mod + "/p_f", 1, &len_pf);

            real_t *pf = new real_t[len_pf];
            for (len_t i = 0; i < len_pf; i++)
                pf[i] = p_f[i];

            if (p_f[0] != pmin) {
                DREAM::IO::PrintWarning(DREAM::IO::WARNING_OVERRIDE_CUSTOM_P_GRID, "%s: Setting first point of momentum grid to %f (given point deviates by %e).", mod.c_str(), pmin, p_f[0]-pmin);
                //throw SettingsException("%s: The first point on the custom momentum grid must be %f.", mod.c_str(), pmin);
                pf[0] = pmin;

                pgg = new FVM::PXiGrid::PCustomGridGenerator(pf, len_pf-1);
            } else
                pgg = new FVM::PXiGrid::PCustomGridGenerator(pf, len_pf-1);
        } break;

        default:
            throw SettingsException(
                "%s: Unrecognized P grid type specified: %d.",
                mod.c_str(), pgrid
            );
    }

    // Construct XI grid generator
    switch (xigrid) {
        case OptionConstants::PXIGRID_XITYPE_UNIFORM:
            xgg = new FVM::PXiGrid::XiUniformGridGenerator(nxi);
            break;

        case OptionConstants::PXIGRID_XITYPE_BIUNIFORM:{ 
            real_t xisep = s->GetReal(mod + "/xisep");
            len_t nxiSep = s->GetInteger(mod + "/nxisep", false);
            real_t nxiSep_frac = s->GetReal(mod + "/nxisep_frac", false);

            if (nxiSep > 0) {
                xgg = new FVM::PXiGrid::XiBiUniformGridGenerator(nxi, (len_t)nxiSep, xisep);
                s->MarkUsed(mod + "/nxisep");
            } else if (nxiSep_frac > 0) {
                xgg = new FVM::PXiGrid::XiBiUniformGridGenerator(nxi, (real_t)nxiSep_frac, xisep);
                s->MarkUsed(mod + "/nxisep_frac");
            } else
                throw SettingsException("%s: Neither 'nxisep' nor 'nxisep_frac' have been specified.", mod.c_str());
        } break;
        
        case OptionConstants::PXIGRID_XITYPE_UNIFORM_THETA:
            xgg = new FVM::PXiGrid::XiUniformThetaGridGenerator(nxi);
            break;
        	
        case OptionConstants::PXIGRID_XITYPE_BIUNIFORM_THETA:{ 
            real_t xisep = s->GetReal(mod + "/xisep");
            len_t nxiSep = s->GetInteger(mod + "/nxisep", false);
            real_t nxiSep_frac = s->GetReal(mod + "/nxisep_frac", false);

            if (nxiSep > 0) {
                xgg = new FVM::PXiGrid::XiBiUniformThetaGridGenerator(nxi, (len_t)nxiSep, xisep);
                s->MarkUsed(mod + "/nxisep");
            } else if (nxiSep_frac > 0) {
                xgg = new FVM::PXiGrid::XiBiUniformThetaGridGenerator(nxi, (real_t)nxiSep_frac, xisep);
                s->MarkUsed(mod + "/nxisep_frac");
            } else
                throw SettingsException("%s: Neither 'nxisep' nor 'nxisep_frac' have been specified.", mod.c_str());
        } break;
	
        case OptionConstants::PXIGRID_XITYPE_CUSTOM:{
            len_t len_xif;
            const real_t *xi_f = s->GetRealArray(mod + "/xi_f", 1, &len_xif);
            xgg = new FVM::PXiGrid::XiCustomGridGenerator(xi_f, len_xif-1);
        } break;

        case OptionConstants::PXIGRID_XITYPE_TRAPPED: {
            real_t dxiMax = s->GetReal(mod + "/dximax");
            len_t nxiPass = s->GetInteger(mod + "/nxipass");
            len_t nxiTrap = s->GetInteger(mod + "/nxitrap");
            real_t width  = s->GetReal(mod + "/boundarylayerwidth");

            xgg = new FVM::PXiGrid::XiTrappedPassingBoundaryLayerGridGenerator(dxiMax, nxiPass, nxiTrap, width);
        } break;

        default:
            throw SettingsException(
                "%s: Unrecognized XI grid type specified: %d.",
                mod.c_str(), xigrid
            );
    }

    // Insert cells around the trapped-passing boundaries
    const int_t faces = s->GetInteger(mod + "/tpfaces");
    if (faces < 0 || faces > 2 || (faces && s->GetBool(mod + "/insertboundarylayers")))
        throw SettingsException("%s: Invalid trapped-passing face or layer settings.", mod.c_str());
    if (faces || s->GetBool(mod + "/insertboundarylayers")) {
        if (xigrid == OptionConstants::PXIGRID_XITYPE_TRAPPED)
            throw SettingsException(
                "%s: The trapped-passing boundary layer grid already has boundary layers.",
                mod.c_str()
            );
        xgg = new FVM::PXiGrid::XiInsertBoundaryLayersGenerator(xgg,
            s->GetReal(mod + "/boundarylayerwidth"), faces != 0, faces == 2);
    }

    auto *pxmgg = new FVM::PXiGrid::MomentumGridGenerator(pgg, xgg);
    return new FVM::PXiGrid::PXiMomentumGrid(pxmgg, 0, rgrid);
}


/**
 * Check the pitch grids in toroidal geometry, where some particles are
 * trapped. Warn if a pitch grid has no boundary layers at the
 * trapped-passing boundaries (neither the trapped-passing boundary layer
 * grid nor a grid with inserted boundary layers, and none are found by
 * XiBoundaryLayers::HasBoundaryLayers).
 * This must be called after the grids have been built.
 *
 * s:           Settings object.
 * hottailGrid: The (built) hot-tail grid, or nullptr.
 * runawayGrid: The (built) runaway grid, or nullptr.
 */
void SimulationGenerator::VerifyTrappedPitchGrid(
    Settings *s, FVM::Grid *hottailGrid, FVM::Grid *runawayGrid
) {
    // The warning is printed only once per run, so it names all grids
    string noLayers, singlePitch;
    auto add = [](string& names, const string& name) {
        names += (names.empty() ? "" : " and ") + name;
    };

    const pair<string, FVM::Grid*> grids[] = {
        {HOTTAILGRID, hottailGrid}, {RUNAWAYGRID, runawayGrid}
    };
    for (const auto& [mod, grid] : grids) {
        // Only p-xi grids with more than one pitch cell, in toroidal geometry
        if (grid == nullptr)
            continue;
        if ((enum OptionConstants::momentumgrid_type)s->GetInteger(mod + "/type") != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            continue;
        // The pitch grid is the same at all radii
        const FVM::MomentumGrid *mg = grid->GetMomentumGrid(0);
        if (mg->GetNp2() < 2)
            continue;

        if (grid->HasTrappedPassingFaces() && s->GetInteger(mod + "/nxi") == 1)
            add(singlePitch, mod);

        const FVM::RadialGrid *rg = grid->GetRadialGrid();
        const real_t *xi0T = rg->GetXi0TrappedBoundary();
        if (*std::max_element(xi0T, xi0T+rg->GetNr()) <= 0)
            continue;

        // (The trapped-passing boundary layer grid, and grids into which
        // they are inserted, always have them)
        if ((enum OptionConstants::pxigrid_xitype)s->GetInteger(mod + "/xigrid") != OptionConstants::PXIGRID_XITYPE_TRAPPED &&
            !s->GetInteger(mod + "/tpfaces") && !s->GetBool(mod + "/insertboundarylayers") &&
            !FVM::PXiGrid::XiBoundaryLayers::HasBoundaryLayers(mg->GetP2_f(), mg->GetNp2(), xi0T, rg->GetNr()))
            add(noLayers, mod);
    }

    if (!singlePitch.empty())
        DREAM::IO::PrintWarning(
            DREAM::IO::WARNING_SINGLE_PITCH_CELL_TP,
            "%s: Inserting trapped-passing faces into a single pitch cell "
            "enables the pitch-resolved equation. Disable face insertion "
            "to use the isotropic equation.", singlePitch.c_str()
        );

    if (!noLayers.empty())
        DREAM::IO::PrintWarning(
            DREAM::IO::WARNING_NO_TRAPPED_PASSING_BOUNDARY_LAYERS,
            "%s: The pitch grid has no boundary layers at the trapped-passing "
            "boundaries, which are then poorly resolved. Insert boundary layers "
            "with setTrappedPassingBoundaryLayers(), or use the trapped-passing "
            "boundary layer grid.",
            noLayers.c_str()
        );
}
