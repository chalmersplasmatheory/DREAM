/**
 * Construct an 'OtherQuantityHandler' object.
 */

#include <algorithm>
#include <memory>
#include <iostream>
#include <string>
#include "DREAM/OtherQuantityHandler.hpp"
#include "DREAM/UnknownQuantityEquation.hpp"
#include "FVM/UnknownQuantityHandler.hpp"
#include "DREAM/PostProcessor.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "DREAM/Settings/Settings.hpp"
#include "DREAM/Solver/RunawayProbability.hpp"
#include "DREAM/Solver/SolverAvalanche.hpp"


#define MODULENAME "other"

using namespace DREAM;
using namespace std;

/**
 * Define all options available for the 'OtherQuantityHandler'.
 */
void SimulationGenerator::DefineOptions_OtherQuantities(Settings *s) {
    s->DefineSetting(MODULENAME "/runaway/lower", "Lower absorbing momentum in mc", (real_t)0);
    s->DefineSetting(MODULENAME "/runaway/upper", "Upper target momentum in mc", (real_t)0);
    s->DefineSetting(MODULENAME "/include", "List of names of other quantities to include", (const string)"");
}

/**
 * Construct an 'OtherQuantityHandler' object.
 */
void SimulationGenerator::ConstructOtherQuantityHandler(
    EquationSystem *eqsys, Settings *s,
    struct OtherQuantityHandler::eqn_terms *oqty_terms
) {
    OtherQuantityHandler *oqh = new OtherQuantityHandler(
        eqsys->GetHotTailCollisionHandler(), eqsys->GetRunawayCollisionHandler(),
        eqsys->GetPostProcessor(), eqsys->GetREFluid(), eqsys->GetUnknownHandler(),
        eqsys->GetEquations(), eqsys->GetIonHandler(), eqsys->GetSPIHandler(), eqsys->GetBootstrap(),
		eqsys->GetFluidGrid(), eqsys->GetHotTailGrid(), eqsys->GetRunawayGrid(),
		eqsys->GetScalarGrid(), oqty_terms
    );

    const vector<string> other = s->GetStringList(MODULENAME "/include");

    eqsys->SetOtherQuantityHandler(oqh);

    // Keep these solves out of wildcard and group expansion. An explicit
    // request registers the associated metadata along with the map.
    const auto requested = [&other](const std::string& name) {
        return std::find(other.begin(), other.end(), name) != other.end();
    };
    const bool moment = requested("hottail/runawayTimeMoment");
    const bool value = requested("hottail/avalancheValue");
    for (const auto& name : other) {
        if (name == "all")
            oqh->RegisterAllQuantities();
        else if (name != "hottail/runawayProbability" && name != "hottail/runawayTimeMoment" &&
            name != "hottail/avalancheValue")
            oqh->RegisterQuantity(name);
    }

    auto *hot = eqsys->GetHotTailGrid(), *fluid = eqsys->GetFluidGrid();
    const auto add = [oqh](const std::string& name, const std::string& desc,
        FVM::Grid *grid, std::function<void(real_t,FVM::QuantityData*)> store) {
        oqh->RegisterDiagnostic(new OtherQuantity(name, desc, grid, 1, FVM::FLUXGRIDTYPE_DISTRIBUTION, store));
    };
    if (requested("hottail/runawayProbability") || moment) {
        auto q = std::make_shared<RunawayProbability>(eqsys,
            s->GetReal("other/runaway/lower"), s->GetReal("other/runaway/upper"), moment);
        add("hottail/runawayProbability", "Frozen probability of reaching the upper face first", hot,
            [q](real_t t, FVM::QuantityData *d) { d->Store(q->GetProbability(t)); });
        if (moment)
            add("hottail/runawayTimeMoment", "First moment of successful passage time [s]", hot,
                [q](real_t t, FVM::QuantityData *d) { d->Store(q->GetTimeMoment(t)); });
        add("fluid/runawayPLower", "Lower absorbing momentum face [mc]", fluid,
            [q](real_t, FVM::QuantityData *d) { d->Store(q->GetLower()); });
        add("fluid/runawayPUpper", "Upper target momentum face [mc]", fluid,
            [q](real_t, FVM::QuantityData *d) { d->Store(q->GetUpper()); });
    }
    if (value) {
        if (s->GetInteger("solver/type") != OptionConstants::SOLVER_TYPE_AVALANCHE)
            throw SettingsException("Avalanche value requires a stationary avalanche mode.");
        // The solver is constructed after the diagnostic registrations.
        add("hottail/avalancheValue", "Reproductive value per particle, including descendants", hot,
            [eqsys](real_t, FVM::QuantityData *d) {
                d->Store(static_cast<SolverAvalanche*>(eqsys->GetSolver())->GetAvalancheValue());
            });
        if (s->GetInteger("solver/avalanche/reservoir") == OptionConstants::AVALANCHE_EXTERNAL_RP)
            add("fluid/avalancheValueExternal", "Reproductive value of an external primary", fluid,
                [eqsys](real_t, FVM::QuantityData *d) {
                    d->Store(static_cast<SolverAvalanche*>(eqsys->GetSolver())->GetExternalValue());
                });
    }
}
