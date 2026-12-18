/**
 * Definition of equations relating to the hot electron
 * distribution function.
 */

#include <algorithm>
#include <iostream>
#include <string>
#include <gsl/gsl_sf_bessel.h>
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "DREAM/EquationSystem.hpp"
#include "FVM/Equation/ConstantParameter.hpp"
#include "FVM/Equation/DiagonalQuadraticTerm.hpp"
#include "FVM/Equation/DiagonalLinearTerm.hpp"
#include "FVM/Equation/Operator.hpp"
#include "FVM/Equation/IdentityTerm.hpp"
#include "FVM/Equation/TransientTerm.hpp"
#include "DREAM/Equations/Fluid/AvalancheGrowthTerm.hpp"
#include "DREAM/Equations/Fluid/ComptonRateTerm.hpp"
#include "DREAM/Equations/Fluid/DensityFromDistributionFunction.hpp"
#include "DREAM/Equations/Fluid/FreeElectronDensityTransientTerm.hpp"
#include "DREAM/Equations/Fluid/KineticEquationTermIntegratedOverMomentum.hpp"
#include "DREAM/Equations/Fluid/MollerProductionRateTerm.hpp"
#include "DREAM/Equations/Kinetic/AvalancheSourceRP.hpp"
#include "DREAM/Equations/Fluid/TotalElectronDensityFromKinetic/TotalElectronDensityFromKineticAvalancheRP.hpp"
#include "DREAM/Equations/Fluid/TotalElectronDensityFromKinetic/TotalElectronDensityFromKineticCompton.hpp"
#include "DREAM/Equations/Fluid/TotalElectronDensityFromKinetic/TotalElectronDensityFromKineticTritium.hpp"
#include "DREAM/Equations/Kinetic/BCIsotropicSourcePXi.hpp"
#include "DREAM/Equations/Kinetic/ComptonSource.hpp"
#include "DREAM/Equations/Kinetic/ElectricFieldTerm.hpp"
#include "DREAM/Equations/Kinetic/ElectricFieldDiffusionTerm.hpp"
#include "DREAM/Equations/Kinetic/EnergyDiffusionTerm.hpp"
#include "DREAM/Equations/Kinetic/MollerBoltzmannOperator.hpp"
#include "DREAM/Equations/Kinetic/PitchScatterTerm.hpp"
#include "DREAM/Equations/Kinetic/SlowingDownTerm.hpp"
#include "DREAM/Equations/Kinetic/ParticleSourceTerm.hpp"
#include "DREAM/Equations/Kinetic/TritiumSource.hpp"

#include "DREAM/IO.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalKineticKinetic.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalLoss.hpp"
#include "FVM/Equation/BoundaryConditions/PInternalBoundaryCondition.hpp"
#include "FVM/Equation/BoundaryConditions/XiInternalBoundaryCondition.hpp"
#include "FVM/Interpolator3D.hpp"


using namespace DREAM;
using namespace std;

#define MODULENAME "eqsys/f_hot"


/**
 * Define settings for the hot-tail distribution function.
 *
 * s: Settings object to define options in.
 */
void SimulationGenerator::DefineOptions_f_hot(Settings *s) {
    DefineOptions_f_general(s, MODULENAME);

    // Cold electron definition
    s->DefineSetting(MODULENAME "/pThreshold", "Threshold momentum that defines n_hot from f_hot when resolving thermal population on grid.", (real_t) 5.0);
    s->DefineSetting(MODULENAME "/pThresholdMode", "Unit of provided threshold momentum pThreshold (thermal or mc).", (int_t) FVM::MomentQuantity::P_THRESHOLD_MODE_MIN_THERMAL);
    s->DefineSetting(MODULENAME "/particleSource", "Include particle source which enforces the integral over the distribution to follow n_hot+n_cold.", (int_t) OptionConstants::EQTERM_PARTICLE_SOURCE_EXPLICIT);
    s->DefineSetting(MODULENAME "/particleSourceShape", "Determines the shape of the particle source term.", (int_t)OptionConstants::EQTERM_PARTICLE_SOURCE_SHAPE_MAXWELLIAN);
	
    s->DefineSetting(MODULENAME "/dist_mode", "Which analytic model to use for the hottail distribution", (int_t)OptionConstants::UQTY_F_HOT_DIST_MODE_NONREL);
}

/**
 * Construct the equation for the hot electron distribution
 * function. This function is only called if the hot-tail grid
 * is enabled.
 *
 * eqsys: Equation system to put the equation in.
 * s:     Settings object describing how to construct the equation.
 */
void SimulationGenerator::ConstructEquation_f_hot(
    EquationSystem *eqsys, Settings *s, struct OtherQuantityHandler::eqn_terms *oqty_terms
) {
	enum OptionConstants::uqty_distribution_mode mode =
		(enum OptionConstants::uqty_distribution_mode)
			s->GetInteger(MODULENAME "/mode");
	
	if (mode == OptionConstants::UQTY_DISTRIBUTION_MODE_PRESCRIBED)
		ConstructEquation_f_hot_prescribed(
			eqsys, s
		);
	else
		ConstructEquation_f_hot_kineq(
			eqsys, s, oqty_terms
		);
}

void SimulationGenerator::ConstructEquation_f_hot_kineq(
    EquationSystem *eqsys, Settings *s,
	struct OtherQuantityHandler::eqn_terms *oqty_terms
) {
    len_t id_f_hot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);
    FVM::Grid *hottailGrid = eqsys->GetHotTailGrid();

    // EXTERNAL BOUNDARY CONDITIONS
    // Lose particles to runaway region
    bool addExternalBC = not eqsys->HasRunawayGrid();
    bool addInternalBC = true;
    bool rescaleMaxwellian = true;
    const bool collfreqModeFull =
        s->GetInteger("collisions/collfreq_mode") == OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_FULL;
    const auto particleSource = static_cast<OptionConstants::eqterm_particle_source_mode>(
        s->GetInteger(MODULENAME "/particleSource")
    );
    const bool explicitParticleSource = HasExplicitParticleSource(eqsys, s);
    FVM::Operator *transport_fhot = nullptr;
    FVM::Operator *eqn = ConstructEquation_f_general(
        s, MODULENAME, eqsys, id_f_hot, hottailGrid, eqsys->GetHotTailGridType(),
        eqsys->GetHotTailCollisionHandler(), addExternalBC, addInternalBC,
        explicitParticleSource ? &transport_fhot : nullptr,
        &oqty_terms->f_hot_advective_bc, &oqty_terms->f_hot_diffusive_bc,
        &oqty_terms->f_hot_ripple_Dxx, &oqty_terms->f_hot_synchrotron,
		&oqty_terms->f_hot_timevaryingb, rescaleMaxwellian
    );

    // Add kinetic-kinetic boundary condition if necessary...
    if (!addExternalBC) {
		len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
		eqn->AddBoundaryCondition(new FVM::BC::PXiExternalKineticKinetic(
			hottailGrid, hottailGrid, eqsys->GetRunawayGrid(), eqn,
			id_f_hot, id_f_re, FVM::BC::PXiExternalKineticKinetic::TYPE_LOWER
		));
    }

    const real_t sourceSign = -1.0;  // convention: sources moved to LHS with negative sign

    // several equation terms (Compton, Boltzmann) exist in the (f_hot, n_tot) block
    // and need to share operator
    len_t id_n_tot = eqsys->GetUnknownHandler()->GetUnknownID(OptionConstants::UQTY_N_TOT);
    FVM::Operator *Op_ntot = new FVM::Operator(hottailGrid);

    // Kinetic avalanche source for f_hot.
    // - Boltzmann knock-on operator contributes in the (f_hot, n_tot) block (explicit in f_primary).
    // - The shared RP spectrum accounts for off-grid primaries in every Boltzmann model.
    OptionConstants::eqterm_avalanche_mode ava_mode = (enum OptionConstants::eqterm_avalanche_mode)s->GetInteger("eqsys/n_re/avalanche");
    const auto *kh = eqsys->GetMollerKernelHandler();
    auto *rp = kh ? kh->GetRP() : nullptr;
    const bool include_RP_source = ava_mode == OptionConstants::EQTERM_AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI;
    if(include_RP_source){
        if (eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException(
                "f_hot: Kinetic avalanche sources only implemented for p-xi grid."
            );
        len_t id_n_re = eqsys->GetUnknownHandler()->GetUnknownID(OptionConstants::UQTY_N_RE);
        real_t pCutoff = s->GetReal("eqsys/n_re/pCutAvalanche");

        FVM::Operator *Op_ava = new FVM::Operator(hottailGrid);
        oqty_terms->f_hot_knock_on_RP =
            new AvalancheSourceRP(hottailGrid, eqsys->GetUnknownHandler(), pCutoff, sourceSign);
        Op_ava->AddTerm(oqty_terms->f_hot_knock_on_RP);
        eqsys->SetOperator(id_f_hot, id_n_re, Op_ava);
    }
    if (rp) {
        auto *unknowns = eqsys->GetUnknownHandler();
        oqty_terms->rp_hot = new RosenbluthPutvinskiBoltzmannTerm(
            hottailGrid, unknowns, rp, RosenbluthPutvinskiBoltzmann::HOTTAIL, sourceSign);
        Op_ntot->AddTerm(oqty_terms->rp_hot);
    }
    if (kh && kh->HasHotHot()) {
        // Boltzmann knock-ons on the hottail grid from resolved primaries.
        oqty_terms->knock_on_general_hot_hot = new MollerBoltzmannOperator(
            hottailGrid, hottailGrid, eqsys->GetUnknownHandler(), id_f_hot, kh->EnergyHotHot(),
            kh->AngleHotHot(), sourceSign
        );
        if (s->GetInteger("solver/type") == OptionConstants::SOLVER_TYPE_AVALANCHE) {
            oqty_terms->knock_on_general_hot_hot->UseTrialPrimary();
            rp->UseTrialPrimary();
        }
        Op_ntot->AddTerm(oqty_terms->knock_on_general_hot_hot);

        if (kh->HasHotRe()) {
            const len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
            oqty_terms->knock_on_general_hot_re = new MollerBoltzmannOperator(
                hottailGrid, eqsys->GetRunawayGrid(), eqsys->GetUnknownHandler(), id_f_re,
                kh->EnergyHotRe(), kh->AngleHotRe(), sourceSign
            );
            Op_ntot->AddTerm(oqty_terms->knock_on_general_hot_re);
        }
    }

    // Add Compton source
    OptionConstants::eqterm_compton_mode compton_mode = (enum OptionConstants::eqterm_compton_mode)s->GetInteger("eqsys/n_re/compton/mode");
    if(compton_mode == OptionConstants::EQTERM_COMPTON_MODE_KINETIC) {
        if(eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException("f_hot: Kinetic Compton source only implemented for p-xi grid.");

        oqty_terms->comptonSource_hottail = new ComptonSource(hottailGrid, eqsys->GetUnknownHandler(), LoadDataT("eqsys/n_re/compton", s, "flux"), 
            s->GetReal("eqsys/n_re/compton/gammaInt"), s->GetReal("eqsys/n_re/compton/C1"), s->GetReal("eqsys/n_re/compton/C2"), s->GetReal("eqsys/n_re/compton/C3"), 
            hottailGrid->GetMomentumGrid(0)->GetP1_f(hottailGrid->GetNp1(0)), sourceSign);
        Op_ntot->AddTerm(oqty_terms->comptonSource_hottail);
    }
    if (!Op_ntot->IsEmpty()) {
        eqsys->SetOperator(id_f_hot, id_n_tot, Op_ntot);
    } else {
        delete Op_ntot;
    }
    // Add tritium source
    OptionConstants::eqterm_tritium_mode tritium_mode = (enum OptionConstants::eqterm_tritium_mode)s->GetInteger("eqsys/n_re/tritium");
    if(tritium_mode == OptionConstants::EQTERM_TRITIUM_MODE_KINETIC) {
        if(eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException("f_hot: Kinetic tritium source only implemented for p-xi grid.");

        FVM::Operator *Op_tritium = new FVM::Operator(hottailGrid);    
        const len_t *ti = eqsys->GetIonHandler()->GetTritiumIndices();
        for(len_t iT=0; iT<eqsys->GetIonHandler()->GetNTritiumIndices(); iT++){
            oqty_terms->tritiumSource_hottail.push_back(new TritiumSource(hottailGrid, eqsys->GetUnknownHandler(), eqsys->GetIonHandler(), ti[iT], 0., sourceSign));
            Op_tritium->AddTerm(oqty_terms->tritiumSource_hottail[iT]);
        }
        len_t id_n_i = eqsys->GetUnknownHandler()->GetUnknownID(OptionConstants::UQTY_ION_SPECIES);
        eqsys->SetOperator(id_f_hot, id_n_i, Op_tritium);
    }

    // PARTICLE SOURCE TERMS
    const len_t id_Sp = eqsys->GetUnknownID(OptionConstants::UQTY_S_PARTICLE);

    OptionConstants::eqterm_particle_source_shape pSourceShape  = (OptionConstants::eqterm_particle_source_shape)s->GetInteger(MODULENAME "/particleSourceShape");
    // Enable particle source term ?
    if(collfreqModeFull){
        FVM::Operator *Op_source = new FVM::Operator(hottailGrid);

        enum ParticleSourceTerm::ParticleSourceShape shape;
        switch (pSourceShape) {
            case OptionConstants::EQTERM_PARTICLE_SOURCE_SHAPE_MAXWELLIAN:
                shape = ParticleSourceTerm::PARTICLE_SOURCE_SHAPE_MAXWELLIAN;
                break;

            case OptionConstants::EQTERM_PARTICLE_SOURCE_SHAPE_DELTA:
                shape = ParticleSourceTerm::PARTICLE_SOURCE_SHAPE_DELTA;
                break;
            
            default:
                throw SettingsException("Unrecognized particle source term shape: %d.", pSourceShape);
        }

        // Construct particle source term
        Op_source->AddTerm(
            new ParticleSourceTerm(
                hottailGrid,eqsys->GetUnknownHandler(), shape
            )
        );
        eqsys->SetOperator(id_f_hot, id_Sp, Op_source);
    }

    FVM::Grid *fluidGrid = eqsys->GetFluidGrid();
    if(particleSource==OptionConstants::EQTERM_PARTICLE_SOURCE_IMPLICIT && collfreqModeFull)
        ConstructEquation_S_particle_implicit(eqsys, s);
    else if (explicitParticleSource)
        ConstructEquation_S_particle_explicit(eqsys, s, oqty_terms, transport_fhot);
    else {
        // if inactivated, just prescribe to 0
        FVM::Operator *Op = new FVM::Operator(fluidGrid);
        Op->AddTerm(new FVM::ConstantParameter(fluidGrid, 0));
        eqsys->SetOperator(id_Sp, id_Sp, Op, "zero");
    }
    // initialize Sp to 0
    real_t *initZero = new real_t[fluidGrid->GetNr()];
    for(len_t ir=0; ir<fluidGrid->GetNr();ir++)
        initZero[ir] = 0;
    eqsys->SetInitialValue(id_Sp, initZero);
    delete [] initZero;   
}

/**
 * Prescribe f_hot in time.
 */
void SimulationGenerator::ConstructEquation_f_hot_prescribed(
    EquationSystem *eqsys, Settings *s
) {
	/**
	 * In order to implement prescribed mode for f_hot, we should make
	 * sure that all moments can be calculated appropriately for it
	 * (e.g. j_ohm, n_cold, n_hot etc.)
	 */
	throw DREAMException(
		"Prescribed mode is not available for 'f_hot' yet."
	);
		
    len_t id_f_hot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);
    FVM::Grid *hottailGrid = eqsys->GetHotTailGrid();

	ConstructEquation_f_prescribed(
		id_f_hot, eqsys, hottailGrid, s, MODULENAME
	);

	eqsys->initializer->AddRule(
		id_f_hot, EqsysInitializer::INITRULE_EVAL_EQUATION
	);
}

/**
 * Returns true if S_particle is given by the explicit model
 * (see 'ConstructEquation_S_particle_explicit()').
 */
bool SimulationGenerator::HasExplicitParticleSource(EquationSystem *eqsys, Settings *s) {
    const bool collfreqModeFull =
        s->GetInteger("collisions/collfreq_mode") == OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_FULL;
    const auto particleSource = static_cast<OptionConstants::eqterm_particle_source_mode>(
        s->GetInteger(MODULENAME "/particleSource")
    );

    return eqsys->HasHotTailGrid() && collfreqModeFull
        && particleSource == OptionConstants::EQTERM_PARTICLE_SOURCE_EXPLICIT;
}

/**
 * Build the equation for S_particle, which contains the rate at which the total local free electron density changes
 * (i.e. by ionization, transport of hot electrons, runaway sources).
 * Uses the implicit method, where the source amplitude is indirectly set by requiring
 * that the hot distribution integrates to n_cold + n_hot.
 */
void SimulationGenerator::ConstructEquation_S_particle_implicit(EquationSystem *eqsys, Settings *){
    FVM::Grid *fluidGrid = eqsys->GetFluidGrid();
    const len_t id_Sp = eqsys->GetUnknownID(OptionConstants::UQTY_S_PARTICLE);
    const len_t id_n_cold = eqsys->GetUnknownID(OptionConstants::UQTY_N_COLD);
    const len_t id_n_hot = eqsys->GetUnknownID(OptionConstants::UQTY_N_HOT);
    const len_t id_f_hot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);

    FVM::Operator *Op1 = new FVM::Operator(fluidGrid);
    FVM::Operator *Op2 = new FVM::Operator(fluidGrid);
    FVM::Operator *Op3 = new FVM::Operator(fluidGrid);
    Op1->AddTerm(new FVM::IdentityTerm(fluidGrid,-1.0));
    Op2->AddTerm(new FVM::IdentityTerm(fluidGrid,-1.0));
    Op3->AddTerm(new DensityFromDistributionFunction(
            fluidGrid, eqsys->GetHotTailGrid(), id_Sp, id_f_hot,eqsys->GetUnknownHandler()
        ));
    eqsys->SetOperator(id_Sp, id_n_cold, Op1, "integral(f_hot) = n_cold + n_hot");
    eqsys->SetOperator(id_Sp, id_n_hot,  Op2);
    eqsys->SetOperator(id_Sp, id_f_hot,  Op3);
}

/**
 * Build the equation for S_particle, which contains the rate at which the total local free electron density changes
 * (i.e. by ionization, transport of hot electrons, runaway sources).
 * Uses the explicit model, where the required amplitude of S_particle is directly set
 * by setting it to the sum of all equation terms that modify the electron density
 */
void SimulationGenerator::ConstructEquation_S_particle_explicit(
    EquationSystem *eqsys, Settings *s, struct OtherQuantityHandler::eqn_terms *oqty_terms,
    FVM::Operator *transport_fhot
) {
    FVM::Grid *fluidGrid = eqsys->GetFluidGrid();
    FVM::Grid *hottailGrid = eqsys->GetHotTailGrid();
    FVM::UnknownQuantityHandler *unknowns = eqsys->GetUnknownHandler();
    
    const len_t id_Sp = eqsys->GetUnknownID(OptionConstants::UQTY_S_PARTICLE);
    const len_t id_ni = eqsys->GetUnknownID(OptionConstants::UQTY_ION_SPECIES);
    const len_t id_nre = eqsys->GetUnknownID(OptionConstants::UQTY_N_RE);
    const len_t id_ntot = eqsys->GetUnknownID(OptionConstants::UQTY_N_TOT);
    const len_t id_fhot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);

    std::string desc = "S_particle = dn_free/dt";

    FVM::Operator *Op_Sp = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_Ni = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_Ntot = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_Nre = new FVM::Operator(fluidGrid);

    Op_Sp->AddTerm(new FVM::IdentityTerm(fluidGrid,-1.0));

    // FREE ELECTRON TERM
    Op_Ni->AddTerm(new FreeElectronDensityTransientTerm(fluidGrid,eqsys->GetIonHandler(),id_ni));    

    // N_RE SOURCES
    
    // Add contribution from kinetic avalanche source
    OptionConstants::eqterm_avalanche_mode ava_mode = (enum OptionConstants::eqterm_avalanche_mode)s->GetInteger("eqsys/n_re/avalanche");
    const auto *kh = eqsys->GetMollerKernelHandler();
    auto *rp = kh ? kh->GetRP() : nullptr;
    const bool include_RP_source = ava_mode == OptionConstants::EQTERM_AVALANCHE_MODE_ROSENBLUTH_PUTVINSKI;
    if(include_RP_source) {
        if(eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException("f_hot: Kinetic avalanche source only implemented for p-xi grid.");

        real_t pCutoff = s->GetReal("eqsys/n_re/pCutAvalanche");
        real_t pMax = hottailGrid->GetMomentumGrid(0)->GetP1_f(hottailGrid->GetNp1(0));
        Op_Nre->AddTerm(
            new TotalElectronDensityFromKineticAvalancheRP(fluidGrid, pCutoff, pMax, unknowns, -1.0)
        );
        desc += " - internal avalanche";
    }
    if (rp) {
        // All births from the common RP component, including above-grid
        // births, participate in the cold-population particle balance.
        Op_Ntot->AddTerm(new RosenbluthPutvinskiBoltzmannTerm(
            fluidGrid, unknowns, rp, RosenbluthPutvinskiBoltzmann::ALL, -1.0));
        desc += " - infinite-energy knock-on births";
    }
    if (kh && kh->HasHotHot()) {
        const real_t sourceSign = -1.0;
        const len_t id_f_hot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);

        // (hot <- hot)
        Op_Ntot->AddTerm(new MollerProductionRateTerm(
            fluidGrid, hottailGrid, hottailGrid, unknowns, id_f_hot, kh->EnergyHotHot(), sourceSign
        ));

        // Include both pairs with runaway-grid primaries when present.
        if (kh->HasHotRe()) {
            const len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);

            // (hot <- re)
            Op_Ntot->AddTerm(new MollerProductionRateTerm(
                fluidGrid, hottailGrid, eqsys->GetRunawayGrid(), unknowns, id_f_re,
                kh->EnergyHotRe(), sourceSign
            ));

            // (re <- re)
            Op_Ntot->AddTerm(new MollerProductionRateTerm(
                fluidGrid, eqsys->GetRunawayGrid(), eqsys->GetRunawayGrid(), unknowns, id_f_re,
                kh->EnergyReRe(), sourceSign
            ));
        }
    }
    // Add contribution from kinetic Compton source
    OptionConstants::eqterm_compton_mode compton_mode = (enum OptionConstants::eqterm_compton_mode)s->GetInteger("eqsys/n_re/compton/mode");
    if(compton_mode == OptionConstants::EQTERM_COMPTON_MODE_KINETIC) {
        real_t pMax = hottailGrid->GetMomentumGrid(0)->GetP1_f(hottailGrid->GetNp1(0));
        
        if(eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException("f_hot: Kinetic compton source only implemented for p-xi grid.");

        Op_Ntot->AddTerm(
            new TotalElectronDensityFromKineticCompton(fluidGrid, 0, pMax, LoadDataT("eqsys/n_re/compton", s, "flux"), 
                s->GetReal("eqsys/n_re/compton/gammaInt"), s->GetReal("eqsys/n_re/compton/C1"), s->GetReal("eqsys/n_re/compton/C2"), 
                s->GetReal("eqsys/n_re/compton/C3"), -1.0)
        );
        desc += " - internal Compton";
    }
    
    // Add contribution from kinetic tritium source
    OptionConstants::eqterm_tritium_mode tritium_mode = (enum OptionConstants::eqterm_tritium_mode)s->GetInteger("eqsys/n_re/tritium");
    if(tritium_mode == OptionConstants::EQTERM_TRITIUM_MODE_KINETIC) {
        real_t pMax = hottailGrid->GetMomentumGrid(0)->GetP1_f(hottailGrid->GetNp1(0));
        
        real_t pLimTritium = sqrt((18.6e3/Constants::mc2inEV + 1)*(18.6e3/Constants::mc2inEV + 1) - 1);
        if(pMax < pLimTritium) 
            DREAM::IO::PrintWarning(
                DREAM::IO::WARNING_TRITIUM_GENERATION_INVALID,
                "Momentum limit of hot-tail grid (%.2f) is lower than upper "
                "limit for momentum of tritium beta decay (%.2f). The electrons "
                "created above the hot-tail grid are added directly to n_re.", pMax, pLimTritium
            );
        if(eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException("f_hot: Kinetic tritium source only implemented for p-xi grid.");
        
        // Electrons created above the hot-tail grid are counted by the
        // fluid tritium source (added with the runaway sources below)
        const real_t pUpper = std::min(pMax, pLimTritium);
        const len_t *ti = eqsys->GetIonHandler()->GetTritiumIndices();
        for(len_t iT=0; iT<eqsys->GetIonHandler()->GetNTritiumIndices(); iT++){
            Op_Ni->AddTerm(
                new TotalElectronDensityFromKineticTritium(fluidGrid, 0, pUpper, unknowns, eqsys->GetIonHandler(), ti[iT], -1.0)
            );
        }

        
        desc += " - internal tritium";
    }
    // Add source terms
    bool signPositive = false;
    RunawaySourceTermHandler *rsth = ConstructRunawaySourceTermHandler(
        fluidGrid, hottailGrid, eqsys->GetRunawayGrid(), fluidGrid, eqsys->GetUnknownHandler(),
        eqsys->GetREFluid(), eqsys->GetIonHandler(), eqsys->GetAnalyticHottailDistribution(), oqty_terms, s, signPositive
    );
	eqsys->AddRunawaySourceTermHandler(rsth);

    rsth->AddToOperators(Op_Nre, Op_Ntot, Op_Ni);
    desc += rsth->GetDescription();

    bool hasNreTransport = ConstructTransportTerm(
        Op_Nre, "eqsys/n_re", fluidGrid,
        OptionConstants::MOMENTUMGRID_TYPE_PXI, 
        eqsys,s, false, false,
        &oqty_terms->n_re_advective_bc, &oqty_terms->n_re_diffusive_bc
    );
    if (hasNreTransport) {
        SetAdvectionInterpolation_n_re(Op_Nre, s, id_nre);
        desc += " - re transport";
    }

    eqsys->SetOperator(id_Sp, id_nre, Op_Nre);
    eqsys->SetOperator(id_Sp, id_ntot, Op_Ntot);
    eqsys->SetOperator(id_Sp, id_ni, Op_Ni);

    if (transport_fhot != nullptr) {
        FVM::Operator *Op_fhot = new FVM::Operator(fluidGrid);
        Op_fhot->AddTerm(new KineticEquationTermIntegratedOverMomentum(
            fluidGrid, hottailGrid, transport_fhot, id_fhot, unknowns
        ));
        desc += " - f_hot transport";
        eqsys->SetOperator(id_Sp, id_fhot, Op_fhot);
    }

    eqsys->SetOperator(id_Sp, id_Sp, Op_Sp, desc);
}




