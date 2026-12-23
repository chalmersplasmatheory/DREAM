/**
 * Definition of equations relating to n_re (the radial density
 * of runaway electrons).
 */

#include "DREAM/EquationSystem.hpp"
#include "DREAM/Equations/Kinetic/MollerScatteringGrid.hpp"
#include "DREAM/Equations/Fluid/DensityFromBoundaryFluxPXI.hpp"
#include "DREAM/Equations/Fluid/AvalancheGrowthTerm.hpp"
#include "DREAM/Equations/Fluid/DensityFromDistributionFunction.hpp"
#include "DREAM/Equations/Fluid/DreicerRateTerm.hpp"
#include "DREAM/Equations/Fluid/ComptonRateTerm.hpp"
#include "DREAM/Equations/Fluid/KineticEquationTermIntegratedOverMomentum.hpp"
#include "DREAM/Equations/Fluid/MollerProductionRateTerm.hpp"
#include "DREAM/Equations/Fluid/LCFSLossRateTerm.hpp"
#include "DREAM/Equations/Kinetic/AvalancheSourceRP.hpp"
#include "DREAM/Equations/Kinetic/ComptonSource.hpp"
#include "DREAM/Equations/Kinetic/TritiumSource.hpp"
#include "DREAM/Equations/TransportPrescribed.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/NotImplementedException.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "FVM/Equation/IdentityTerm.hpp"
#include "FVM/Equation/TransientTerm.hpp"
#include "FVM/Equation/ConstantParameter.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalKineticKinetic.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalLoss.hpp"
#include "FVM/Grid/Grid.hpp"


using namespace DREAM;

#define MODULENAME "eqsys/n_re"


void SimulationGenerator::DefineOptions_n_re(
    Settings *s
) {
    s->DefineSetting(MODULENAME "/avalanche", "Model to use for secondary (avalanche) generation.", (int_t) OptionConstants::EQTERM_AVALANCHE_MODE_NEGLECT);
    s->DefineSetting(MODULENAME "/pCutAvalanche", "Minimum momentum to which the avalanche source is applied", (real_t) 0.0);
    s->DefineSetting(MODULENAME "/boltzmann/poloidal", "Gauss order per magnetic probability panel", (int_t)8);
    s->DefineSetting(MODULENAME "/boltzmann/pitch", "Gauss order per primary-pitch contact panel", (int_t)8);
    s->DefineSetting(MODULENAME "/boltzmann/scattering_resolution",
        "Minimum angular panels per radian before grading", (int_t)MollerScatteringGrid::DEFAULT_RESOLUTION);
    s->DefineSetting(MODULENAME "/boltzmann/nxi", "Legacy contact panel budget (0 disables)", (int_t)0);
    s->DefineSetting(MODULENAME "/boltzmann/cdf_nodes", "Number of nodes in the cumulative magnetic-field distribution", (int_t)257);
    s->DefineSetting(MODULENAME "/boltzmann/linear_pitch",
        "Reconstruct full Moller primary pitch linearly from cell averages", false);
    s->DefineSetting(MODULENAME "/boltzmann/model", "Model for the Boltzmann gain", (int_t)OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER);
    s->DefineSetting(MODULENAME "/boltzmann/p_re", "Minimum resolved primary momentum for Boltzmann RP, in units of m_e*c", (real_t)0);
    s->DefineSetting(MODULENAME "/dreicer", "Model to use for Dreicer generation.", (int_t)OptionConstants::EQTERM_DREICER_MODE_NONE);
    s->DefineSetting(MODULENAME "/Eceff", "Model to use for calculation of the effective critical field.", (int_t)OptionConstants::COLLQTY_ECEFF_MODE_FULL);
    s->DefineSetting(MODULENAME "/negative_re", "When in kinetic mode, properly account for runaways in both positive and negative pitch directions.", (bool)false);
    s->DefineSetting(MODULENAME "/extrapolateDreicer", "Extrapolation of the neural network for small electric fields", (bool)false);

    s->DefineSetting(MODULENAME "/adv_interp/r", "Type of interpolation method to use in r-component of advection term of kinetic equation.", (int_t)FVM::AdvectionInterpolationCoefficient::AD_INTERP_CENTRED);
    s->DefineSetting(MODULENAME "/adv_interp/r_jac", "Type of interpolation method to use in the jacobian of the r-component of advection term of kinetic equation.", (int_t)OptionConstants::AD_INTERP_JACOBIAN_LINEAR);
    s->DefineSetting(MODULENAME "/adv_interp/fluxlimiterdamping", "Underrelaxation parameter that may be needed to achieve convergence with flux limiter methods", (real_t) 1.0);

    DefineOptions_Transport(MODULENAME, s, false);

    s->DefineSetting(MODULENAME "/compton/mode", "Model to use for Compton seed generation.", (int_t) OptionConstants::EQTERM_COMPTON_MODE_NEGLECT);
    //s->DefineSetting(MODULENAME "/compton/flux", "Gamma ray photon flux (m^-2 s^-1).", (real_t) 0.0);
	DefineDataT(MODULENAME "/compton", s, "flux");
    s->DefineSetting(MODULENAME "/compton/gammaInt", "Integrated gamma flux spektrum", (real_t) 5.8844190260298);
    s->DefineSetting(MODULENAME "/compton/C1", "First gamma spectrum parameter", (real_t) 1.2);
    s->DefineSetting(MODULENAME "/compton/C2", "Second gamma spectrum parameter", (real_t) 0.8);
    s->DefineSetting(MODULENAME "/compton/C3", "Third gamma spectrum parameter", (real_t) 0.0);

    s->DefineSetting(MODULENAME "/tritium", "Model to use for tritium decay seed generation.", (int_t) OptionConstants::EQTERM_TRITIUM_MODE_NEGLECT);

    s->DefineSetting(MODULENAME "/hottail", "Model to use for hottail runaway generation.", (int_t) OptionConstants::EQTERM_HOTTAIL_MODE_DISABLED);
    
    s->DefineSetting(MODULENAME "/lcfs_loss", "Model to use for the LCFS loss.", (int_t) OptionConstants::EQTERM_LCFS_LOSS_MODE_DISABLED);

    // Prescribed initial profile
    DefineDataR(MODULENAME, s, "init");
    // Prescribed LCFS loss timescale
    DefineDataR(MODULENAME, s, "lcfs_t_loss");
    // Prescribed LCFS psi_p at plasma edge, t = 0
    s->DefineSetting(MODULENAME "/lcfs_user_input_psi", "Whether or not to use user prescribed psi_p at edge t = 0 for LCFS loss term (0 or 1).", (int_t) 0);
    s->DefineSetting(MODULENAME "/lcfs_psi_edge_t0", "Psi_p at plasma edge at t = 0, used for LCFS loss term.", (real_t) 0.0);

}

/**
 * The n_re equation and the explicit particle source must use the same
 * radial particle flux, including any flux limiter applied to n_re.
 */
void SimulationGenerator::SetAdvectionInterpolation_n_re(
    FVM::Operator *op, Settings *s, len_t id_n_re
) {
    op->SetAdvectionInterpolationMethod(
        static_cast<FVM::AdvectionInterpolationCoefficient::adv_interpolation>(s->GetInteger(MODULENAME "/adv_interp/r")),
        static_cast<OptionConstants::adv_jacobian_mode>(s->GetInteger(MODULENAME "/adv_interp/r_jac")),
        FVM::FLUXGRIDTYPE_RADIAL, id_n_re, s->GetReal(MODULENAME "/adv_interp/fluxlimiterdamping")
    );
}

/**
 * Construct the equation for the runaway electron density, 'n_re'.
 * It is given by the particle flux escaping the hot-tail grid, 
 * plus any other runaway sources that are enabled.
 */
void SimulationGenerator::ConstructEquation_n_re(
    EquationSystem *eqsys, Settings *s,
    struct OtherQuantityHandler::eqn_terms *oqty_terms,
    FVM::Operator *transport_fre
) {
    // Introduce negative runaway density?
    if (s->GetBool(MODULENAME "/negative_re"))
        ConstructEquation_n_re_neg(eqsys, s);

    FVM::Grid *fluidGrid = eqsys->GetFluidGrid();
    FVM::Grid *hottailGrid = eqsys->GetHotTailGrid();
    FVM::Grid *runawayGrid = eqsys->GetRunawayGrid();

    len_t id_n_re  = eqsys->GetUnknownID(OptionConstants::UQTY_N_RE);
    len_t id_n_tot = eqsys->GetUnknownID(OptionConstants::UQTY_N_TOT);
    len_t id_n_i   = eqsys->GetUnknownID(OptionConstants::UQTY_ION_SPECIES);

    // Add the transient term
    FVM::Operator *Op_nRE = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_n_tot = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_n_i = new FVM::Operator(fluidGrid);
    Op_nRE->AddTerm(new FVM::TransientTerm(fluidGrid, id_n_re));

    std::string desc_sources = ""; 

    // Add flux from hot tail grid
    if (hottailGrid) {
        FVM::Operator *Op_nRE_fHot = new FVM::Operator(fluidGrid);
        len_t id_f_hot = eqsys->GetUnknownID(OptionConstants::UQTY_F_HOT);

		// BOUNDARY CONDITION
        if (eqsys->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI)
            throw NotImplementedException(
                "Currently, the 'DensityFromBoundaryFlux' term only supports "
                "p/xi momentum grids. Hence, you should use a p/xi grid for the "
                "hot-tail distribution function."
            );

		// NOTE We assume that the flux appearing in the equation for 'f_hot'
		// only appears in the (f_hot, f_hot) part of the equation, i.e. in
		// the diagonal block.
		const FVM::Operator *Op = eqsys->GetEquation(id_f_hot)->GetOperator(id_f_hot);

		if (eqsys->HasRunawayGrid()) {
			len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
			// Influx from hot-tail grid (with runaway grid at higher p)
            FVM::BC::PXiExternalKineticKinetic *xkinkin = new FVM::BC::PXiExternalKineticKinetic(
				fluidGrid, eqsys->GetHotTailGrid(), eqsys->GetRunawayGrid(),
				Op, id_f_hot, id_f_re, FVM::BC::PXiExternalKineticKinetic::TYPE_DENSITY
			);

            oqty_terms->f_re_f_hot_flux = xkinkin;

			Op_nRE_fHot->AddBoundaryCondition(xkinkin);
		} else {
			// Influx from hot-tail grid (with "nothing" at higher p)
			enum FVM::BC::PXiExternalLoss::bc_type bc =
				(enum FVM::BC::PXiExternalLoss::bc_type)s->GetInteger("eqsys/f_hot/boundarycondition");
			FVM::BC::PXiExternalLoss *xloss = new FVM::BC::PXiExternalLoss(
				fluidGrid, Op, id_f_hot, hottailGrid,
				FVM::BC::PXiExternalLoss::BOUNDARY_FLUID, bc
			);
			oqty_terms->n_re_f_hot_flux = xloss;

			Op_nRE_fHot->AddBoundaryCondition(xloss);
		}
        desc_sources += " [flux from f_hot]";
        eqsys->SetOperator(id_n_re, id_f_hot, Op_nRE_fHot);
    }

    // Add source terms
    RunawaySourceTermHandler *rsth = ConstructRunawaySourceTermHandler(
        fluidGrid, hottailGrid, eqsys->GetRunawayGrid(), fluidGrid, eqsys->GetUnknownHandler(),
        eqsys->GetREFluid(), eqsys->GetIonHandler(), eqsys->GetAnalyticHottailDistribution(), oqty_terms, s
    );
	eqsys->AddRunawaySourceTermHandler(rsth);

    rsth->AddToOperators(Op_nRE, Op_n_tot, Op_n_i);
    desc_sources += rsth->GetDescription();

    const auto *kh = eqsys->GetMollerKernelHandler();
    auto *rp = kh ? kh->GetRP() : nullptr;
    if (rp) {
        // n_re includes f_re: count births on that grid as well as beyond
        // the outermost face. Hot-grid births enter n_re only through flux.
        auto *unknowns = eqsys->GetUnknownHandler();
        Op_n_tot->AddTerm(new RosenbluthPutvinskiBoltzmannTerm(
            fluidGrid, unknowns, rp, RosenbluthPutvinskiBoltzmann::RUNAWAY_DENSITY, -1.0));
        desc_sources += " + infinite-energy births";
    }
    if (kh && kh->HasReRe()) {
        // add the electrons created due to runaway-runaway knock-ons
        const real_t sourceSign = -1.0;
        const len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
        Op_n_tot->AddTerm(new MollerProductionRateTerm(
            fluidGrid, runawayGrid, runawayGrid,
            eqsys->GetUnknownHandler(), id_f_re,
            kh->EnergyReRe(), sourceSign
        ));
        desc_sources += " + internal avalanche";
    }

    // Add transport terms, if enabled
    bool hasTransport = ConstructTransportTerm(
        Op_nRE, MODULENAME, fluidGrid,
        OptionConstants::MOMENTUMGRID_TYPE_PXI,
        eqsys, s, false, false,
        &oqty_terms->n_re_advective_bc, &oqty_terms->n_re_diffusive_bc,
        oqty_terms
    );
    if(hasTransport) {
        // When 'f_re' is solved kinetically, the runaways must be
        // transported through 'f_re', and the transport of 'f_re' is added
        // to 'n_re' automatically (below). Transport of 'n_re' itself would
        // move the runaway density but not 'f_re' and the runaway current,
        // and 'n_re' would no longer be the density of 'f_re'.
        const bool kineticRE = eqsys->HasRunawayGrid() &&
            (enum OptionConstants::uqty_distribution_mode)s->GetInteger("eqsys/f_re/mode")
                != OptionConstants::UQTY_DISTRIBUTION_MODE_PRESCRIBED;
        if (kineticRE)
            throw SettingsException(
                "n_re: Transport is set for 'n_re' while 'f_re' is solved "
                "kinetically. Set the transport for 'f_re' instead; the "
                "corresponding transport of 'n_re' is then added automatically."
            );

        desc_sources += " + transport";

        SetAdvectionInterpolation_n_re(Op_nRE, s, id_n_re);
    // Account for transport of f_re...
    } else if (transport_fre != nullptr) {
        len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
        FVM::Operator *Op_fRE = new FVM::Operator(fluidGrid);
        Op_fRE->AddTerm(
            new KineticEquationTermIntegratedOverMomentum(
                fluidGrid, runawayGrid, transport_fre, id_f_re,
                eqsys->GetUnknownHandler()
            )
        );

        desc_sources += " - f_re transport";
        eqsys->SetOperator(id_n_re, id_f_re, Op_fRE);

        // The explicit S_particle (constructed together with f_hot, before
        // f_re) must also account for the runaways transported with f_re
        if (HasExplicitParticleSource(eqsys, s)) {
            const len_t id_Sp = eqsys->GetUnknownID(OptionConstants::UQTY_S_PARTICLE);
            FVM::Operator *Op_Sp_fRE = new FVM::Operator(fluidGrid);
            Op_Sp_fRE->AddTerm(
                new KineticEquationTermIntegratedOverMomentum(
                    fluidGrid, runawayGrid,
                    ConstructTransportOperator_f(
                        s, "eqsys/f_re", eqsys, id_f_re, runawayGrid,
                        eqsys->GetRunawayGridType()
                    ),
                    id_f_re, eqsys->GetUnknownHandler()
                )
            );

            const std::string desc_Sp = eqsys->GetEquation(id_Sp)->GetDescription() + " - f_re transport";
            eqsys->SetOperator(id_Sp, id_f_re, Op_Sp_fRE, desc_Sp);
        }
    }

    if (!desc_sources.compare(""))
        desc_sources = "0";

    eqsys->SetOperator(id_n_re, id_n_re,  Op_nRE, "dn_re/dt =" + desc_sources);
    eqsys->SetOperator(id_n_re, id_n_tot, Op_n_tot);
    eqsys->SetOperator(id_n_re, id_n_i,   Op_n_i);

    /**
     * Load initial runaway electron density profile.
     * If the input profile is not explicitly set, then 'SetInitialValue()' is
     * called with a null-pointer which results in n_re=0 at t=0
     */
    real_t *n_re_init = LoadDataR(MODULENAME, fluidGrid->GetRadialGrid(), s, "init");
    
    enum OptionConstants::uqty_f_re_inittype inittype =
        (enum OptionConstants::uqty_f_re_inittype)s->GetInteger("eqsys/f_re/inittype");
    
    if (inittype == OptionConstants::UQTY_F_RE_INIT_PRESCRIBED){
        for (len_t ir = 0; ir < fluidGrid->GetRadialGrid()->GetNr(); ir++) 
            if (n_re_init[ir] > 0.) {
                DREAM::IO::PrintWarning(
                    DREAM::IO::WARNING_INCONSISTENT_RE_TRANSPORT,
                    "Inconsistent initialization of the RE population. You can not "
                    "prescribe the initial profiles of both 'n_re' and 'f_re'. "
                    "When the initial profile of 'f_re' is prescribed, the runaway "
                    "density is set automatically."
                );
                break;
            }
        len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
        RunawayFluid *REFluid = eqsys->GetREFluid();
        eqsys->initializer->AddRule(
            id_n_re,
            EqsysInitializer::INITRULE_EVAL_FUNCTION,
            [id_f_re,REFluid](FVM::UnknownQuantityHandler *unknowns, real_t *ninit){
                const real_t *f_re = unknowns->GetUnknownData(OptionConstants::UQTY_F_RE);
                FVM::Grid *runawayGrid = unknowns->GetUnknown(id_f_re)->GetGrid();
                const len_t nr = runawayGrid->GetNr();
                for (len_t ir = 0, offset = 0; ir < nr; ir++) {
                    FVM::MomentumGrid *mg = runawayGrid->GetMomentumGrid(ir);
                    const len_t np1 = mg->GetNp1();
                    const len_t np2 = mg->GetNp2();
                    real_t dp, dxi;
                    real_t VpVol = runawayGrid->GetVpVol(ir);
                    ninit[ir] = 0;
                    for (len_t j = 0; j < np2; j++) {
                        for (len_t i = 0; i < np1; i++) {
                            dp = mg->GetDp1(i);
                            dxi = mg->GetDp2(j);
                            real_t Vp = runawayGrid->GetVp(ir, i, j);
                            ninit[ir] += f_re[offset + j*np1 + i] * Vp/VpVol * dp * dxi;
                        }
                    }
                    offset += np1*np2;
                }
            },
            // Dependencies
            id_f_re
        );
    } else {
        eqsys->SetInitialValue(id_n_re, n_re_init);
    }
    delete [] n_re_init;
}

void SimulationGenerator::ConstructEquation_n_re_neg(
    EquationSystem *eqsys, Settings*
) {
    FVM::Grid *fluidGrid = eqsys->GetFluidGrid();
    FVM::Grid *runawayGrid = eqsys->GetRunawayGrid();
    
    if (runawayGrid == nullptr)
        throw SettingsException(
            "n_re: Density of negative runaways requires the runaway kinetic grid to be used."
        );

    const len_t id_f_re = eqsys->GetUnknownID(OptionConstants::UQTY_F_RE);
    const len_t id_nre_neg = eqsys->GetUnknownID(OptionConstants::UQTY_N_RE_NEG);
    
    FVM::Operator *Op_nREn     = new FVM::Operator(fluidGrid);
    FVM::Operator *Op_nREn_fre = new FVM::Operator(fluidGrid);

    Op_nREn->AddTerm(new FVM::IdentityTerm(fluidGrid, -1.0));
    Op_nREn_fre->AddTerm(
        new DensityFromDistributionFunction(
            fluidGrid, runawayGrid, id_nre_neg, id_f_re,
            eqsys->GetUnknownHandler(), 0,
            FVM::MomentQuantity::P_THRESHOLD_MODE_MIN_MC,
            FVM::MomentQuantity::XI_MODE_NEG    // only integrate over negative xi
        )
    );
    eqsys->SetOperator(id_nre_neg, id_nre_neg, Op_nREn);
    eqsys->SetOperator(id_nre_neg, id_f_re, Op_nREn_fre, "integral(f_re, xi0<0)");

    // Initialize n_re_neg to zero
    eqsys->SetInitialValue(id_nre_neg, nullptr);
}

