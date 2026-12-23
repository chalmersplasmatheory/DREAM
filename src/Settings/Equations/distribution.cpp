/**
 * General initialization of distribution functions.
 */

#include <string>
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "DREAM/EquationSystem.hpp"
#include "DREAM/Equations/Kinetic/BCIsotropicSourcePXi.hpp"
#include "DREAM/Equations/Kinetic/ElectricFieldTerm.hpp"
#include "DREAM/Equations/Kinetic/ElectricFieldDiffusionTerm.hpp"
#include "DREAM/Equations/Kinetic/EnergyDiffusionTerm.hpp"
#include "DREAM/Equations/Kinetic/PitchScatterTerm.hpp"
#include "DREAM/Equations/Kinetic/PrescribedKineticParameter.hpp"
#include "DREAM/Equations/Kinetic/RipplePitchScattering.hpp"
#include "DREAM/Equations/Kinetic/SlowingDownTerm.hpp"
#include "DREAM/Equations/Kinetic/SynchrotronTerm.hpp"
#include "DREAM/Equations/Kinetic/TimeVaryingBTerm.hpp"
#include "DREAM/Equations/Kinetic/WhistlerDispersion.hpp"
#include "DREAM/Equations/Kinetic/ResonanceSolver.hpp"
#include "DREAM/Equations/Kinetic/WaveParticleCoupling.hpp"
#include "DREAM/Equations/Kinetic/QuasilinearDiffusionTerm.hpp"
#include "DREAM/Equations/Kinetic/QuasilinearDiffusionBuilder.hpp"
#include "DREAM/Settings/WaveSpectrum.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalKineticKinetic.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalLoss.hpp"
#include "FVM/Equation/BoundaryConditions/PXiInternalTrapping.hpp"
#include "FVM/Equation/BoundaryConditions/PInternalBoundaryCondition.hpp"
#include "FVM/Equation/BoundaryConditions/XiInternalBoundaryCondition.hpp"
#include "FVM/Equation/Operator.hpp"
#include "FVM/Equation/TransientTerm.hpp"
#include "FVM/Interpolator1D.hpp"
#include "FVM/Interpolator3D.hpp"


using namespace DREAM;
using namespace std;


/**
 * Define options which are present for any distribution function.
 *
 * s:   Settings object to define settings in.
 * mod: Name of module to define settings for.
 */
void SimulationGenerator::DefineOptions_f_general(Settings *s, const string& mod) {
    // External boundary condition
    s->DefineSetting(mod + "/boundarycondition", "Type of boundary condition to use at pMax.", (int_t)FVM::BC::PXiExternalLoss::BC_PHI_CONST);

    // Flux limiter settings
    s->DefineSetting(mod + "/adv_interp/r", "Type of interpolation method to use in r-component of advection term of kinetic equation.", (int_t)FVM::AdvectionInterpolationCoefficient::AD_INTERP_CENTRED);
    s->DefineSetting(mod + "/adv_interp/r_jac", "Type of interpolation method to use in the jacobian of the r-component of advection term of kinetic equation.", (int_t)OptionConstants::AD_INTERP_JACOBIAN_LINEAR);
    s->DefineSetting(mod + "/adv_interp/p1", "Type of interpolation method to use in p1-component of advection term of kinetic equation.", (int_t)FVM::AdvectionInterpolationCoefficient::AD_INTERP_CENTRED);
    s->DefineSetting(mod + "/adv_interp/p1_jac", "Type of interpolation method to use in the jacobian of the p1-component of advection term of kinetic equation.", (int_t)OptionConstants::AD_INTERP_JACOBIAN_LINEAR);
    s->DefineSetting(mod + "/adv_interp/p2", "Type of interpolation method to use in p2-component of advection term of kinetic equation.", (int_t)FVM::AdvectionInterpolationCoefficient::AD_INTERP_CENTRED);
    s->DefineSetting(mod + "/adv_interp/p2_jac", "Type of interpolation method to use in the jacobian of the p2-component of advection term of kinetic equation.", (int_t)OptionConstants::AD_INTERP_JACOBIAN_LINEAR);
    s->DefineSetting(mod + "/adv_interp/fluxlimiterdamping", "Underrelaxation parameter that may be needed to achieve convergence with flux limiter methods", (real_t) 1.0);

    s->DefineSetting(mod + "/ripplemode", "Enables/disables pitch scattering due to the magnetic ripple", (int_t)OptionConstants::EQTERM_RIPPLE_MODE_NEGLECT);
    s->DefineSetting(mod + "/synchrotronmode", "Enables/disables synchrotron losses on the distribution function", (int_t)OptionConstants::EQTERM_SYNCHROTRON_MODE_NEGLECT);
	s->DefineSetting(mod + "/timevaryingbmode", "Enables/disabled the adiabatic compression force caused by a time varying magnetic field strength", (int_t)OptionConstants::EQTERM_TIMEVARYINGB_MODE_NEGLECT);

    // Quasilinear diffusion from external waves
    s->DefineSetting(mod + "/quasilinearmode", "Enables/disables quasilinear diffusion from external waves", (int_t)OptionConstants::QL_DIFFUSION_MODE_NEGLECT);
    s->DefineSetting(mod + "/quasilinear/density", "Electron density [m^-3]", (real_t)5e18);
    s->DefineSetting(mod + "/quasilinear/amplitude", "Wave amplitude (normalized to n_e m_e c^2)", (real_t)1e-10);
    // Periodic wave injection parameters (QUADRE-style)
    s->DefineSetting(mod + "/quasilinear/start_inject_time", "Time to start wave injection (seconds, -1 means immediate)", (real_t)-1.0);
    s->DefineSetting(mod + "/quasilinear/inject_cycle_duration", "Duration of one injection cycle (seconds, 0 means continuous)", (real_t)0.0);
    s->DefineSetting(mod + "/quasilinear/ramp_time", "Ramp-up time for amplitude at start of each ON cycle (seconds, 0 = immediate)", (real_t)0.0);
    s->DefineSetting(mod + "/quasilinear/spectrum_type", "Type of wave spectrum", (int_t)OptionConstants::WAVE_SPECTRUM_UNIFORM);
    s->DefineSetting(mod + "/quasilinear/num_k", "Number of wavenumber grid points", (int_t)100);
    s->DefineSetting(mod + "/quasilinear/num_ktheta", "Number of angle grid points", (int_t)20);
    s->DefineSetting(mod + "/quasilinear/k_min", "Minimum wavenumber (m^-1)", (real_t)35.0);
    s->DefineSetting(mod + "/quasilinear/k_max", "Maximum wavenumber (m^-1)", (real_t)45.0);
    s->DefineSetting(mod + "/quasilinear/ktheta_min", "Minimum angle (rad)", (real_t)0.1);
    s->DefineSetting(mod + "/quasilinear/ktheta_max", "Maximum angle (rad)", (real_t)0.3);
    s->DefineSetting(mod + "/quasilinear/harmonic_mode", "Resonance harmonic mode", (int_t)OptionConstants::QL_HARMONIC_N_MINUS_1);
    s->DefineSetting(mod + "/quasilinear/use_simple_dispersion", "Use simplified whistler dispersion (ω = k|k_∥| * w) instead of full PDRF (0=no, 1=yes)", (int_t)1);
    s->DefineSetting(mod + "/quasilinear/kpar_scaling", "Scale the parallel wavenumber with the local magnetic field (k_parallel*R = const, spectrum given at B=B0): 0=no, 1=yes", (int_t)1);

    // Wave-spectrum parametrization:
    //   1 = legacy (k, theta_k) grid, each mode's omega follows the local dispersion
    //   2 = physical (omega, k_parallel) grid: the antenna frequency is FIXED,
    //       k_parallel follows the toroidal mode number (k_par ~ B) and
    //       k_perp is obtained from the local cold-plasma dispersion relation
    s->DefineSetting(mod + "/quasilinear/parametrization", "Wave-spectrum parametrization: 1=(k,theta_k) legacy, 2=(omega,k_parallel) physical", (int_t)1);
    s->DefineSetting(mod + "/quasilinear/frequency_min", "Lower edge of the injected frequency band [Hz] (parametrization=2)", (real_t)466e6);
    s->DefineSetting(mod + "/quasilinear/frequency_max", "Upper edge of the injected frequency band [Hz] (parametrization=2)", (real_t)486e6);
    s->DefineSetting(mod + "/quasilinear/num_omega", "Number of frequencies across the band (parametrization=2)", (int_t)20);
    s->DefineSetting(mod + "/quasilinear/kpar_min", "Minimum parallel wavenumber at the reference field [m^-1] (parametrization=2)", (real_t)-41.66);
    s->DefineSetting(mod + "/quasilinear/kpar_max", "Maximum parallel wavenumber at the reference field [m^-1] (parametrization=2)", (real_t)-35.40);
    s->DefineSetting(mod + "/quasilinear/num_kpar", "Number of parallel wavenumbers (parametrization=2)", (int_t)40);
    s->DefineSetting(mod + "/quasilinear/reference_B", "Magnetic field at which the antenna spectrum is specified [T] (0 = radialgrid/B0)", (real_t)0.0);
    s->DefineSetting(mod + "/quasilinear/reference_density", "Electron density at which the antenna spectrum is specified [m^-3] (0 = quasilinear/density)", (real_t)0.0);
    s->DefineSetting(mod + "/quasilinear/num_psi", "Number of psi=B/Bmin points in the per-surface wave-vector table (parametrization=2)", (int_t)96);
    s->DefineSetting(mod + "/quasilinear/apply_parallel_cutoff", "Zero the coefficients beyond the parallel cutoff of the whistler branch (parametrization=2): 0=no, 1=yes", (int_t)1);
    s->DefineSetting(mod + "/quasilinear/spectrum_dump_file", "If non-empty, write the local wave-vector table (k_par,k_perp,k,theta,omega,weight) to this CSV file", (const std::string&)"");

    s->DefineSetting(mod + "/mode", "Which model to use for distribution (analytical function or numerical resolved on kinetic grid)", (int_t) OptionConstants::UQTY_DISTRIBUTION_MODE_NUMERICAL);

    // Initial distribution
    DefineDataR(mod, s, "n0");
    DefineDataR(mod, s, "T0");
    DefineDataR2P(mod, s, "init");

    // Kinetic transport model
    DefineOptions_Transport(mod, s, true);

	// Prescribed distribution
	DefineDataTR2P(mod, s, "f_prescribed");

    // Approximate jacobian settings
    s->DefineSetting(mod + "/fullIonJacobian", "Enables/disables the ion jacobian.", (bool) true);
}

/**
 * Construct a separate operator containing only the radial transport of
 * the distribution function 'id_f', with the same radial interpolation as
 * in its kinetic equation. Such an operator is integrated over momentum
 * (with 'KineticEquationTermIntegratedOverMomentum', which takes ownership
 * of it) to add the transport to fluid equations. Returns 'nullptr' if
 * the distribution function has no radial transport.
 *
 * s:        Object to load settings from.
 * mod:      Name of module to load settings from.
 * eqsys:    Equation system of the simulation.
 * id_f:     ID in the eqsys of the distribution function.
 * grid:     Grid on which the distribution function lives.
 * gridtype: Momentum coordinates used for the grid.
 */
FVM::Operator *SimulationGenerator::ConstructTransportOperator_f(
    Settings *s, const string& mod, EquationSystem *eqsys, len_t id_f,
    FVM::Grid *grid, enum OptionConstants::momentumgrid_type gridtype
) {
    FVM::Operator *transport = new FVM::Operator(grid);
    bool hasTransport = ConstructTransportTerm(
        transport, mod, grid,
        gridtype, eqsys,
        s, true, false
    );

    if (!hasTransport) {
        delete transport;
        return nullptr;
    }

    transport->SetAdvectionInterpolationMethod(
        (enum FVM::AdvectionInterpolationCoefficient::adv_interpolation)s->GetInteger(mod + "/adv_interp/r"),
        (OptionConstants::adv_jacobian_mode)s->GetInteger(mod + "/adv_interp/r_jac"),
        FVM::FLUXGRIDTYPE_RADIAL, id_f,
        (real_t)s->GetReal(mod + "/adv_interp/fluxlimiterdamping")
    );

    return transport;
}

/**
 * Construct the equation for a general distribution function.
 *
 * s:                 Object to load settings from.
 * mod:               Name of module to load settings from.
 * eqsys:             Equation system of the simulation.
 * id_f:              ID in the eqsys of the distribution function to construct equation for.
 * grid:              Grid on which the distribution function lives.
 * gridtype:          Momentum coordinates used for the grid.
 * cqty:              Collision quantity handler to use for the kinetic equation.
 * addExternalBC:     If true, includes a regular external boundary condition on f.
 * addInternalBC:     If true, includes a regular internal boundary condition on f.
 * transport:         Alternative operator to use for adding radial transport to.
 * advective_bc:      Pointer to an object in which to store the advective transport boundary condition (if enabled).
 * diffusive_bc:      Pointer to an object in which to store the diffusive transport boundary condition (if enabled).
 * ripple_Dxx:        Pointer to an object in which to store the ripple pitch scattering term (if enabled).
 * rescaleMaxwellian: If true, rescales the initial distribution function so that it is consistent with the initial density.
 */
FVM::Operator *SimulationGenerator::ConstructEquation_f_general(
    Settings *s, const string& mod, EquationSystem *eqsys,
    len_t id_f, FVM::Grid *grid, enum OptionConstants::momentumgrid_type gridtype,
    CollisionQuantityHandler *cqty, bool addExternalBC, bool addInternalBC,
    FVM::Operator **transport,
    TransportAdvectiveBC **advective_bc, TransportDiffusiveBC **diffusive_bc,
    RipplePitchScattering **ripple_Dxx, SynchrotronTerm **synchrotron,
	TimeVaryingBTerm **timevaryingb, QuasilinearDiffusionTerm **quasilinear, bool rescaleMaxwellian
) {
    FVM::Operator *eqn = new FVM::Operator(grid);

    // Add transient term
    eqn->AddTerm(new FVM::TransientTerm(grid, id_f));

    bool withFullIonJacobian = (bool) s->GetBool(mod + "/fullIonJacobian");

    string desc;
    bool isReducedEquation = 
        (gridtype == OptionConstants::MOMENTUMGRID_TYPE_PXI &&
        grid->GetMomentumGrid(0)->GetNp2() == 1);
    // Determine whether electric field acceleration should be
    // modelled with an advection or a diffusion term
    //
    // XXX Here we assume that all momentum grids have
    // the same grid points
    if (isReducedEquation) {        
        desc = "Reduced kinetic equation";

        eqn->AddTerm(new ElectricFieldDiffusionTerm(
            grid, cqty, eqsys->GetUnknownHandler(), withFullIonJacobian
        ));

    } else {
        desc = "3D kinetic equation";

        // Electric field term
        eqn->AddTerm(new ElectricFieldTerm(
            grid, eqsys->GetUnknownHandler(), gridtype
        ));

        // Pitch scattering term
        eqn->AddTerm(new PitchScatterTerm(
            grid, cqty, gridtype,
            eqsys->GetUnknownHandler(),
            withFullIonJacobian
        ));
        
        // Add ripple effects?
        if ((*ripple_Dxx = ConstructEquation_f_ripple(s, mod, grid, gridtype)) != nullptr)
            eqn->AddTerm(*ripple_Dxx);

		// Add pitch angle advection due to time-varying B?
		if ((*timevaryingb = ConstructEquation_f_timevaryingb(s, mod, grid)) != nullptr)
			eqn->AddTerm(*timevaryingb);

        // Add trapping boundary condition which mirrors the solution in the trapping region.
        // Only affects the dynamics in inhomogeneous magnetic fields.
        if(grid->HasTrapped())
            eqn->AddBoundaryCondition(new FVM::BC::PXiInternalTrapping(grid, eqn));
    }

    // ALWAYS PRESENT
    // Slowing down term
    eqn->AddTerm(new SlowingDownTerm(
        grid, cqty, gridtype, 
        eqsys->GetUnknownHandler(),
        withFullIonJacobian
    ));

    // Energy diffusion
    eqn->AddTerm(new EnergyDiffusionTerm(
        grid, cqty, gridtype,
        eqsys->GetUnknownHandler(),
        withFullIonJacobian
    ));

    // Synchrotron losses
    enum OptionConstants::eqterm_synchrotron_mode synchmode =
        (enum OptionConstants::eqterm_synchrotron_mode)s->GetInteger(mod + "/synchrotronmode");
    if (synchmode == OptionConstants::EQTERM_SYNCHROTRON_MODE_INCLUDE) {
		*synchrotron = new SynchrotronTerm(grid, gridtype);
        eqn->AddTerm(*synchrotron);
	}

    // Quasilinear diffusion from external waves
    if ((*quasilinear = ConstructQuasilinearDiffusionTerm(s, mod, grid)) != nullptr)
        eqn->AddTerm(*quasilinear);

    // Add transport term
    bool hasTransport = ConstructTransportTerm(
        eqn, mod, grid,
        gridtype, eqsys,
        s, true, false, advective_bc, diffusive_bc
    );

    // If a separate 'transport' operator is desired, repeat
    // for that operator...
    if (hasTransport && transport != nullptr)
        *transport = ConstructTransportOperator_f(s, mod, eqsys, id_f, grid, gridtype);

    // EXTERNAL BOUNDARY CONDITIONS
    // Lose particles to n_re?
	if (addExternalBC) {
		enum FVM::BC::PXiExternalLoss::bc_type bc =
			(enum FVM::BC::PXiExternalLoss::bc_type)s->GetInteger(mod + "/boundarycondition");

		eqn->AddBoundaryCondition(new FVM::BC::PXiExternalLoss(
			grid, eqn, id_f, nullptr,
			FVM::BC::PXiExternalLoss::BOUNDARY_KINETIC, bc
		));
	}

    // Set interpolation scheme for advection term
    enum FVM::AdvectionInterpolationCoefficient::adv_interpolation adv_interp_r =
			(enum FVM::AdvectionInterpolationCoefficient::adv_interpolation)s->GetInteger(mod + "/adv_interp/r");
    OptionConstants::adv_jacobian_mode adv_jac_mode_r = 
            (OptionConstants::adv_jacobian_mode)s->GetInteger(mod + "/adv_interp/r_jac");
    enum FVM::AdvectionInterpolationCoefficient::adv_interpolation adv_interp_p1 =
			(enum FVM::AdvectionInterpolationCoefficient::adv_interpolation)s->GetInteger(mod + "/adv_interp/p1");
    OptionConstants::adv_jacobian_mode adv_jac_mode_p1 = 
            (OptionConstants::adv_jacobian_mode)s->GetInteger(mod + "/adv_interp/p1_jac");
    enum FVM::AdvectionInterpolationCoefficient::adv_interpolation adv_interp_p2 =
			(enum FVM::AdvectionInterpolationCoefficient::adv_interpolation)s->GetInteger(mod + "/adv_interp/p2");
    OptionConstants::adv_jacobian_mode adv_jac_mode_p2 = 
            (OptionConstants::adv_jacobian_mode)s->GetInteger(mod + "/adv_interp/p2_jac");
    real_t fluxLimiterDamping = (real_t)s->GetReal(mod + "/adv_interp/fluxlimiterdamping");
    eqn->SetAdvectionInterpolationMethod(
        adv_interp_r,  adv_jac_mode_r,  FVM::FLUXGRIDTYPE_RADIAL, 
        id_f, fluxLimiterDamping
    );
    eqn->SetAdvectionInterpolationMethod(
        adv_interp_p1, adv_jac_mode_p1, FVM::FLUXGRIDTYPE_P1, 
        id_f, fluxLimiterDamping
    );
    eqn->SetAdvectionInterpolationMethod(
        adv_interp_p2, adv_jac_mode_p2, FVM::FLUXGRIDTYPE_P2, 
        id_f, fluxLimiterDamping
    );

    // Set lower boundary condition to 'mirrored' so that interpolation coefficients can set
    // boundary condition at p=0
    if (addInternalBC)
        eqn->SetAdvectionBoundaryConditions(FVM::FLUXGRIDTYPE_P1, FVM::AdvectionInterpolationCoefficient::AD_BC_MIRRORED, FVM::AdvectionInterpolationCoefficient::AD_BC_DIRICHLET);

    eqsys->SetOperator(id_f, id_f, eqn, desc);


    // Set initial value of distribution
    //   First, we check whether the distribution has been specified numerically.
    //   If it hasn't, we prescribe a Maxwellian with the correct temperature.
    len_t nx[3];
    if (s->GetRealArray(mod + "/init/x", 3, nx, false) != nullptr) {
        FVM::Interpolator3D *interp = LoadDataR2P(mod, s, "init");
        enum FVM::Interpolator3D::momentumgrid_type momtype = GetInterp3DMomentumGridType(gridtype);
        const real_t *init = interp->Eval(grid, momtype);

        eqsys->SetInitialValue(id_f, init);

        delete [] init;
        delete interp;
    } else {
        real_t *n0 = LoadDataR(mod, grid->GetRadialGrid(), s, "n0");
        real_t *T0 = LoadDataR(mod, grid->GetRadialGrid(), s, "T0");

        ConstructEquation_f_maxwellian(id_f, eqsys, grid, n0, T0, rescaleMaxwellian);

		// Solving the steady-state FP equation in this way
		// does not appear to work...
		/*eqsys->initializer->AddRule(
			OptionConstants::UQTY_F_HOT,	// TODO: Could also be F_RE...
			EqsysInitializer::INITRULE_STEADY_STATE_SOLVE,
			nullptr,
			id_E_field
		);*/

		if (HasInitialJtot(eqsys, s) && !isReducedEquation)
			throw SettingsException(
				"distribution: Cannot prescribe an initial plasma current when running in kinetic mode."
			);

        delete [] T0;
        delete [] n0;
    }

    return eqn;
}

/**
 * Construct and add the magnetic ripple pitch scattering
 * term (if enabled).
 */
RipplePitchScattering *SimulationGenerator::ConstructEquation_f_ripple(
    Settings *s, const std::string& mod, FVM::Grid *grid,
    enum OptionConstants::momentumgrid_type mgtype
) {
    enum OptionConstants::eqterm_ripple_mode rmode =
        (enum OptionConstants::eqterm_ripple_mode)s->GetInteger(mod + "/ripplemode");

    if (rmode == OptionConstants::EQTERM_RIPPLE_MODE_NEGLECT)
        return nullptr;

    len_t ncoils = s->GetInteger("radialgrid/ripple/ncoils");
    real_t deltaCoils = s->GetReal("radialgrid/ripple/deltacoils");

    if (ncoils == 0 && deltaCoils == 0)
        return nullptr;

    // Load in ripple
    len_t nModes_m, nModes_n;
    const int_t *m    = s->GetIntegerArray("radialgrid/ripple/m", 1, &nModes_m);
    const int_t *n    = s->GetIntegerArray("radialgrid/ripple/n", 1, &nModes_n);

    if (m == nullptr || n == nullptr)
        throw SettingsException("%s: Both 'm' and 'n' must be set.", mod.c_str());

    MultiInterpolator1D *dB_B = LoadDataIonRT("radialgrid", grid->GetRadialGrid(), s, nModes_m, "ripple");

    RipplePitchScattering *rps;
    if (ncoils > 0)
        rps = new RipplePitchScattering(
            grid, rmode, mgtype, (len_t)ncoils, nModes_m, m, n, dB_B
        );
    else
        rps = new RipplePitchScattering(
            grid, rmode, mgtype, (real_t)deltaCoils, nModes_m, m, n, dB_B
        );

    return rps;
}

/**
 * Construct an equation term for the time-varying magnetic field.
 */
TimeVaryingBTerm *SimulationGenerator::ConstructEquation_f_timevaryingb(
    Settings *s, const std::string& mod, FVM::Grid *grid
) {
	enum OptionConstants::eqterm_timevaryingb_mode bmode =
		(enum OptionConstants::eqterm_timevaryingb_mode)s->GetInteger(mod + "/timevaryingbmode");
	
	if (bmode == OptionConstants::EQTERM_TIMEVARYINGB_MODE_NEGLECT)
		return nullptr;
	
	FVM::Interpolator1D *dlnB0dt = LoadDataT("radialgrid", s, "dlnB0dt");
	TimeVaryingBTerm *tvbt = new TimeVaryingBTerm(grid, dlnB0dt);

	return tvbt;
}

/**
 * Construct an equation for f where it is prescribed in time.
 */
void SimulationGenerator::ConstructEquation_f_prescribed(
	const len_t id_f, EquationSystem *eqsys, FVM::Grid *grid,
	Settings *s, const std::string& mod
) {
	FVM::Operator *op = new FVM::Operator(grid);

	struct dream_4d_data *data = LoadDataTR2P(
		mod, s, "f_prescribed"
	);

	op->AddTerm(new PrescribedKineticParameter(grid, data));
    eqsys->SetOperator(id_f, id_f, op, "Prescribed");
}

/**
 * Initializes the electron distribution function as a
 * Maxwellian with the specified temperature and density
 * profiles.
 *
 * n0: Initial density profile of electrons.
 * T0: Initial temperature profile of electrons.
 */
void SimulationGenerator::ConstructEquation_f_maxwellian(
    len_t id_f, EquationSystem *eqsys, FVM::Grid *grid,
    const real_t *n0, const real_t *T0, bool rescaleMaxwellian
) {
    const len_t nr = grid->GetNr();
    real_t *init = new real_t[grid->GetNCells()];

    // Construct Maxwellian
    len_t offset = 0;
    for (len_t ir = 0; ir < nr; ir++) {
        const len_t np1 = grid->GetMomentumGrid(ir)->GetNp1();
        const len_t np2 = grid->GetMomentumGrid(ir)->GetNp2();
        const real_t *pvec = grid->GetMomentumGrid(ir)->GetP();

        // Define distribution offset vector
        real_t *f = init + offset;
        for (len_t j = 0; j < np2; j++) 
            for (len_t i = 0; i < np1; i++) {
                const real_t p = pvec[j*np1+i];
                f[j*np1 + i] = Constants::RelativisticMaxwellian(p, n0[ir], T0[ir]);
            }

        // f(p=0) = 0, this indicates that the momentum grid resolution
        // is way too low.
        if (f[0] == 0)
            DREAM::IO::PrintWarning(
                DREAM::IO::WARNING_P_UNDERRESOLVED,
                "The momentum grid resolution is so low that the initial "
                "Maxwellian cannot be accurately represented on the grid. "
                "The number of p grid points should be increased (or perhaps "
                "pMax could be decreased?)."
            );
    
        // Rescale initial distribution so that it integrates numerically exactly to n0
        if(rescaleMaxwellian){
            real_t normalizationFactor = n0[ir]/grid->IntegralMomentumAtRadius(ir,f);
            for (len_t i = 0; i < np1*np2; i++)
                f[i] *=  normalizationFactor;
        }
        offset += np1*np2;
    }
    eqsys->SetInitialValue(id_f, init);

    delete [] init;
}

