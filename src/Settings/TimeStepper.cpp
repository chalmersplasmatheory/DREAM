/**
 * Construct a time stepper object.
 */

#include <cmath>
#include "DREAM/Constants.hpp"
#include "DREAM/EquationSystem.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "DREAM/TimeStepper/TimeStepper.hpp"
#include "DREAM/TimeStepper/TimeStepperAdaptive.hpp"
#include "DREAM/TimeStepper/TimeStepperConstant.hpp"
#include "DREAM/TimeStepper/TimeStepperIonization.hpp"
#include "DREAM/TimeStepper/TimeStepperPrescribed.hpp"
#include "FVM/UnknownQuantityHandler.hpp"


using namespace DREAM;
using namespace std;


#define MODULENAME "timestep"


/**
 * Define options for the time stepper.
 *
 * s: Settings object to define settings in.
 */
void SimulationGenerator::DefineOptions_TimeStepper(Settings *s) {
    s->DefineSetting(MODULENAME "/accept", "Adaptive time stepper: solution kept after a checked step (1 = full step, 2 = two half steps, 3 = extrapolated)", (int_t)OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_EXTRAPOLATED);
	s->DefineSetting(MODULENAME "/automaticstep", "Step length for the automatic determination of the time step in the ionization time stepper.", (real_t)1e-12);
    s->DefineSetting(MODULENAME "/checkevery", "Check the error every N'th step (0 = check error after _every_ time step)", (int_t)0);
    s->DefineSetting(MODULENAME "/constantstep", "Override the adaptive stepper and force a constant time step (DEBUG OPTION)", (bool)false);
    s->DefineSetting(MODULENAME "/dt", "Length of each time step", (real_t)0.0);
	s->DefineSetting(MODULENAME "/dtmax", "Maximum allowed time step for the adaptive and ionization time steppers (0 = no limit).", (real_t)0);
	s->DefineSetting(MODULENAME "/dtmin", "Minimum allowed time step for the adaptive time stepper (0 = no limit). The simulation is aborted if a step of this length fails.", (real_t)0);
	s->DefineSetting(MODULENAME "/minsavedt", "Minimum time required to elapse between time steps to save in the adaptive and ionization time steppers (0 = save every step).", (real_t)0);
    s->DefineSetting(MODULENAME "/nsavesteps", "Number of time steps to save to output (downsampling)", (int_t)0);
    s->DefineSetting(MODULENAME "/nt", "Number of time steps to take", (int_t)0);
	s->DefineSetting(MODULENAME "/saveinfo", "Adaptive time stepper: if true, saves the time step, outcome, largest error and the limiting quantity of every interval to the output.", (bool)true);
	s->DefineSetting(MODULENAME "/safetyfactor", "Safety factor to use when automatically determining the baseline timestep for the adaptive ionization time stepper.", (real_t)50);
    s->DefineSetting(MODULENAME "/tmax", "Maximum simulation time", (real_t)0.0);
	s->DefineSetting(MODULENAME "/alpha", "Scaling factor for the ionization time. If not zero, timesteps are updated as: dt = min(dtmax, alpha * t_ioniz)", (real_t)0.0);
    s->DefineSetting(MODULENAME "/type", "Time step generator type", (int_t)OptionConstants::TIMESTEPPER_TYPE_CONSTANT);
    s->DefineSetting(MODULENAME "/verbose", "If true, generates excessive output", (bool)false);
    s->DefineSetting(MODULENAME "/times", "Prescribed simulation time points (1D array). The simulation advances from times[k-1] to times[k].", (len_t)0, (const real_t*)nullptr);
#ifdef DREAM_IS_PYTHON_LIBRARY
    s->DefineSetting(MODULENAME "/terminatefunc", "Python function used to determine when to terminate time stepping", (void*)nullptr);
#endif

    // Tolerance settings for adaptive time stepper
    DefineToleranceSettings(MODULENAME, s);
}

/**
 * Construct a TimeStepper object according to the settings.
 *
 * eqsys: Equation system object to assign TimeStepper object to.
 * s:     Settings object specifying how to construct the TimeStepper object.
 */
void SimulationGenerator::ConstructTimeStepper(EquationSystem *eqsys, Settings *s) {
    enum OptionConstants::timestepper_type type = (enum OptionConstants::timestepper_type)s->GetInteger(MODULENAME "/type");

    FVM::UnknownQuantityHandler *u = eqsys->GetUnknownHandler();
    vector<len_t> *nontrivials = eqsys->GetNonTrivialUnknowns();
    TimeStepper *ts;
    switch (type) {
        case OptionConstants::TIMESTEPPER_TYPE_CONSTANT:
            ts = ConstructTimeStepper_constant(s, u, eqsys);
            break;

        case OptionConstants::TIMESTEPPER_TYPE_ADAPTIVE:
            ts = ConstructTimeStepper_adaptive(s, u, eqsys, nontrivials);
            break;

		case OptionConstants::TIMESTEPPER_TYPE_IONIZATION:
			ts = ConstructTimeStepper_ionization(s, u, eqsys);
			break;

        case OptionConstants::TIMESTEPPER_TYPE_PRESCRIBED:
            ts = ConstructTimeStepper_prescribed(s, u, eqsys);
            break;

        default:
            throw SettingsException(
                "Unrecognized time stepper type: %d.", type
            );
    }

#ifdef DREAM_IS_PYTHON_LIBRARY
    void *terminatefunc = s->GetAddress(MODULENAME "/terminatefunc");
    if (terminatefunc != nullptr)
        ts->SetPythonTerminateFunc(terminatefunc);
#endif

    eqsys->SetTimeStepper(ts);
}


/**
 * Construct a TimeStepperConstant object according to the
 * provided settings.
 *
 * s: Settings object specifying how to construct the
 *    TimeStepperConstant object.
 */
TimeStepperConstant *SimulationGenerator::ConstructTimeStepper_constant(
    Settings *s, FVM::UnknownQuantityHandler *u,
    EquationSystem *eqsys
) {
    real_t tmax = s->GetReal(MODULENAME "/tmax");
    real_t dt   = s->GetReal(MODULENAME "/dt", false);
    int_t nt    = s->GetInteger(MODULENAME "/nt", false);
    int_t nSaveSteps = s->GetInteger(MODULENAME "/nsavesteps");

    bool dtset  = (dt > 0);
    bool ntset  = (nt > 0);

    if (dtset && ntset)
        throw SettingsException(
            "TimeStepper constant: "
            "Ambiguous time step specified. Only one of 'dt' and 'nt' "
            "may be set for the time stepper."
        );
    else if (!dtset && !ntset)
        throw SettingsException(
            "TimeStepper constant: "
            "No time step specified. Exactly one of 'dt' and 'nt' "
            "must be set for the time stepper."
        );

    // Generate object
    if (dtset) {
        s->MarkUsed(MODULENAME "/dt");
        return new TimeStepperConstant(tmax, dt, u, eqsys, nSaveSteps);
    } else {
        s->MarkUsed(MODULENAME "/nt");
        return new TimeStepperConstant(tmax, (len_t)nt, u, eqsys, nSaveSteps);
    }
}

/**
 * Construct a TimeStepperAdaptive object according to the
 * provided settings.
 *
 * s: Settings object specifying how to construct the
 *    TimeStepperAdaptive object.
 */
TimeStepperAdaptive *SimulationGenerator::ConstructTimeStepper_adaptive(
    Settings *s, FVM::UnknownQuantityHandler *u,
	EquationSystem *eqsys, vector<len_t> *nontrivials
) {
    int_t checkevery = s->GetInteger(MODULENAME "/checkevery");
    real_t tmax = s->GetReal(MODULENAME "/tmax");
    real_t dt = s->GetReal(MODULENAME "/dt");
    bool verbose = s->GetBool(MODULENAME "/verbose");
    bool conststep = s->GetBool(MODULENAME "/constantstep");
	real_t dtmax = s->GetReal(MODULENAME "/dtmax");
	real_t dtmin = s->GetReal(MODULENAME "/dtmin");
	real_t minSaveDt = s->GetReal(MODULENAME "/minsavedt");
	bool saveInfo = s->GetBool(MODULENAME "/saveinfo");
	enum OptionConstants::timestepper_adaptive_accept accept =
		(enum OptionConstants::timestepper_adaptive_accept)s->GetInteger(MODULENAME "/accept");

	vector<UnknownQuantityEquation*> *eqns = eqsys->GetEquations();

    if (dt == 0)
        dt = 1;

	// The adaptive stepper retries time steps from an earlier solution, so
	// models keeping state from one time step to the next must restore it
	if (!eqsys->GetNotRollbackSafe().empty())
		throw SettingsException(
			MODULENAME ": The adaptive time stepper cannot yet be used with: %s. "
			"These models keep state from one time step to the next which is "
			"not restored when the stepper retries a time step.",
			eqsys->GetNotRollbackSafe().c_str()
		);

	if (accept != OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_FULL_STEP &&
		accept != OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_HALF_STEPS &&
		accept != OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_EXTRAPOLATED)
		throw SettingsException(
			MODULENAME ": Unrecognized value for 'accept': " INT_T_PRINTF_FMT ".", (int_t)accept
		);

    ConvergenceChecker *cc = LoadToleranceSettings(
        MODULENAME, s, eqns, u, *nontrivials
    );

	// Without any checked unknown, every step would be accepted and the time
	// step would grow without error control
	if (!conststep) {
		bool anyChecked = false;
		for (len_t id : *nontrivials)
			if (cc->GetAbsoluteTolerance(id) > 0 || cc->GetRelativeTolerance(id) > 0) {
				anyChecked = true;
				break;
			}

		if (!anyChecked) {
			delete cc;
			throw SettingsException(
				MODULENAME ": The error of no unknown is checked by the adaptive "
				"time stepper, so the time step would not be controlled. Set "
				"the tolerance of at least one unknown."
			);
		}
	}

	// The error estimate is the difference between two solutions of the
	// non-linear solver, which are only accurate to within the tolerances
	// of the solver. Smaller absolute tolerances than those of the solver
	// make the time step follow the solver error, so they are raised to a
	// multiple of the solver tolerances.
	enum OptionConstants::solver_type stype =
		(enum OptionConstants::solver_type)s->GetInteger("solver/type");
	if (stype == OptionConstants::SOLVER_TYPE_NONLINEAR) {
		const real_t SOLVER_TOLERANCE_FACTOR = 10;
		ConvergenceChecker *ccSolver = LoadToleranceSettings(
			"solver", s, eqns, u, *nontrivials
		);

		string raised;
		for (len_t id : *nontrivials) {
			const real_t abstol = cc->GetAbsoluteTolerance(id);
			const real_t reltol = cc->GetRelativeTolerance(id);

			// Error check disabled for this unknown
			if (abstol == 0 && reltol == 0)
				continue;

			const string& name = u->GetUnknown(id)->GetName();
			const real_t abstolMin = SOLVER_TOLERANCE_FACTOR*ccSolver->GetAbsoluteTolerance(id);
			if (abstol < abstolMin) {
				cc->SetAbsoluteTolerance(id, abstolMin);
				raised += " " + name;
			}

			const real_t reltolSolver = ccSolver->GetRelativeTolerance(id);
			if (reltol > 0 && reltol < SOLVER_TOLERANCE_FACTOR*reltolSolver)
				DREAM::IO::PrintWarning(
					MODULENAME ": The relative tolerance of '%s' (%e) is less than "
					"%g times the relative tolerance of the solver (%e). The error "
					"estimate may then be dominated by the solver error.",
					name.c_str(), reltol, SOLVER_TOLERANCE_FACTOR, reltolSolver
				);
			else if (reltol == 0 && reltolSolver > 0)
				DREAM::IO::PrintWarning(
					MODULENAME ": '%s' has only an absolute tolerance (%e). The "
					"solver error grows with the size of '%s' (relative tolerance "
					"%e), so the error estimate may be dominated by the solver "
					"error, and the time step may become very short.",
					name.c_str(), max(abstol, abstolMin), name.c_str(), reltolSolver
				);
		}
		delete ccSolver;

		if (!raised.empty())
			DREAM::IO::PrintInfo(
				MODULENAME ": absolute tolerances raised to %g times those of the solver for:%s",
				SOLVER_TOLERANCE_FACTOR, raised.c_str()
			);
	}

	// The runaway and hot-electron current densities are e*c times the
	// corresponding densities (or less), so their absolute tolerances are
	// made consistent with those of the densities. Otherwise, e.g. the
	// default absolute tolerance of j_re (e*c*1e-10 A/m^2) keeps controlling
	// the time step while n_re is far below its absolute tolerance.
	const char *densityCurrent[][2] = {
		{OptionConstants::UQTY_N_RE, OptionConstants::UQTY_J_RE},
		{OptionConstants::UQTY_N_HOT, OptionConstants::UQTY_J_HOT}
	};
	string raisedCurrents;
	for (auto &dc : densityCurrent) {
		if (!u->HasUnknown(dc[0]) || !u->HasUnknown(dc[1]))
			continue;

		const len_t idn = u->GetUnknownID(dc[0]), idj = u->GetUnknownID(dc[1]);
		bool nontrivialN = false, nontrivialJ = false;
		for (len_t id : *nontrivials) {
			nontrivialN = nontrivialN || (id == idn);
			nontrivialJ = nontrivialJ || (id == idj);
		}
		if (!nontrivialN || !nontrivialJ)
			continue;

		const real_t abstolJ = cc->GetAbsoluteTolerance(idj);
		const real_t reltolJ = cc->GetRelativeTolerance(idj);
		// Error check disabled for the current density
		if (abstolJ == 0 && reltolJ == 0)
			continue;

		const real_t abstolJMin = Constants::ec*Constants::c*cc->GetAbsoluteTolerance(idn);
		if (abstolJ < abstolJMin) {
			cc->SetAbsoluteTolerance(idj, abstolJMin);
			raisedCurrents += string(" ") + dc[1];
		}
	}
	if (!raisedCurrents.empty())
		DREAM::IO::PrintInfo(
			MODULENAME ": absolute tolerances of current densities raised to e*c times those of the densities for:%s",
			raisedCurrents.c_str()
		);

    return new TimeStepperAdaptive(
		tmax, dt, u, eqsys, *nontrivials, eqns, cc, checkevery, verbose,
		conststep, dtmax, dtmin, minSaveDt, accept, saveInfo
	);
}

/**
 * Construct a TimeStepperIonization object according to the
 * provided settings.
 *
 * s: Settings object specifying how to construct the
 *    TimeStepperIonization object.
 */
TimeStepperIonization *SimulationGenerator::ConstructTimeStepper_ionization(
	Settings *s, FVM::UnknownQuantityHandler *u, EquationSystem *eqsys
) {
	real_t automaticstep = s->GetReal(MODULENAME "/automaticstep");
	real_t dt = s->GetReal(MODULENAME "/dt");
	real_t dtmax = s->GetReal(MODULENAME "/dtmax");
	real_t minSaveDt = s->GetReal(MODULENAME "/minsavedt");
	real_t safetyfactor = s->GetReal(MODULENAME "/safetyfactor");
	real_t tmax = s->GetReal(MODULENAME "/tmax");
	real_t alpha = s->GetReal(MODULENAME "/alpha");

	if (dt < 0)
		throw SettingsException("TimeStepper ionization: Initial time step 'dt0' must be non-negative.");

	return new TimeStepperIonization(tmax, dt, dtmax, u, eqsys, automaticstep, safetyfactor, minSaveDt, alpha);
}

/**
 * Construct a TimeStepperPrescribed object according to the
 * provided settings.
 *
 * s: Settings object specifying how to construct the
 *    TimeStepperPrescribed object.
 */
TimeStepperPrescribed *SimulationGenerator::ConstructTimeStepper_prescribed(
    Settings *s, FVM::UnknownQuantityHandler *u,
    EquationSystem *eqsys
) {
    // tmax is still part of the standard interface. For prescribed stepping,
    // we require that (if set) it matches the last time point.
    real_t tmax = s->GetReal(MODULENAME "/tmax");

    // Disallow mixing with dt/nt for clarity.
    real_t dt = s->GetReal(MODULENAME "/dt", false);
    int_t  nt = s->GetInteger(MODULENAME "/nt", false);
    if (dt != 0 || nt != 0)
        throw SettingsException(
            "TimeStepper prescribed: "
            "Ambiguous time step specified. 'dt'/'nt' cannot be used together "
            "with the prescribed time grid 'times'."
        );

    // Load prescribed time array (1D).
    len_t dims[1] = {0};
    const real_t *times = s->GetRealArray(MODULENAME "/times", 1, dims);
    const len_t ntimes = dims[0];

    if (ntimes < 2)
        throw SettingsException(
            "TimeStepper prescribed: "
            "Invalid time grid. 'times' must contain at least two time points."
        );

    const int_t nSaveSteps = s->GetInteger(MODULENAME "/nsavesteps");
    if (nSaveSteps < 0 || static_cast<len_t>(nSaveSteps) > ntimes-1)
        throw SettingsException(
            "TimeStepper prescribed: 'nsavesteps' must be between 0 and "
            LEN_T_PRINTF_FMT ".", ntimes-1
        );

    // Validate time grid.
    if (times[0] != 0)
        throw SettingsException(
            "TimeStepper prescribed: "
            "Invalid time grid. The first time point must be 0."
        );

    for (len_t i = 1; i < ntimes; i++) {
        if (!std::isfinite(times[i]) || times[i] <= times[i-1])
            throw SettingsException(
                "TimeStepper prescribed: "
                "Invalid time grid. 'times' must be finite and strictly increasing."
            );
    }

    const real_t tmax_times = times[ntimes-1];
    if (tmax != 0 && tmax != tmax_times) {
        throw SettingsException(
            "TimeStepper prescribed: "
            "Inconsistent final time. 'tmax' (= %.16e) must match times[end] (= %.16e).",
            tmax, tmax_times
        );
    }

    return new TimeStepperPrescribed(ntimes, times, u, eqsys, nSaveSteps);
}
