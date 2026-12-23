/**
 * Implementation of an adaptive time stepper for DREAM.
 *
 * The stepper advances the system in time, occasionally (or always) checking
 * that the solution is converged w.r.t. the time step dt. This is achieved by
 * feeding the appropriate time step to the solver when 'NextTime()' is called.
 * To determine whether to increase or decrease the time step, the stepper first
 * takes two steps of size 'dt/2', then returns to the initial state and takes
 * a single step of size 'dt'. By comparing the resulting solutions in these
 * two cases, an estimate for the truncation error can be obtained.
 *
 * To keep track of where in the stepping we are, the stepper moves between a
 * number of stages during the stepping. The stages are:
 *
 *   NORMAL       -- Take a normal time step of size 'dt'. No error checks are
 *                   done after such a step.
 *   FIRST_HALF   -- Take the first of the two steps of size 'dt/2'.
 *   SECOND_HALF  -- Take the second of the two steps of size 'dt/2'.
 *   FULL         -- Take a full step of size 'dt' and check the error after
 *                   taking it. Based on the result of the check, we also
 *                   update the time step 'dt'.
 * 
 * The progression of stages can be illustrated as follows:
 *
 *  -> NORMAL -> ... -> FIRST_HALF -> SECOND_HALF -> FULL ---> [converged, increase dt] -----> |
 * |                                                       |                                   |
 * |                                                        -> [not converged, decrease dt] -> |
 * |___________________________________________________________________________________________|
 *
 * Each "interval" starts from the most recently accepted solution, at time
 * 'tAccepted', and ends at 'tIntervalEnd = tAccepted + dtInterval'. An
 * interval is either a single NORMAL step, or a checked step consisting of
 * the stages FIRST_HALF, SECOND_HALF and FULL. When an interval is accepted,
 * 'tAccepted' is moved to 'tIntervalEnd'.
 *
 * The step-doubling error estimate of backward Euler scales as dt^2. The time
 * step is chosen by a PI controller (Gustafsson; Hairer & Wanner, Solving
 * Ordinary Differential Equations II, Sec. IV.2): after an accepted step,
 *
 *   dt_new = S * dt * err_prev^(0.4/2) / err^(0.7/2),
 *
 * where 'err' is the largest error relative to the tolerance, 'err_prev' that
 * of the previous accepted step and 'S' a safety factor. After a rejected
 * step (and the first accepted step), dt_new = S * dt / err^(1/2). The change
 * of dt in a single update is limited, and the time step is not increased
 * directly after a rejected step. After a failure of the solver, the failed
 * step is kept as an upper limit, approached gradually (see
 * 'LimitByUpperStep()').
 */

#include <cmath>
#include <iostream>
#include <vector>
#include "DREAM/Constants.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/Solver/SolverNonLinear.hpp"
#include "DREAM/TimeStepper/TimeStepperAdaptive.hpp"


using namespace DREAM;
using namespace std;


/**
 * Constructor.
 *
 * tMax:         Final simulation time.
 * dt0:          Initial time step.
 * uqh:          UnknownQuantityHandler of solver.
 * nontrivials:  List of non-trivial unknowns.
 * cc:           Object to use for checking time stepper convergence.
 * checkEvery:   Number of time steps to take _without_ doing a convergence
 *               check after each check (i.e. 0 => check _every_ time step,
 *               1 => check every other etc.)
 * constantStep: Overrides the adaptive stepper and ensures that the time
 *               step is held constant. This parameter is solely intended
 *               for debugging and verification of the stepper.
 * dtMax:        Maximum allowed time step (0 = no limit).
 * dtMin:        Minimum allowed time step (0 = no limit). If a step of
 *               length dtMin is rejected, the simulation is aborted.
 * minSaveDt:    Minimum time between two time steps saved to the output
 *               (0 = save every accepted step). The final step is always
 *               saved.
 * accept:       Solution to keep after an accepted checked step: that of
 *               the full step, that of the two half steps, or the
 *               extrapolation of the two.
 * saveStepInfo: If true, the intervals taken (time step, outcome, largest
 *               error and what set the next time step) are written to the
 *               output.
 */
TimeStepperAdaptive::TimeStepperAdaptive(
    const real_t tMax, const real_t dt0, FVM::UnknownQuantityHandler *uqh,
    EquationSystem *eqsys, vector<len_t>& nontrivials, vector<UnknownQuantityEquation*> *eqns,
	ConvergenceChecker *cc, int_t checkEvery, bool verbose, bool constantStep,
	const real_t dtMax, const real_t dtMin, const real_t minSaveDt,
	enum OptionConstants::timestepper_adaptive_accept accept, bool saveStepInfo
) : TimeStepper(uqh, eqsys), tMax(tMax), dt(dt0), dtMax(dtMax), dtMin(dtMin),
  minSaveDt(minSaveDt), accept(accept),
  nontrivials(nontrivials), checkEvery(checkEvery), saveStepInfo(saveStepInfo), verbose(verbose),
  constantStep(constantStep) {
    
    if (dtMax > 0 && dtMin > dtMax)
        throw TimeStepperException(
            "The minimum time step (%e) is larger than the maximum time step (%e).",
            dtMin, dtMax
        );

    this->stepsSinceCheck = checkEvery;

    // Unknowns which must remain positive when extrapolating
    const char *nonNegative[] = {
        OptionConstants::UQTY_T_COLD, OptionConstants::UQTY_W_COLD,
        OptionConstants::UQTY_N_COLD, OptionConstants::UQTY_N_TOT,
        OptionConstants::UQTY_N_HOT, OptionConstants::UQTY_N_RE,
        OptionConstants::UQTY_ION_SPECIES, OptionConstants::UQTY_WI_ENER,
        OptionConstants::UQTY_NI_DENS, OptionConstants::UQTY_F_HOT,
        OptionConstants::UQTY_F_RE,
        // (Only extrapolated if solved by the Newton solver, not externally)
        OptionConstants::UQTY_D_I
    };
    for (const char *name : nonNegative)
        if (uqh->HasUnknown(name))
            this->nonNegativeUnknowns.push_back(uqh->GetUnknownID(name));
    SetNonNegativeBlocks(eqsys);

    // Current densities which are (at most) e*c times a density: their
    // elements are negligible in the extrapolation whenever those of the
    // density are (see ExtrapolationFactor())
    const char *densityCurrent[][2] = {
        {OptionConstants::UQTY_N_RE, OptionConstants::UQTY_J_RE},
        {OptionConstants::UQTY_N_HOT, OptionConstants::UQTY_J_HOT}
    };
    for (auto &dc : densityCurrent)
        if (uqh->HasUnknown(dc[0]) && uqh->HasUnknown(dc[1])) {
            this->currentOfDensity.push_back(uqh->GetUnknownID(dc[1]));
            this->densityOfCurrent.push_back(uqh->GetUnknownID(dc[0]));
        }

    if (cc == nullptr) {
        const real_t RELTOL = 1e-6;
        this->convChecker = new ConvergenceChecker(uqh, eqns, nontrivials, nullptr, RELTOL);
    } else
        this->convChecker = cc;

    // Initial guess is to solve system in a single step...
    if (dt > tMax)
        this->dt = this->tMax;
    if (this->dtMax > 0 && this->dt > this->dtMax)
        this->dt = this->dtMax;
    if (this->dt < this->dtMin)
        this->dt = this->dtMin;

    if (verbose)
        DREAM::IO::PrintInfo(
            "[TimeStepper] initial dt = %.6e", this->dt
        );
}

/**
 * Destructor.
 */
TimeStepperAdaptive::~TimeStepperAdaptive() {
    DeallocateSolutions();

    delete this->convChecker;
}


/**
 * Advance the solver to the next stage in the time
 * stepping (the sequence is
 *
 *   NORMAL -> ... -> 1st half -> 2nd half -> full -> NORMAL -> ...
 * )
 */
TimeStepperAdaptive::ts_stage TimeStepperAdaptive::AdvanceStage() {
    ts_stage stg;

    if (this->firstStep) {
        this->firstStep = false;
        stg = BeginInterval(false);
    } else if (this->solveFailed) {
        // The previous solve threw an exception, and the solution has
        // already been rolled back to the last accepted solution (in
        // 'HandleException()'). Retry with a check.
        this->solveFailed = false;
        stg = BeginInterval(true);
    } else {
        switch (this->currentStage) {
            case STAGE_NORMAL:
                // The interval has been completed (the exception counter
                // is only reset here, so that the retry budget covers the
                // whole interval, including its post-processing)
                this->nExceptions = 0;
                this->currentStep++;
                stg = BeginInterval(false);
                break;

            case STAGE_FIRST_HALF:
                stg = STAGE_SECOND_HALF;
                this->currentTime = HalfStepTime();
                break;

            case STAGE_SECOND_HALF:
                stg = STAGE_FULL;
                // Get solution due to two half steps
                CopySolution(&this->sol_half);
                if (this->ext_half != nullptr)
                    this->unknowns->GetLongVector(
                        *this->eqsys->GetExternallyIteratedUnknowns(), this->ext_half
                    );
                RestoreInitialSolution(3);
                StartFullStepFromHalfSteps();
                this->currentTime = this->tAccepted;
                break;

            case STAGE_FULL:
                if (this->stepSucceeded) {
                    this->nExceptions = 0;
                    this->currentStep++;
                    stg = BeginInterval(false);
                } else {  // Error too large => redo step with new dt
                    RestoreInitialSolution(2, false);
                    stg = BeginInterval(true);
                }
                break;

            default:
                throw TimeStepperException("Unrecognized stage: %d.", this->currentStage);
        }
    }

    if (this->verbose)
        DREAM::IO::PrintInfo(
            "[TimeStepper] Advancing from stage %s -> %s",
            GetStageName(this->currentStage), GetStageName(stg)
        );

    this->currentStage = stg;

    return stg;
}

/**
 * Begin a new interval, starting from the most recently
 * accepted solution. The solution is pushed to the history
 * of the unknowns, so that it can be restored if the
 * interval is rejected or fails.
 *
 * forceCheck: If 'true', the interval is checked regardless
 *             of the value of 'checkEvery'.
 */
TimeStepperAdaptive::ts_stage TimeStepperAdaptive::BeginInterval(bool forceCheck) {
    this->dtStart = this->dt;
    this->dtUpperStart = this->dtUpper;
    this->stepsSinceFailureStart = this->stepsSinceFailure;
    this->dtLastAcceptedStart = this->dtLastAccepted;
    this->errLastAcceptedStart = this->errLastAccepted;

    this->dtInterval = this->dt;
    this->tIntervalStart = this->tAccepted;
    this->tIntervalEnd = this->tAccepted + this->dtInterval;

    // Adjust for final time point (and avoid a final step which is
    // only a round-off error long). The comparison with dtMax allows the
    // same round-off, since the time steps limited by dtMax need not add
    // up to tMax exactly.
    const real_t remaining = this->tMax - this->tAccepted;
    if (remaining <= this->dtInterval*(1+FINAL_STEP_TOLERANCE) &&
        (this->dtMax <= 0 || remaining <= this->dtMax*(1+FINAL_STEP_TOLERANCE))) {
        this->dtInterval = remaining;
        this->tIntervalEnd = this->tMax;
    }

    // The interval, and its midpoint (the end of the first half step),
    // must advance the time
    const real_t tMid = HalfStepTime();
    if (!(tMid > this->tAccepted && tMid < this->tIntervalEnd))
        throw TimeStepperException(
            "The time step (%e) is too short to advance the time %e.",
            this->dtInterval, this->tAccepted
        );

    this->currentTime = this->tAccepted;
    this->unknowns->SaveStep(this->tAccepted, false);
    this->intervalRecorded = false;

    if (forceCheck || ShouldCheckError()) {
        this->stepsSinceCheck = 0;
        return STAGE_FIRST_HALF;
    } else {
        this->stepsSinceCheck++;
        return STAGE_NORMAL;
    }
}

/**
 * Allocate memory for storing the initial and half-step
 * solution vectors.
 *
 * full_size:    Elements in vector for storing data for _all_ unknown quantities.
 * nontriv_size: Elements in vector for storing data from only non-trivial unknowns.
 */
void TimeStepperAdaptive::AllocateSolutions(const len_t size) {
    if (this->sol_half != nullptr)
        DeallocateSolutions();

    this->sol_size = size;
    this->sol_init = new real_t[size];
    this->sol_half = new real_t[size];
    this->sol_full = new real_t[size];
    this->keepHalf = new bool[size];

    const len_t EXT_SIZE = this->unknowns->GetLongVectorSize(
        *this->eqsys->GetExternallyIteratedUnknowns()
    );
    if (EXT_SIZE > 0)
        this->ext_half = new real_t[EXT_SIZE];
}

/**
 * Deallocate memory for the solution vectors.
 */
void TimeStepperAdaptive::DeallocateSolutions() {
    if (this->sol_init != nullptr)
        delete [] this->sol_init;
    if (this->sol_half != nullptr)
        delete [] this->sol_half;
    if (this->sol_full != nullptr)
        delete [] this->sol_full;
    if (this->keepHalf != nullptr)
        delete [] this->keepHalf;
    if (this->ext_half != nullptr)
        delete [] this->ext_half;
    this->ext_half = nullptr;
}

/**
 * Returns a pointer to the elements of the unknown 'id' in the given
 * solution vector of the non-trivial unknowns, or nullptr if 'id' is not
 * a non-trivial unknown.
 */
const real_t *TimeStepperAdaptive::ElementsOf(const real_t *sol, const len_t id) const {
    len_t offset = 0;
    for (len_t idnt : this->nontrivials) {
        if (idnt == id)
            return sol + offset;
        offset += this->unknowns->GetUnknown(idnt)->NumberOfElements();
    }
    return nullptr;
}

/**
 * Set the blocks of the non-negative unknowns within which the largest
 * element sets the scale of EXTRAPOLATION_FLOOR: one block per ion species
 * for the ion densities (all charge states at all radii) and for the ion
 * densities and energies summed over charge states, and the whole unknown
 * otherwise. The scale of trace impurities is then their own density, and
 * not that of the main species.
 */
void TimeStepperAdaptive::SetNonNegativeBlocks(EquationSystem *eqsys) {
    IonHandler *ih = eqsys->GetIonHandler();

    for (len_t id : this->nonNegativeUnknowns) {
        const string name = this->unknowns->GetUnknown(id)->GetName();
        const len_t N = this->unknowns->GetUnknown(id)->NumberOfElements();
        vector<len_t> blocks;

        if (ih != nullptr && ih->GetNZ() > 0 && (
            name == OptionConstants::UQTY_ION_SPECIES ||
            name == OptionConstants::UQTY_NI_DENS ||
            name == OptionConstants::UQTY_WI_ENER
        )) {
            const len_t nZ = ih->GetNZ();
            // n_i holds all charge states, N_i and W_i one value per species
            const bool chargeStates = (name == OptionConstants::UQTY_ION_SPECIES);
            const len_t nStates = chargeStates ? ih->GetNzs() : nZ;
            const len_t nr = N / nStates;
            for (len_t iZ = 0; iZ < nZ; iZ++)
                blocks.push_back((chargeStates ? (ih->GetZ(iZ)+1) : 1) * nr);
        } else
            blocks.push_back(N);

        this->nonNegativeBlocks.push_back(blocks);
    }
}

/**
 * Copy solution vector to temporary storage.
 */
void TimeStepperAdaptive::CopySolution(real_t **sol) {
    const len_t SSIZE = this->unknowns->GetLongVectorSize(this->nontrivials);
    if (sol_size != SSIZE) {
        AllocateSolutions(SSIZE);
    }

    this->unknowns->GetLongVector(this->nontrivials, *sol);
}

/**
 * Returns the current time.
 */
real_t TimeStepperAdaptive::CurrentTime() const {
    return this->currentTime;
}

/**
 * Returns the name of the specified time stepper stage.
 *
 * stg: Stage to provide name for.
 */
const char *TimeStepperAdaptive::GetStageName(ts_stage stg) {
    switch (stg) {
        case STAGE_NORMAL: return "NORMAL";
        case STAGE_FIRST_HALF: return "FIRST_HALF";
        case STAGE_SECOND_HALF: return "SECOND_HALF";
        case STAGE_FULL: return "FULL";

        default: return "<INVALID>";
    }
}

/**
 * This method is called when an exception was thrown while
 * the next time step was being taken.
 *
 * In the adaptive time stepper, we rollback to the initial
 * state (unless the exception has been caught too many times)
 * and try again with an even shorter time step.
 *
 * ex: The exception that was caught.
 */
void TimeStepperAdaptive::HandleException(FVM::FVMException &ex) {
    // The time stepper itself has stopped the simulation (a step of
    // the minimum length was rejected)
    if (this->abortRun)
        throw ex;

    // Maximum number of exceptions thrown since the last
    // accepted step?
    if (this->nExceptions >= MAX_STEPS_WITH_EXCEPTION) {
        DREAM::IO::PrintError("TimeStepper: Caught exception for the last time. Rethrowing...");
        RecordFailure(LIMIT_NONE);
        throw ex;
    }

    // Count the exception
    this->nExceptions++;

    // Determine how many steps to roll back (the solution at the
    // start of the interval was pushed in 'BeginInterval()', or in
    // 'RestoreInitialSolution()' before the full step)
    switch (this->currentStage) {
        case STAGE_NORMAL:
        case STAGE_FIRST_HALF:
        case STAGE_FULL:
            RestoreInitialSolution(1, false);
            break;

        case STAGE_SECOND_HALF:
            RestoreInitialSolution(2, false);
            break;

        default:
            throw TimeStepperException(
                "TimeStepper::HandleException: Unrecognized stage: " LEN_T_PRINTF_FMT ".",
                this->currentStage
            );
    }

    // The exception may also come after the step was accepted (e.g. from
    // the post-processing): the solution is then back at the start of the
    // interval, and so must the time be
    this->tAccepted = this->tIntervalStart;
    this->lastSaveTime = min(this->lastSaveTime, this->tAccepted);

    // The step control may already have been updated for the next
    // interval (if the exception came after the step was checked), and is
    // reset to its state at the start of the interval
    this->dt = this->dtStart;
    this->dtUpper = this->dtUpperStart;
    this->stepsSinceFailure = this->stepsSinceFailureStart;
    this->dtLastAccepted = this->dtLastAcceptedStart;
    this->errLastAccepted = this->errLastAcceptedStart;

    this->solveFailed = true;
    this->stepSucceeded = false;
    this->lastRejected = true;

    // Since we have no way of determining how small the time
    // step should be (we just know that the current time step
    // is too large and crashes the solver), we simply multiply  
    // it by some ad-hoc factor <1. (The comparison with dtMin is made with
    // the time step 'dt' of the interval before it was shortened to reach
    // the final time, since the final interval may be shorter.)
    if (this->dt <= this->dtMin) {
        DREAM::IO::PrintError(
            "TimeStepper: Exception caught with the minimum time step (%e). Rethrowing...",
            this->dtMin
        );
        RecordFailure(LIMIT_DTMIN);
        throw ex;
    }
    this->dt = max(this->dtInterval*STEP_REDUCTION_AT_EXCEPTION, this->dtMin);
    const step_limit failureLimit =
        (this->dt > this->dtInterval*STEP_REDUCTION_AT_EXCEPTION) ? LIMIT_DTMIN : LIMIT_FAILURE;

    // The solver may fail again if the time step is increased back to
    // the same length
    SetUpperStep(this->dtInterval);

    RecordFailure(failureLimit);

    if (this->verbose) {
        DREAM::IO::PrintInfo("Caught exception. Reducing time step to %e", this->dt);
    }
}

/**
 * Returns 'true' if the simulation has reached the final
 * time. Returns 'false' otherwise.
 */
bool TimeStepperAdaptive::IsFinished() {
    bool v = (this->tAccepted >= this->tMax);
#ifdef DREAM_IS_PYTHON_LIBRARY
    // The terminate function is evaluated once for each accepted
    // solution, and not for the solutions of the half steps and the
    // single step of a check. (For a solution which is not saved
    // regularly, the first call is made from IsSaveStep(), after the
    // solution has been post-processed but before it is saved, so that a
    // solution which stops the simulation is saved. The terminate function
    // can read such a solution with 'getCurrentData()' in the Python
    // interface.)
    if (this->tTerminateChecked != this->tAccepted) {
        this->terminated = this->PythonIsTerminate();
        this->tTerminateChecked = this->tAccepted;
    }
    return (v || this->terminated);
#else
    return v;
#endif
}

/**
 * Returns 'true' if the result of the current time step
 * should be saved to the output. Only accepted steps are
 * saved, and at most one per 'minSaveDt' (apart from the
 * final step, also when the simulation is stopped by a
 * terminate function).
 */
bool TimeStepperAdaptive::IsSaveStep() {
    if (!(this->currentStage == STAGE_NORMAL || this->currentStage == STAGE_FULL) ||
        !this->stepSucceeded)
        return false;

    if (this->minSaveDt == 0 ||
        this->tAccepted >= this->lastSaveTime + this->minSaveDt ||
        this->IsFinished()) {
        this->lastSaveTime = this->tAccepted;
        return true;
    } else
        return false;
}

/**
 * Returns the maximum simulation time for this simulation.
 */
real_t TimeStepperAdaptive::MaxTime() const {
    return this->tMax;
}

/**
 * Calculate and return the time of the next step to take.
 * The asbolute time value is returned and the caller will
 * have to turn that into a time step themselves.
 */
real_t TimeStepperAdaptive::NextTime() {
    ts_stage stg = AdvanceStage();

    switch (stg) {
        case STAGE_FIRST_HALF:
            return HalfStepTime();

        case STAGE_NORMAL:
        case STAGE_SECOND_HALF:
        case STAGE_FULL:
        default:
            return this->tIntervalEnd;
    }
}

/**
 * Print current time stepping progress.
 */
void TimeStepperAdaptive::PrintProgress() {
    if (!this->stepSucceeded)
        return;

    const len_t PERC_FMT_PREC = 2;      // Precision (after decimal point) in percentage
    //                          100 . XX            %
    const len_t PERC_FMT_LENGTH = 3+1+PERC_FMT_PREC+1;
    const len_t EDGE_LENGTH = 1;
    const len_t PROG_LENGTH = PROGRESSBAR_LENGTH-2*EDGE_LENGTH - PERC_FMT_LENGTH - 1;

    cout << "\r[";
    real_t perc     = this->tAccepted/this->tMax;
    len_t threshold = static_cast<len_t>(perc * PROG_LENGTH);
    
    for (len_t i = 0; i < PROG_LENGTH; i++) {
        if (i < threshold)
            cout << '#';
        else
            cout << '-';
    }

    cout << "] ";
    printf(
        "%*.*f%% (step " LEN_T_PRINTF_FMT ", dt = %.5e)",
        int(4+PERC_FMT_PREC), int(PERC_FMT_PREC),
        perc*100.0, this->currentStep, this->dtInterval
    );

    // Ensure that output is written right away (otherwise it may
    // not be written until the end-of-line character is written)
    cout << flush;
}

/**
 * Check whether the last step taken (if it was a full step) reached
 * the desired tolerance.
 */
void TimeStepperAdaptive::ValidateStep() {
    if (this->currentStage == STAGE_FULL) {
        this->stepSucceeded = UpdateStep();

        if (this->stepSucceeded) {
            // The externally iterated unknowns are not checked or
            // extrapolated: they keep their values after the two half
            // steps, with which the kept solution is evaluated
            if (this->accept != OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_FULL_STEP &&
                this->ext_half != nullptr)
                this->unknowns->Store(
                    *this->eqsys->GetExternallyIteratedUnknowns(), this->ext_half
                );

            if (this->accept == OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_HALF_STEPS)
                AcceptSolution(this->sol_half);
            else if (this->accept == OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_EXTRAPOLATED) {
                // sol_init is only used during rollbacks, and can hold
                // the extrapolated solution here
                const real_t theta = ExtrapolationFactor();
                for (len_t i = 0; i < this->sol_size; i++)
                    this->sol_init[i] = this->keepHalf[i] ? this->sol_half[i] :
                        (this->sol_half[i] + theta*(this->sol_half[i] - this->sol_full[i]));

                AcceptSolution(this->sol_init);
                RecordExtrapolation(theta);

                if (this->verbose)
                    DREAM::IO::PrintInfo(
                        "[TimeStepper] extrapolation factor:  %.6e", theta
                    );
            }
        }
    } else {
        this->stepSucceeded = (this->currentStage == STAGE_NORMAL);
        if (this->stepSucceeded)
            RecordInterval(OUTCOME_UNCHECKED);
    }

    if (this->stepSucceeded) {
        // Tell the models which keep information for each step which
        // step the kept solution comes from: the second half step,
        // unless the solution of the single step is kept
        const bool halfSteps = (
            this->currentStage == STAGE_FULL &&
            this->accept != OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_FULL_STEP
        );
        const real_t tKeptStart = halfSteps ? HalfStepTime() : this->tAccepted;
        for (StepStateHolder *h : this->eqsys->GetStepStateHolders())
            h->UseStepState(tKeptStart, this->tIntervalEnd);

        this->tAccepted = this->tIntervalEnd;
    }
}

/**
 * Restore the initial solution.
 *
 * nSteps:   Number of time steps to roll back.
 * pushinit: If 'true', pushes the restored "initial" solution
 *           after rolling back.
 */
void TimeStepperAdaptive::RestoreInitialSolution(const len_t nSteps, bool pushinit) {
    for (len_t i = 0; i < nSteps; i++)
        this->unknowns->RollbackSaveStep();

    if (this->sol_init == nullptr) {
        const len_t SSIZE = this->unknowns->GetLongVectorSize(this->nontrivials);
        AllocateSolutions(SSIZE);
    }

    // Restore initial solution in solver
    this->unknowns->GetLongVector(this->nontrivials, this->sol_init);
    this->solver->SetInitialGuess(this->sol_init);

    // Save current "initial" step
    if (pushinit)
        this->unknowns->SaveStep(this->tAccepted, false);
}

/**
 * Start the Newton iterations of the full step from the solution after
 * the two half steps, which ends at the same time and is a much closer
 * estimate of the solution than the solution the step starts from. This
 * saves Newton iterations, and the converged solution is the same to
 * within the tolerance of the solver. The solution the step starts from
 * is kept in the history of the unknowns. The linearly implicit solver
 * linearizes the equations around the current values of the unknowns,
 * so that its solution would change, and it is left unchanged.
 */
void TimeStepperAdaptive::StartFullStepFromHalfSteps() {
    if (dynamic_cast<SolverNonLinear*>(this->solver) == nullptr)
        return;

    this->unknowns->Store(this->nontrivials, this->sol_half, false);
    this->solver->SetInitialGuess(this->sol_half);

    // The same for the externally iterated unknowns
    if (this->ext_half != nullptr)
        this->unknowns->Store(
            *this->eqsys->GetExternallyIteratedUnknowns(), this->ext_half, false
        );
}

/**
 * Replace the solution of the most recent (full) step by the
 * given solution of the non-trivial unknowns. This is done before
 * the step is post-processed and saved, so that the given solution
 * is the one saved and continued from. The equation terms and the
 * quantities derived from the unknowns (collision quantities, runaway
 * rates, ...) are then rebuilt for this solution, as in an iteration
 * of the solver at the end of the interval: terms which keep a value
 * from the end of each step for the next one (e.g. the critical
 * momentum of the analytic hot-tail source) would otherwise keep the
 * value of the full step, and the quantities saved under 'other'
 * would correspond to the full step.
 *
 * sol: Solution vector (non-trivial unknowns) to accept.
 */
void TimeStepperAdaptive::AcceptSolution(const real_t *sol) {
    // Mark the unknowns as changed, so that cached quantities
    // depending on them are rebuilt
    this->unknowns->Store(this->nontrivials, sol, false);
    // The non-linear solver keeps its own copy of the solution,
    // which is the starting point of the next step
    this->solver->SetInitialGuess(sol);
    // Evaluate the terms with the kept solution, so that the saved
    // quantities which they evaluate belong to it
    this->solver->EvaluateAtSolution(this->tIntervalEnd, this->dtInterval);
}

/**
 * Returns the factor 'theta' in [0, 1] of the extrapolated solution
 *
 *   y = y_half + theta*(y_half - y_full),
 *
 * where theta = 1 gives the second-order (Richardson) extrapolation of
 * the solutions after two half steps (y_half) and one full step (y_full).
 * A single factor is used for all unknowns, so that linear relations
 * between the unknowns (e.g. particle conservation) are kept. It is the
 * largest factor for which every element of the unknowns which must
 * remain positive keeps at least EXTRAPOLATION_THRESHOLD of its value
 * in y_half, and no element of these decreases if it is already zero or
 * negative in y_half. The extrapolation therefore never makes these
 * unknowns negative.
 *
 * Elements of these unknowns which are smaller than EXTRAPOLATION_FLOOR
 * times the largest element of their block (see SetNonNegativeBlocks()),
 * and elements of fluid unknowns which are not larger than the absolute
 * tolerance of the unknown, do not limit the factor, and keep their value
 * in y_half (they are marked in 'keepHalf'). Such elements (e.g. trace
 * charge states, a runaway density which has not formed yet, or the far
 * tail of a distribution function) would otherwise often limit the
 * factor to theta = 0 (the solution after the two half steps). Linear
 * relations then hold only to within the changes of these elements.
 * The negligible elements of the other unknowns (with each unknown as one
 * block) also keep their value in y_half, without limiting the factor, so
 * that linear relations with the non-negative unknowns (e.g.
 * j_re = e*c*n_re) hold for these elements as well. The
 * absolute tolerance is not used for distribution functions: it bounds
 * the norm of the error over all cells, which says little about whether
 * a single cell is negligible, and many cells below it can together hold
 * a significant part of the density.
 *
 * A model which keeps information for each step (e.g. whether a transport
 * is switched on) can switch at a time which differs between the two
 * solutions, which are then not smooth in the time step. Such models can
 * prevent the extrapolation (theta = 0).
 */
real_t TimeStepperAdaptive::ExtrapolationFactor() {
    for (len_t i = 0; i < this->sol_size; i++)
        this->keepHalf[i] = false;

    // Solutions of the checked step (sol_init holds the solution at the
    // start of the interval)
    class Solutions : public StepStateHolder::CheckedStep {
    private:
        const TimeStepperAdaptive *ts;
    public:
        Solutions(const TimeStepperAdaptive *ts)
            : CheckedStep(ts->tAccepted, ts->HalfStepTime(), ts->tIntervalEnd), ts(ts) {}
        virtual const real_t *Start(const len_t id) const override { return ts->ElementsOf(ts->sol_init, id); }
        virtual const real_t *Half(const len_t id) const override { return ts->ElementsOf(ts->sol_half, id); }
        virtual const real_t *Full(const len_t id) const override { return ts->ElementsOf(ts->sol_full, id); }
    } sols(this);

    this->thetaLimitElement = THETA_NOT_LIMITED;
    for (StepStateHolder *h : this->eqsys->GetStepStateHolders())
        if (!h->AllowExtrapolation(sols)) {
            this->thetaLimitElement = THETA_MODEL;
            return 0;
        }

    real_t theta = 1;
    len_t offset = 0;

    for (len_t id : this->nontrivials) {
        const len_t N = this->unknowns->GetUnknown(id)->NumberOfElements();

        // Blocks of the non-negative unknowns, which limit theta. The
        // negligible elements of all other unknowns also keep their value
        // after the two half steps (with the whole unknown as one block),
        // so that linear relations with the non-negative unknowns hold for
        // them as well (e.g. j_re = e*c*n_re, whose absolute tolerance is
        // at least e*c times that of n_re), but they do not limit theta.
        const vector<len_t> *blocks = nullptr;
        for (len_t k = 0; k < this->nonNegativeUnknowns.size(); k++)
            if (id == this->nonNegativeUnknowns[k])
                blocks = &this->nonNegativeBlocks[k];
        const bool limitsTheta = (blocks != nullptr);
        const vector<len_t> wholeUnknown(1, N);
        if (blocks == nullptr)
            blocks = &wholeUnknown;

        // Absolute tolerance of fluid unknowns (zero for distribution
        // functions). For a current density, at least e*c times that of
        // the corresponding density, also when the current density is not
        // checked.
        FVM::Grid *g = this->unknowns->GetUnknown(id)->GetGrid();
        real_t atol = (g->GetNCells() == g->GetNr()) ?
            this->convChecker->GetAbsoluteTolerance(id) : 0;
        for (len_t k = 0; k < this->currentOfDensity.size(); k++)
            if (id == this->currentOfDensity[k])
                atol = max(atol, Constants::ec*Constants::c*
                    this->convChecker->GetAbsoluteTolerance(this->densityOfCurrent[k]));

        len_t i0 = offset;
        for (len_t nb : *blocks) {
            real_t ymax = 0;
            for (len_t i = i0; i < i0+nb; i++)
                ymax = max(ymax, std::abs(this->sol_half[i]));

            for (len_t i = i0; i < i0+nb; i++) {
                const real_t yh = this->sol_half[i];
                if (std::abs(yh) <= max(EXTRAPOLATION_FLOOR*ymax, atol)) {
                    this->keepHalf[i] = true;
                    continue;
                }

                if (!limitsTheta)
                    continue;

                // Allowed decrease below y_half (none for elements
                // which are already zero or negative)
                const real_t d = yh - this->sol_full[i];
                const real_t allowed =
                    (1-EXTRAPOLATION_THRESHOLD)*max(yh, (real_t)0);
                if (-d > allowed && allowed / (-d) < theta) {
                    theta = allowed / (-d);
                    this->thetaLimitElement = (int64_t)i;
                }
            }

            i0 += nb;
        }

        offset += N;
    }

    return theta;
}

/**
 * Returns 'true' if the tolerance should be checked before/while
 * taking the next time step.
 */
bool TimeStepperAdaptive::ShouldCheckError() {
    return (
        this->stepsSinceCheck >= this->checkEvery
    );
}

/**
 * Limit the given time step by the upper limit set after a failure of
 * the solver: the time step is increased at most to the geometric mean
 * of the last accepted time step and the upper limit, and is not
 * increased if the two are close.
 *
 * dt: Proposed time step.
 */
real_t TimeStepperAdaptive::LimitByUpperStep(const real_t dt) {
    if (this->dtUpper <= 0 || this->dtLastAccepted <= 0)
        return dt;

    real_t dtLim;
    if (this->dtUpper > UPPER_MIN_RATIO*this->dtLastAccepted)
        dtLim = sqrt(this->dtLastAccepted*this->dtUpper);
    else
        dtLim = this->dtLastAccepted;

    return min(dt, dtLim);
}

/**
 * Set an upper limit for the time step, after the solver failed on a
 * step of length 'dtFailed'.
 *
 * dtFailed: Length of the failed step.
 */
void TimeStepperAdaptive::SetUpperStep(const real_t dtFailed) {
    if (this->dtUpper > 0)
        this->dtUpper = min(this->dtUpper, dtFailed);
    else
        this->dtUpper = dtFailed;

    this->stepsSinceFailure = 0;
}

/**
 * Update the size of the time step 'dt' based on
 * the error due to the previous step.
 *
 * Returns 'true' if the step is accepted.
 */
bool TimeStepperAdaptive::UpdateStep() {
    CopySolution(&this->sol_full);

    bool converged = this->convChecker->IsConverged(this->sol_full, this->sol_full, this->sol_half, this->currentStep);
    const real_t *err = this->convChecker->GetErrorNorms();

    // Calculate maximum error
    real_t maxErr = 0;
    len_t maxErri = 0;
    for (len_t i = 0; i < this->nontrivials.size(); i++) {
        const real_t scale = this->convChecker->GetErrorScale(this->nontrivials[i]);

        // scale = 0 indicates that |x| = 0, which could be ok
        if (scale != 0 && maxErr < err[i]/scale) {
            maxErr = err[i]/scale;
            maxErri = i;
        }
    }

    real_t dt;
    step_limit limit = LIMIT_ERROR;
    if (this->constantStep) {      // "debug" mode
        dt = this->dt;
        converged = true;
        limit = LIMIT_CONSTANT;
    } else {
        // PI controller: after an accepted step, the error of the previous
        // accepted step is also used, which damps the changes of the time
        // step (and the cycles of increased and rejected steps near a
        // stability limit). Rejected steps, and the first accepted step,
        // only use the current error.
        const bool usePI = (converged && this->dtLastAccepted > 0);
        const real_t alpha = (usePI ? PI_ALPHA : 1.0) / ERROR_ORDER;
        const real_t beta  = PI_BETA / ERROR_ORDER;

        real_t fac;
        if (maxErr == 0)
            fac = STEP_MAX_INCREASE;
        else {
            fac = STEP_SAFETY_FACTOR / pow(maxErr, alpha);

            if (usePI)
                fac *= pow(max(this->errLastAccepted, PI_MIN_ERROR), beta);
        }

        // The step was rejected although no error exceeds its scale
        // (e.g. the error is not finite, or |x| = 0 while |dx| > 0)
        if (!converged && !(fac < 1))
            fac = STEP_MAX_DECREASE;

        // Do not increase the time step directly after a rejected step
        const real_t facMax = this->lastRejected ? 1.0 : STEP_MAX_INCREASE;
        if (fac >= facMax) {
            fac = facMax;
            limit = (this->lastRejected ? LIMIT_NO_INCREASE : LIMIT_MAX_INCREASE);
        } else if (fac <= STEP_MAX_DECREASE) {
            fac = STEP_MAX_DECREASE;
            limit = LIMIT_MAX_DECREASE;
        }

        dt = fac * this->dtInterval;

        if (converged) {
            if (this->dtUpper > 0) {
                this->stepsSinceFailure++;
                if (this->stepsSinceFailure > UPPER_HOLD_STEPS)
                    this->dtUpper *= UPPER_RELAXATION;
                if (this->stepsSinceFailure >= UPPER_MAX_STEPS)
                    this->dtUpper = 0;
            }
            this->dtLastAccepted = this->dtInterval;
            this->errLastAccepted = maxErr;
        }

        const real_t dtUnlimited = dt;
        dt = LimitByUpperStep(dt);
        if (dt < dtUnlimited)
            limit = LIMIT_UPPER;

        if (this->dtMax > 0 && dt > this->dtMax) {
            dt = this->dtMax;
            limit = LIMIT_DTMAX;
        }

        // ('dt' is still the time step of this interval, which may have
        // been shortened to reach the final time)
        if (!converged && this->dt <= this->dtMin) {
            this->abortRun = true;
            if (this->saveStepInfo) {
                int32_t ir = -1, multiple = -1, cell = -1;
                if (maxErr > 0)
                    LocateLargestChange(maxErri, ir, multiple, cell);
                RecordInterval(
                    OUTCOME_REJECTED, maxErr, (maxErr > 0 ? (int32_t)maxErri : -1),
                    ir, multiple, LIMIT_DTMIN, cell
                );
            }
            throw TimeStepperException(
                "The time step error is too large with the minimum "
                "time step (%e) at t = %e.",
                this->dtMin, this->tAccepted
            );
        }

        if (dt < this->dtMin) {
            dt = this->dtMin;
            limit = LIMIT_DTMIN;
        }
    }

    if (this->verbose) {
        DREAM::IO::PrintInfo(
            "[TimeStepper] max error:  %.6e  (for unknown '%s')\n"
            "[TimeStepper] step %s, dt %s:  %.6e  ->  %.6e%s",
            maxErr, this->convChecker->GetNonTrivialName(maxErri).c_str(),
            (converged?"ACCEPTED":"REJECTED"),
            ((dt < this->dtInterval)?"DECREASED":"INCREASED"),
            this->dtInterval, dt,
            (this->dtUpper > 0 ? "  (limited by upper step)" : "")
        );
    }

    this->lastRejected = !converged;
    this->dt = dt;

    if (this->saveStepInfo) {
        int32_t ir = -1, multiple = -1, unknown = -1, cell = -1;
        if (maxErr > 0) {
            unknown = (int32_t)maxErri;
            LocateLargestChange(maxErri, ir, multiple, cell);
        }
        RecordInterval(
            converged ? OUTCOME_ACCEPTED : OUTCOME_REJECTED,
            maxErr, unknown, ir, multiple, limit, cell
        );
    }

    return converged;
}

/**
 * Find the element of the given non-trivial unknown which differs the
 * most between the solutions of the two half steps and of the full step,
 * i.e. which contributes the most to its error estimate.
 *
 * iNontrivial: Index of the unknown among the non-trivial unknowns.
 * ir:          On return, the radial index of the element.
 * multiple:    On return, the multiple of the element (e.g. the ion
 *              charge state for the ion densities; 0 for unknowns with a
 *              single multiple).
 */
void TimeStepperAdaptive::LocateLargestChange(
    const len_t iNontrivial, int32_t &ir, int32_t &multiple, int32_t &cell
) {
    len_t offset = 0;
    for (len_t i = 0; i < iNontrivial; i++)
        offset += this->unknowns->GetUnknown(this->nontrivials[i])->NumberOfElements();

    FVM::UnknownQuantity *uq = this->unknowns->GetUnknown(this->nontrivials[iNontrivial]);
    const len_t N = uq->NumberOfElements();

    len_t imax = 0;
    real_t dmax = -1;
    for (len_t i = 0; i < N; i++) {
        const real_t d = std::abs(this->sol_full[offset+i] - this->sol_half[offset+i]);
        if (d > dmax) {
            dmax = d;
            imax = i;
        }
    }

    ElementPosition(iNontrivial, imax, ir, multiple, cell);
}

/**
 * Determine the radial index and multiple of an element of a non-trivial
 * unknown.
 *
 * iNontrivial: Index of the unknown among the non-trivial unknowns.
 * imax:        Index of the element among the elements of the unknown.
 * ir:          On return, the radial index of the element (-1 for
 *              scalar unknowns).
 * multiple:    On return, the multiple of the element (e.g. for the ion
 *              densities, the index over the charge states of all ion
 *              species; 0 for unknowns with a single multiple).
 * cell:        On return, the index of the momentum cell of the element
 *              on the momentum grid of its radius (-1 for fluid and
 *              scalar unknowns).
 */
void TimeStepperAdaptive::ElementPosition(
    const len_t iNontrivial, const len_t imax, int32_t &ir, int32_t &multiple,
    int32_t &cell
) {
    FVM::UnknownQuantity *uq = this->unknowns->GetUnknown(this->nontrivials[iNontrivial]);

    // Elements are ordered by multiple, then by cell; the cells of each
    // radius are those of its momentum grid (one cell for fluid unknowns)
    FVM::Grid *grid = uq->GetGrid();
    const len_t nCells = grid->GetNCells();
    multiple = (int32_t)(imax / nCells);

    // Scalar unknowns have no radius
    cell = -1;
    if (grid == this->eqsys->GetScalarGrid()) {
        ir = -1;
        return;
    }

    len_t c = imax % nCells;
    len_t i = 0;
    for (; i < grid->GetNr(); i++) {
        const len_t n = grid->GetMomentumGrid(i)->GetNCells();
        if (c < n)
            break;
        c -= n;
    }
    ir = (int32_t)i;

    if (i < grid->GetNr() && grid->GetMomentumGrid(i)->GetNCells() > 1)
        cell = (int32_t)c;
}

/**
 * Add the current interval to the record of intervals taken (if
 * enabled). The time step chosen for the next interval is 'dt'.
 */
void TimeStepperAdaptive::RecordInterval(
    const step_outcome outcome, const real_t error, const int32_t unknown,
    const int32_t ir, const int32_t multiple, const step_limit limit,
    const int32_t cell
) {
    if (!this->saveStepInfo)
        return;

    this->info_t.push_back(this->tIntervalStart);
    this->info_dt.push_back(this->dtInterval);
    this->info_dtNext.push_back(this->dt);
    this->info_error.push_back(error);
    this->info_outcome.push_back((int32_t)outcome);
    this->info_unknown.push_back(unknown);
    this->info_ir.push_back(ir);
    this->info_multiple.push_back(multiple);
    this->info_limit.push_back((int32_t)limit);
    this->info_cell.push_back(cell);
    this->info_theta.push_back(-1);
    this->info_thetaUnknown.push_back(-1);
    this->info_thetaIr.push_back(-1);
    this->info_thetaMultiple.push_back(-1);
    this->info_thetaCell.push_back(-1);

    this->intervalRecorded = true;
}

/**
 * Add the extrapolation factor of the kept solution, and the element which
 * limited it, to the record of the current (accepted) interval.
 */
void TimeStepperAdaptive::RecordExtrapolation(const real_t theta) {
    if (!this->saveStepInfo || !this->intervalRecorded || this->info_t.empty())
        return;

    int32_t unknown = (int32_t)this->thetaLimitElement, ir = -1, multiple = -1, cell = -1;
    if (this->thetaLimitElement >= 0) {
        // Find the non-trivial unknown of the element
        len_t offset = 0, k = 0;
        for (; k < this->nontrivials.size(); k++) {
            const len_t N = this->unknowns->GetUnknown(this->nontrivials[k])->NumberOfElements();
            if ((len_t)this->thetaLimitElement < offset + N)
                break;
            offset += N;
        }
        unknown = (int32_t)k;
        ElementPosition(k, (len_t)this->thetaLimitElement - offset, ir, multiple, cell);
    }

    this->info_theta.back() = theta;
    this->info_thetaUnknown.back() = unknown;
    this->info_thetaIr.back() = ir;
    this->info_thetaMultiple.back() = multiple;
    this->info_thetaCell.back() = cell;
}

/**
 * Record that the solver failed (an exception was thrown) in the current
 * interval. If the interval has already been recorded (e.g. as accepted,
 * when the exception came from the post-processing), that record is
 * updated instead of adding a new one; a rejected interval is still
 * recorded as rejected. The time step chosen for the next interval is 'dt'.
 */
void TimeStepperAdaptive::RecordFailure(const step_limit limit) {
    if (!this->saveStepInfo)
        return;

    if (this->intervalRecorded && !this->info_t.empty()) {
        if (this->info_outcome.back() != (int32_t)OUTCOME_REJECTED)
            this->info_outcome.back() = (int32_t)OUTCOME_FAILED;
        this->info_dtNext.back() = this->dt;
        this->info_limit.back() = (int32_t)limit;
    } else
        RecordInterval(OUTCOME_FAILED, -1, -1, -1, -1, limit);
}

/**
 * Write the record of the intervals taken to the output (if enabled).
 *
 * sf:   SFile object to write to.
 * name: Name of the group to write the data to.
 */
void TimeStepperAdaptive::SaveData(SFile *sf, const string& name) {
    if (!this->saveStepInfo)
        return;

    sf->CreateStruct(name);

    // Names of the non-trivial unknowns, indexed by 'unknown'
    string nontriv;
    for (len_t id : this->nontrivials)
        nontriv += this->unknowns->GetUnknown(id)->GetName() + ";";
    sf->WriteString(name + "/nontrivials", nontriv);

    const len_t n = this->info_t.size();
    if (n == 0)
        return;

    sf->WriteList(name + "/t", this->info_t.data(), n);
    sf->WriteList(name + "/dt", this->info_dt.data(), n);
    sf->WriteList(name + "/dt_next", this->info_dtNext.data(), n);
    sf->WriteList(name + "/error", this->info_error.data(), n);
    sf->WriteList(name + "/outcome", this->info_outcome.data(), n);
    sf->WriteList(name + "/unknown", this->info_unknown.data(), n);
    sf->WriteList(name + "/ir", this->info_ir.data(), n);
    sf->WriteList(name + "/multiple", this->info_multiple.data(), n);
    sf->WriteList(name + "/limit", this->info_limit.data(), n);
    sf->WriteList(name + "/cell", this->info_cell.data(), n);
    sf->WriteList(name + "/theta", this->info_theta.data(), n);
    sf->WriteList(name + "/theta_unknown", this->info_thetaUnknown.data(), n);
    sf->WriteList(name + "/theta_ir", this->info_thetaIr.data(), n);
    sf->WriteList(name + "/theta_multiple", this->info_thetaMultiple.data(), n);
    sf->WriteList(name + "/theta_cell", this->info_thetaCell.data(), n);
}

