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
 * The step-doubling error estimate of backward Euler scales as dt^2, so the
 * time step proposed after a check is
 *
 *   dt_new = S * dt / err^(1/2),
 *
 * where 'err' is the largest error relative to the tolerance and 'S' is a
 * safety factor.
 */

#include <iostream>
#include <vector>
#include "DREAM/IO.hpp"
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
 */
TimeStepperAdaptive::TimeStepperAdaptive(
    const real_t tMax, const real_t dt0, FVM::UnknownQuantityHandler *uqh,
    EquationSystem *eqsys, vector<len_t>& nontrivials, vector<UnknownQuantityEquation*> *eqns,
	ConvergenceChecker *cc, int_t checkEvery, bool verbose, bool constantStep
) : TimeStepper(uqh, eqsys), tMax(tMax), dt(dt0), nontrivials(nontrivials),
  checkEvery(checkEvery), verbose(verbose), constantStep(constantStep) {
    
    this->stepsSinceCheck = checkEvery;

    if (cc == nullptr) {
        const real_t RELTOL = 1e-6;
        this->convChecker = new ConvergenceChecker(uqh, eqns, nontrivials, nullptr, RELTOL);
    } else
        this->convChecker = cc;

    // Initial guess is to solve system in a single step...
    if (dt > tMax)
        this->dt = this->tMax;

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
                this->currentStep++;
                stg = BeginInterval(false);
                break;

            case STAGE_FIRST_HALF:
                stg = STAGE_SECOND_HALF;
                this->currentTime = this->tAccepted + 0.5*this->dtInterval;
                break;

            case STAGE_SECOND_HALF:
                stg = STAGE_FULL;
                // Get solution due to two half steps
                CopySolution(&this->sol_half);
                RestoreInitialSolution(3);
                this->currentTime = this->tAccepted;
                break;

            case STAGE_FULL:
                if (this->stepSucceeded) {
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
    this->dtInterval = this->dt;
    this->tIntervalEnd = this->tAccepted + this->dtInterval;

    // Adjust for final time point (and avoid a final step which is
    // only a round-off error long)
    const real_t remaining = this->tMax - this->tAccepted;
    if (this->dtInterval >= remaining*(1-1e-10)) {
        this->dtInterval = remaining;
        this->tIntervalEnd = this->tMax;
    }

    if (this->tIntervalEnd <= this->tAccepted)
        throw TimeStepperException(
            "The time step (%e) is too short to advance the time %e.",
            this->dtInterval, this->tAccepted
        );

    this->currentTime = this->tAccepted;
    this->unknowns->SaveStep(this->tAccepted, false);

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
    // Maximum number of exceptions thrown since the last
    // accepted step?
    if (this->nExceptions >= MAX_STEPS_WITH_EXCEPTION) {
        DREAM::IO::PrintError("TimeStepper: Caught exception for the last time. Rethrowing...");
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

    this->solveFailed = true;
    this->stepSucceeded = false;

    // Since we have no way of determining how small the time
    // step should be (we just know that the current time step
    // is too large and crashes the solver), we simply multiply  
    // it by some ad-hoc factor <1
    this->dt = this->dtInterval*STEP_REDUCTION_AT_EXCEPTION;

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
    return (v || this->PythonIsTerminate());
#else
    return v;
#endif
}

/**
 * Returns 'true' if the result of the current time step
 * should be saved to the output.
 */
bool TimeStepperAdaptive::IsSaveStep() {
    return
        (this->currentStage == STAGE_NORMAL || this->currentStage == STAGE_FULL) &&
        this->stepSucceeded;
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
            return this->tAccepted + 0.5*this->dtInterval;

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
    if (this->currentStage == STAGE_FULL)
        this->stepSucceeded = UpdateStep();
    else
        this->stepSucceeded = (this->currentStage == STAGE_NORMAL);

    // The exception counter is only reset once a step has been
    // accepted, so that the retry budget covers the whole interval
    // (and not only the stage which failed)
    if (this->stepSucceeded) {
        this->tAccepted = this->tIntervalEnd;
        this->nExceptions = 0;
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
 * Returns 'true' if the tolerance should be checked before/while
 * taking the next time step.
 */
bool TimeStepperAdaptive::ShouldCheckError() {
    return (
        this->stepsSinceCheck >= this->checkEvery
    );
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
    if (this->constantStep) {      // "debug" mode
        dt = this->dt;
        converged = true;
    } else {
        // Optimal step for an error which scales as dt^ERROR_ORDER
        const real_t S = 0.95;      // Safety factor
        const real_t alpha = (this->INCLUDE_STEP_STABILIZER ? 0.7 : 1.0) / ERROR_ORDER;
        const real_t beta  = 0.4 / ERROR_ORDER;

        dt = S*this->dtInterval / pow(maxErr, alpha);

        if (this->INCLUDE_STEP_STABILIZER)
             dt *= pow(this->oldMaxErr, beta);
    }

    if (this->verbose) {
        DREAM::IO::PrintInfo(
            "[TimeStepper] max error:  %.6e  (for unknown '%s')\n"
            "[TimeStepper] step %s, dt %s:  %.6e  ->  %.6e",
            maxErr, this->convChecker->GetNonTrivialName(maxErri).c_str(),
            (converged?"ACCEPTED":"REJECTED"),
            ((dt < this->dtInterval)?"DECREASED":"INCREASED"),
            this->dtInterval, dt
        );
    }

    this->oldMaxErr = maxErr;
    this->dt = dt;

    return converged;
}

