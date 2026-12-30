#ifndef _DREAM_TIME_STEPPER_ADAPTIVE_HPP
#define _DREAM_TIME_STEPPER_ADAPTIVE_HPP

#include <vector>
#include "DREAM/ConvergenceChecker.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "DREAM/TimeStepper/TimeStepper.hpp"

namespace DREAM {
    class TimeStepperAdaptive : public TimeStepper {
    private:
        // Final time, and the time step to use for the next interval
        real_t tMax, dt;
        // Maximum and minimum allowed time step (0 = no limit)
        real_t dtMax, dtMin;
        // Minimum time between two saved time steps (0 = save all),
        // and the time of the most recently saved step
        real_t minSaveDt, lastSaveTime=0;
        // Solution kept after an accepted checked step
        enum OptionConstants::timestepper_adaptive_accept accept;
        // Unknowns which must remain positive when extrapolating the
        // solution: an element of these may not drop below
        // EXTRAPOLATION_THRESHOLD times its value after the two half
        // steps.
        std::vector<len_t> nonNegativeUnknowns;
        // Current densities (j_re, j_hot) and the corresponding densities
        // (n_re, n_hot), for the negligible elements in the extrapolation
        std::vector<len_t> currentOfDensity, densityOfCurrent;
        const real_t EXTRAPOLATION_THRESHOLD=0.1;
        // Elements of the non-negative unknowns which are smaller than
        // EXTRAPOLATION_FLOOR times the largest element of their block (an
        // ion species for the ion densities and energies, the whole unknown
        // otherwise), or, for fluid unknowns, not larger than their absolute
        // tolerance, do not limit the extrapolation, and keep their value
        // after the two half steps. 'nonNegativeBlocks' holds the number of
        // elements of each block, for each non-negative unknown.
        const real_t EXTRAPOLATION_FLOOR=1e-10;
        std::vector<std::vector<len_t>> nonNegativeBlocks;
        // Time of the most recently accepted solution
        real_t tAccepted=0;
        // Start time of the solve currently being taken
        real_t currentTime=0;
        // Length, start and end time of the current interval
        real_t dtInterval=0, tIntervalStart=0, tIntervalEnd=0;
        // A final interval longer than the time step by at most this
        // fraction is taken in one step (instead of a last step which is
        // only a round-off error long)
        const real_t FINAL_STEP_TOLERANCE=1e-6;
        len_t currentStep = 1;

        // List of non-trivial unknowns
        std::vector<len_t> nontrivials;
        // Object used to evaluate norms of solution vectors
        ConvergenceChecker *convChecker;
        // Number of steps to take after checking for convergence
        len_t checkEvery = 0;
        // Number of time steps taken since last tolerance check
        len_t stepsSinceCheck;
        // Number of exceptions caught since the last interval which was
        // completed (accepted and post-processed)
        len_t nExceptions = 0;
        // True if the most recent solve threw an exception (and the
        // solution has been rolled back to the last accepted step)
        bool solveFailed = false;
        // True if the most recent attempt at the current interval was
        // rejected (or threw), in which case the time step may not be
        // increased when it is accepted
        bool lastRejected = false;
        // Set when the time stepper stops the simulation (a step of the
        // minimum length was rejected), so that the exception is not
        // handled as a solver failure
        bool abortRun = false;
        // Whether the Python terminate function stopped the simulation,
        // and the accepted time at which it was last evaluated
        bool terminated = false;
        real_t tTerminateChecked = -1;
        // True before the first time step has been taken
        bool firstStep = true;

        // Maximum number of times the solver may throw an exception
        // before a step is accepted, without us rethrowing it
        const len_t MAX_STEPS_WITH_EXCEPTION=5;
        // Factor by which the time step is reduced when an exception
        // is caught.
        const real_t STEP_REDUCTION_AT_EXCEPTION=0.2;
        // Safety factor applied to the estimated optimal time step
        const real_t STEP_SAFETY_FACTOR=0.9;
        // Maximum factors by which the time step may be increased and
        // decreased in a single update
        const real_t STEP_MAX_INCREASE=5.0;
        const real_t STEP_MAX_DECREASE=0.2;
        // Order of the local truncation error of the time discretization
        // (backward Euler: error ~ dt^2)
        const real_t ERROR_ORDER=2.0;
        // Exponents of the PI controller (times 1/ERROR_ORDER) for the error
        // of the current and of the previous accepted step, and the smallest
        // previous error used (Hairer & Wanner, Solving Ordinary
        // Differential Equations II, Sec. IV.2)
        const real_t PI_ALPHA=0.7, PI_BETA=0.4;
        const real_t PI_MIN_ERROR=1e-4;

        // Upper limit after a failure of the solver: the failed time step
        // 'dtUpper' is kept as an upper limit, and the time step is only
        // increased to the geometric mean of the last accepted time step and
        // 'dtUpper' (or kept, if they are closer than UPPER_MIN_RATIO). The
        // limit is kept fixed for UPPER_HOLD_STEPS accepted steps, then
        // increased by UPPER_RELAXATION per accepted step, and forgotten
        // after UPPER_MAX_STEPS accepted steps: each failure costs the
        // maximum number of solver iterations.
        const real_t UPPER_MIN_RATIO=1.5;
        const len_t UPPER_HOLD_STEPS=20;
        const real_t UPPER_RELAXATION=1.02;
        const len_t UPPER_MAX_STEPS=100;
        real_t dtUpper=0;           // 0 = no limit
        len_t stepsSinceFailure=0;
        // Length and error of the most recently accepted checked step
        real_t dtLastAccepted=0, errLastAccepted=0;
        // State of the step control at the start of the current interval
        // (the time step before any shortening to reach the final time,
        // and the quantities above). An exception may come after the step
        // has been checked (e.g. from the post-processing), and the
        // interval is then retried from this state.
        real_t dtStart=0, dtUpperStart=0, dtLastAcceptedStart=0, errLastAcceptedStart=0;
        len_t stepsSinceFailureStart=0;

        // Record of the intervals taken, written to the output if
        // 'saveStepInfo' is true. For each interval (in the order taken):
        // start time, length, the time step chosen for the next interval,
        // the outcome, and for checked steps the largest error relative to
        // its tolerance, the index (among the non-trivial unknowns) of the
        // unknown with that error, the radial index (-1 for scalar unknowns)
        // and multiple (e.g. for 'n_i', the index over the charge states of
        // all ion species) of its element with the largest change between
        // the two solutions, and what set the next time step. For kinetic
        // unknowns, the index of the momentum cell of the element (at its
        // radius) is also recorded (-1 for fluid and scalar unknowns).
        enum step_outcome {
            OUTCOME_UNCHECKED=0,    // Accepted without an error check
            OUTCOME_ACCEPTED=1,     // Error within the tolerance
            OUTCOME_REJECTED=2,     // Error larger than the tolerance
            OUTCOME_FAILED=3        // The solver failed
        };
        enum step_limit {
            LIMIT_NONE=0,           // Time step unchanged (unchecked step)
            LIMIT_ERROR=1,          // Set by the error (step-size controller)
            LIMIT_MAX_INCREASE=2,   // Largest increase in one update
            LIMIT_NO_INCREASE=3,    // No increase directly after a rejection
            LIMIT_MAX_DECREASE=4,   // Largest decrease in one update
            LIMIT_UPPER=5,          // Upper limit after a solver failure
            LIMIT_DTMAX=6,          // Maximum time step
            LIMIT_DTMIN=7,          // Minimum time step
            LIMIT_CONSTANT=8,       // Constant time step (debug mode)
            LIMIT_FAILURE=9         // Reduced after a solver failure
        };
        bool saveStepInfo = true;
        // Whether the current interval has already been recorded (an
        // exception may come after the interval was recorded, e.g. from
        // the post-processing of an accepted step)
        bool intervalRecorded = false;
        std::vector<real_t> info_t, info_dt, info_dtNext, info_error;
        std::vector<int32_t> info_outcome, info_unknown, info_ir, info_multiple, info_limit, info_cell;
        // Extrapolation factor of the kept solution (-1 if it was not
        // extrapolated), and the non-trivial unknown, radial index and
        // multiple of the element which limited it (unknown = -1 if no
        // element limited it, -2 if a model did not allow extrapolation)
        std::vector<real_t> info_theta;
        std::vector<int32_t> info_thetaUnknown, info_thetaIr, info_thetaMultiple, info_thetaCell;

        // Element which limited the extrapolation factor in the last call
        // to 'ExtrapolationFactor()' (index into the solution vector, or
        // one of the values below)
        static const int64_t THETA_NOT_LIMITED = -1;
        static const int64_t THETA_MODEL = -2;
        int64_t thetaLimitElement = THETA_NOT_LIMITED;

        // Set to true if the most recently taken time step was
        // accepted (i.e. if the two half-steps + the full step
        // resulted in an error which was smaller than the tolerance;
        // this flag is therefore always false if the stage is
        // 'FIRST_HALF' or 'SECOND_HALF'
        bool stepSucceeded = false;

        // If true, generates excessive output to stdout
        bool verbose = false;
        // Switch for overriding the adaptive stepping and forcing a
        // constant time step. This can be used to verify that the rest of
        // the code behaves well when the solution is updated by the
        // stepper.
        bool constantStep = false;

        // Flags for keeping track of where in the adaptive
        // stepping we are
        enum ts_stage {
            STAGE_NORMAL,        // Normal time stepping
            STAGE_FIRST_HALF,    // Taking first half-step
            STAGE_SECOND_HALF,   // Taking second half-step
            STAGE_FULL           // Taking full step (for later error comparison)
        };

        ts_stage currentStage = STAGE_NORMAL;

        // Total length of progress bar (including percentage)
        const len_t PROGRESSBAR_LENGTH = 80;

        len_t sol_size=0;
        // Initial solution (before taking the first half step)
        real_t *sol_init=nullptr;
        // Solution obtained by taking two half steps, each of size dt/2
        real_t *sol_half=nullptr;
        // Solution obtained by taking a single step of size dt
        real_t *sol_full=nullptr;
        // Elements which keep their value after the two half steps in
        // the extrapolated solution
        bool *keepHalf=nullptr;
        // Values of the externally iterated unknowns (e.g. the frozen
        // current coefficient) after the two half steps
        real_t *ext_half=nullptr;

        // PRIVATE METHODS
        ts_stage AdvanceStage();
        ts_stage BeginInterval(bool forceCheck);
        void AllocateSolutions(const len_t);
        void CopySolution(real_t**);
        void DeallocateSolutions();
        void StartFullStepFromHalfSteps();
        void RestoreInitialSolution(const len_t, bool pushinit=true);
        real_t LimitByUpperStep(const real_t);
        void SetUpperStep(const real_t);
        void AcceptSolution(const real_t*);
        real_t ExtrapolationFactor();
        void SetNonNegativeBlocks(EquationSystem*);
        const real_t *ElementsOf(const real_t*, const len_t) const;
        // Time at the end of the first half step of the current interval
        real_t HalfStepTime() const { return this->tAccepted + 0.5*this->dtInterval; }
        bool ShouldCheckError();
        bool UpdateStep();
        void LocateLargestChange(const len_t, int32_t&, int32_t&, int32_t&);
        void ElementPosition(const len_t, const len_t, int32_t&, int32_t&, int32_t&);
        void RecordExtrapolation(const real_t);
        void RecordInterval(
            const step_outcome, const real_t error=-1, const int32_t unknown=-1,
            const int32_t ir=-1, const int32_t multiple=-1,
            const step_limit limit=LIMIT_NONE, const int32_t cell=-1
        );
        void RecordFailure(const step_limit);

        const char *GetStageName(ts_stage);

    public:
        TimeStepperAdaptive(
            const real_t tMax, const real_t dt0, FVM::UnknownQuantityHandler*,
            EquationSystem*, std::vector<len_t>&, std::vector<UnknownQuantityEquation*>*,
			ConvergenceChecker*, int_t checkEvery=0, bool verbose=false, bool constantStep=false,
			const real_t dtMax=0, const real_t dtMin=0, const real_t minSaveDt=0,
			enum OptionConstants::timestepper_adaptive_accept accept=
				OptionConstants::TIMESTEPPER_ADAPTIVE_ACCEPT_EXTRAPOLATED,
			bool saveStepInfo=true
        );
        ~TimeStepperAdaptive();

        virtual real_t CurrentTime() const override;
        virtual void HandleException(FVM::FVMException&) override;
        virtual bool IsFinished() override;
        virtual bool IsSaveStep() override;
        virtual real_t MaxTime() const override;
        virtual real_t NextTime() override;
        virtual void ValidateStep() override;
        virtual void SaveData(SFile*, const std::string&) override;

        virtual void PrintProgress() override;
    };
}

#endif/*_DREAM_TIME_STEPPER_ADAPTIVE_HPP*/
