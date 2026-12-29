/**
 * Implementation of the prescribed time stepper module.
 */

#include <cmath>
#include <cstdio>
#include <string>

#include "DREAM/TimeStepper/TimeStepperPrescribed.hpp"

using namespace DREAM;


/**
 * Constructor.
 */
TimeStepperPrescribed::TimeStepperPrescribed(
    const len_t ntimes, const real_t *t,
    FVM::UnknownQuantityHandler *u,
    EquationSystem *eqsys,
    const len_t nSaveSteps
) : TimeStepper(u, eqsys), nSaveSteps(nSaveSteps) {

    // Copy times to internal storage (ownership/lifetime safety).
    this->times.assign(t, t + ntimes);

    this->t0   = this->times.front();
    this->tMax = this->times.back();

    // Number of steps is one less than number of time points.
    this->Nt = (ntimes > 0 ? (ntimes - 1) : 0);

    InitSaveSteps();
}


/**
 * Returns the time of the most recently _completed_ time step.
 */
real_t TimeStepperPrescribed::CurrentTime() const {
    if (this->tIndex == 0)
        return this->t0;
    else
        return this->times[this->tIndex-1];
}


/**
 * Initialize the save-step checker.
 */
void TimeStepperPrescribed::InitSaveSteps() {
    if (this->nSaveSteps == 0)
        return;

    this->dSaveStep = real_t(this->Nt) / real_t(this->nSaveSteps);
    this->nextSaveStep = this->dSaveStep;
    this->nextSaveStep_l = round(this->nextSaveStep);   // >= 1
}


/**
 * Returns 'true' if the time stepper has reached the maximum time.
 */
bool TimeStepperPrescribed::IsFinished() {
    bool v = (this->tIndex >= this->Nt);
#ifdef DREAM_IS_PYTHON_LIBRARY
    return (v || this->PythonIsTerminate());
#else
    return v;
#endif
}


/**
 * Returns 'true' if the current time step should be saved to
 * the final output.
 */
bool TimeStepperPrescribed::IsSaveStep() {
    if (this->nSaveSteps == 0)
        return true;

    if (this->nextSaveStep_l == this->tIndex)
        return true;
    else
        return false;
}


/**
 * Returns the maximum time for this simulation.
 */
real_t TimeStepperPrescribed::MaxTime() const {
    return this->tMax;
}


/**
 * Returns the time of the next step.
 */
real_t TimeStepperPrescribed::NextTime() {
    this->tIndex++;

    // Update save step?
    if (this->nextSaveStep_l < this->tIndex) {
        this->nextSaveStep += this->dSaveStep;
        this->nextSaveStep_l = round(this->nextSaveStep);
    }

    // Print the target before the solver logs the iterations for this step.
    const real_t t = this->times[this->tIndex];
    if (solver && solver->Verbose()) {
        std::printf("Step " LEN_T_PRINTF_FMT " (t = %.5e, dt = %.5e)\n",
            tIndex, t, t - CurrentTime());
        std::fflush(stdout);
    }

    return t;
}


/**
 * Print current progress to stdout.
 */
void TimeStepperPrescribed::PrintProgress() {
    if (solver && solver->Verbose())
        return;

    const real_t t = times[tIndex];
    const real_t fraction = t / tMax;
    constexpr len_t width = 20;
    const len_t filled = static_cast<len_t>(fraction * width);
    const std::string bar = std::string(filled, '#') + std::string(width-filled, '-');
    std::printf("\r[%s] %6.2f%% (step " LEN_T_PRINTF_FMT ", t = %.5e, dt = %.5e)",
        bar.c_str(), 100*fraction, tIndex, t, t - CurrentTime());
    std::fflush(stdout);
}


/**
 * Validate the most recently taken time step.
 * (no validation needed for the prescribed time stepper...)
 */
void TimeStepperPrescribed::ValidateStep() {
}
