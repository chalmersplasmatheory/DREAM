/**
 * Implementation of routines common for all TimeStepper classes.
 */

#include <iostream>
#include <string>
#include "DREAM/IO.hpp"
#include "DREAM/EquationSystem.hpp"
#include "DREAM/TimeStepper/TimeStepper.hpp"


using namespace DREAM;


/**
 * Destructor.
 */
TimeStepper::~TimeStepper() {
    delete [] this->terminateIDs;
    delete [] this->terminateOp;
    delete [] this->terminateMeasure;
    delete [] this->terminateIndex;
    delete [] this->terminateThreshold;
    delete [] this->terminateTmin;
}

/**
 * Set the conditions for terminating the time stepping. The
 * simulation stops after the first accepted step for which any
 * of the conditions is met. This object takes ownership of the
 * arrays.
 *
 * n:         Number of conditions.
 * ids:       IDs of the unknowns to check.
 * op:        Whether to stop when the value is above or below the threshold.
 * measure:   How to turn the elements of the unknown into one value.
 * index:     Element to check (only used with MEASURE_INDEX).
 * threshold: Threshold values.
 * tmin:      Times before which the conditions are not checked.
 */
void TimeStepper::SetTerminateConditions(
    const len_t n, len_t *ids, enum OptionConstants::timestepper_terminate_op *op,
    enum OptionConstants::timestepper_terminate_measure *measure,
    len_t *index, real_t *threshold, real_t *tmin
) {
    delete [] this->terminateIDs;
    delete [] this->terminateOp;
    delete [] this->terminateMeasure;
    delete [] this->terminateIndex;
    delete [] this->terminateThreshold;
    delete [] this->terminateTmin;

    this->nTerminate = n;
    this->terminateIDs = ids;
    this->terminateOp = op;
    this->terminateMeasure = measure;
    this->terminateIndex = index;
    this->terminateThreshold = threshold;
    this->terminateTmin = tmin;
}

/**
 * Returns 'true' if any of the termination conditions given in
 * the settings is met by the current values of the unknowns.
 *
 * t: Time of the current values of the unknowns.
 */
bool TimeStepper::IsTerminateConditionMet(const real_t t) {
    for (len_t i = 0; i < this->nTerminate; i++) {
        if (t < this->terminateTmin[i])
            continue;

        FVM::UnknownQuantity *uqty = this->unknowns->GetUnknown(this->terminateIDs[i]);
        const real_t *data = uqty->GetData();
        const len_t N = uqty->NumberOfElements();

        real_t v;
        switch (this->terminateMeasure[i]) {
            case OptionConstants::TIMESTEPPER_TERMINATE_MEASURE_MAX:
                v = data[0];
                for (len_t j = 1; j < N; j++)
                    if (data[j] > v) v = data[j];
                break;

            case OptionConstants::TIMESTEPPER_TERMINATE_MEASURE_MIN:
                v = data[0];
                for (len_t j = 1; j < N; j++)
                    if (data[j] < v) v = data[j];
                break;

            case OptionConstants::TIMESTEPPER_TERMINATE_MEASURE_INDEX:
                v = data[this->terminateIndex[i]];
                break;

            case OptionConstants::TIMESTEPPER_TERMINATE_MEASURE_MEAN:
                // Scalar quantity, or one value per radial cell
                // (checked when the settings are loaded)
                if (N == 1)
                    v = data[0];
                else {
                    // Cell volumes V' dr, as in 'integral()' of the
                    // Python output. (Not 'FVM::Grid::Integral()', which
                    // on a fluid grid includes a factor 2*pi from the
                    // momentum-space Jacobian.)
                    FVM::RadialGrid *rg = uqty->GetGrid()->GetRadialGrid();
                    const real_t *VpVol = rg->GetVpVol();
                    const real_t *dr = rg->GetDr();
                    real_t vol = 0;
                    v = 0;
                    for (len_t ir = 0; ir < N; ir++) {
                        v += data[ir] * VpVol[ir] * dr[ir];
                        vol += VpVol[ir] * dr[ir];
                    }
                    v /= vol;
                }
                break;

            default:
                throw TimeStepperException(
                    "Unrecognized measure in termination condition: %d.",
                    this->terminateMeasure[i]
                );
        }

        bool met;
        if (this->terminateOp[i] == OptionConstants::TIMESTEPPER_TERMINATE_ABOVE)
            met = (v > this->terminateThreshold[i]);
        else
            met = (v < this->terminateThreshold[i]);

        if (met) {
            // (end the progress output line first)
            std::cout << std::endl;
            DREAM::IO::PrintInfo(
                "TimeStepper: Termination condition met for '%s' (%e %s %e). Stopping time stepping.",
                uqty->GetName().c_str(), v,
                (this->terminateOp[i] == OptionConstants::TIMESTEPPER_TERMINATE_ABOVE ? ">" : "<"),
                this->terminateThreshold[i]
            );
            return true;
        }
    }

    return false;
}


/**
 * Calls a previously provided Python routine to determine
 * whether or not time stepping should continue.
 */
bool TimeStepper::PythonIsTerminate() {
    if (this->python_terminate_func != nullptr && this->python_caller != nullptr)
        return this->python_caller(this->python_terminate_func, this->eqsys->GetSimulation());
    else
        return false;
}

/**
 * Check if a given unknown contains negative elements.
 */
bool TimeStepper::CheckNegative(const std::string& name) {
    len_t uqtyid = unknowns->GetUnknownID(name);

    if (unknowns->HasUnknown(name)) {
        FVM::UnknownQuantity *uqty = unknowns->GetUnknown(uqtyid);
        const real_t *data = uqty->GetData();
        for (len_t i = 0; i < uqty->NumberOfElements(); i++)
            if (data[i] < 0)
                return true;
    }

    return false;
}

/**
 * This method is called when an exception was thrown while
 * the next time step was being taken. In the constant time
 * stepper, we choose to forward this exception and just indicate
 * to the user that it might be due to the time step being too
 * short.
 *
 * ex: The exception that was caught.
 */
void TimeStepper::HandleException(FVM::FVMException &ex) {
    DREAM::IO::PrintError("TimeStepper: Exception caught during time stepping.");
    DREAM::IO::PrintError("TimeStepper: Perhaps the exception could be avoided by decreasing the time step length?");

//    if (CheckNegative(OptionConstants::UQTY_ION_SPECIES))
//        DREAM::IO::PrintError("TimeStepper: Ion density 'n_i' is negative.");
    if (CheckNegative(OptionConstants::UQTY_N_COLD))
        DREAM::IO::PrintError("TimeStepper: Cold electron density 'n_cold' is negative.");
    if (CheckNegative(OptionConstants::UQTY_T_COLD))
        DREAM::IO::PrintError("TimeStepper: Cold electron temperature 'T_cold' is negative.");

    throw ex;
}

