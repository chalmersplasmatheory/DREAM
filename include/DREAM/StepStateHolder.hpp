#ifndef _DREAM_STEP_STATE_HOLDER_HPP
#define _DREAM_STEP_STATE_HOLDER_HPP

#include "FVM/config.h"

namespace DREAM {
    /**
     * Interface of models which keep information from one time step to
     * the next (e.g. whether a transport is switched on). The information
     * is kept for each time step, labelled by the times at which the step
     * starts and ends, and a step uses that of the step which ended at the
     * solution it starts from.
     *
     * In a checked step of the adaptive time stepper, two half steps and a
     * single (full) step end at the same time. The time stepper then tells
     * the model which of them the kept solution comes from (the second half
     * step if it keeps the solution after the two half steps, or the
     * solution extrapolated from both). Before extrapolating, it asks the
     * model whether the solutions may be extrapolated: not if the model
     * switched (e.g. a transport on or off) at different times in the two,
     * so that they are not smooth in the time step.
     *
     * Models implementing this interface register themselves with
     * EquationSystem::AddStepStateHolder().
     */
    class StepStateHolder {
    public:
        virtual ~StepStateHolder() {}

        /**
         * The solution kept at time 'tEnd' is that of the step which
         * started at time 'tStart'. Steps from 'tEnd' use the information
         * of that step.
         */
        virtual void UseStepState(const real_t tStart, const real_t tEnd) = 0;

        /**
         * Solutions of a checked step of the adaptive time stepper, from
         * 'tStart' to 'tEnd' with the two half steps meeting at 'tHalf'.
         */
        class CheckedStep {
        public:
            const real_t tStart, tHalf, tEnd;

            CheckedStep(const real_t tStart, const real_t tHalf, const real_t tEnd)
                : tStart(tStart), tHalf(tHalf), tEnd(tEnd) {}
            virtual ~CheckedStep() {}

            // Elements of the unknown 'id' in the solution at the start of
            // the interval, after the two half steps, and after the single
            // step (nullptr if 'id' is not a non-trivial unknown)
            virtual const real_t *Start(const len_t id) const = 0;
            virtual const real_t *Half(const len_t id) const = 0;
            virtual const real_t *Full(const len_t id) const = 0;
        };

        /**
         * Returns 'false' if the solutions of the given checked step must
         * not be extrapolated (the solution after the two half steps is
         * then kept instead).
         */
        virtual bool AllowExtrapolation(const CheckedStep&) = 0;
    };
}

#endif/*_DREAM_STEP_STATE_HOLDER_HPP*/
