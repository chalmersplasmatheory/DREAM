#ifndef _DREAM_STEP_HISTORY_HPP
#define _DREAM_STEP_HISTORY_HPP

#include "FVM/config.h"

namespace DREAM {
    /**
     * Values which a model keeps for each of its most recent time steps,
     * so that a step starts from the values of the step which ended at the
     * solution it starts from, also when time steps are retried (as by the
     * adaptive time stepper). Each entry holds 'size' values and is
     * labelled by the times at which its step starts and ends; the labels
     * are compared exactly.
     *
     * Storing the values of a step removes the entries of steps which were
     * discarded: those which end after the step starts, except those within
     * the step (the two half steps of a checked step of the adaptive time
     * stepper, which precede the single step over the same interval). When
     * the history is full, the entry which ends first is replaced.
     *
     * Pointers returned by the methods below are valid until the next call
     * to Store() or Clear().
     */
    class StepHistory {
    private:
        len_t capacity, size;
        len_t n = 0;
        real_t *tStart, *tEnd;
        // Entry of the step whose solution the adaptive time stepper kept,
        // among those ending at the same time
        bool *kept;
        // Order in which the entries were last stored
        len_t *order;
        len_t nStores = 0;
        real_t *data;

        void Copy(const len_t, const len_t);

    public:
        StepHistory(const len_t capacity, const len_t size);
        ~StepHistory();

        void Clear() { n = 0; }

        real_t *Store(const real_t tStart, const real_t tEnd);
        real_t *Find(const real_t tStart, const real_t tEnd);
        real_t *FindEnd(const real_t t);
        void MarkKept(const real_t tStart, const real_t tEnd);

        len_t Count() const { return n; }
        real_t StartTime(const len_t i) const { return tStart[i]; }
        real_t EndTime(const len_t i) const { return tEnd[i]; }
        real_t *Data(const len_t i) { return data + i*size; }
    };
}

#endif/*_DREAM_STEP_HISTORY_HPP*/
