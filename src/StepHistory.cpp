/**
 * Values which a model keeps for each of its most recent time steps
 * (see include/DREAM/StepHistory.hpp).
 */

#include "DREAM/StepHistory.hpp"

using namespace DREAM;


/**
 * Constructor.
 *
 * capacity: Maximum number of steps kept.
 * size:     Number of values kept for each step.
 */
StepHistory::StepHistory(const len_t capacity, const len_t size)
    : capacity(capacity), size(size) {

    this->tStart = new real_t[capacity];
    this->tEnd   = new real_t[capacity];
    this->kept   = new bool[capacity];
    this->order  = new len_t[capacity];
    this->data   = new real_t[capacity*size];
}

/**
 * Destructor.
 */
StepHistory::~StepHistory() {
    delete [] this->tStart;
    delete [] this->tEnd;
    delete [] this->kept;
    delete [] this->order;
    delete [] this->data;
}

/**
 * Copy entry 'from' to entry 'to'.
 */
void StepHistory::Copy(const len_t from, const len_t to) {
    this->tStart[to] = this->tStart[from];
    this->tEnd[to]   = this->tEnd[from];
    this->kept[to]   = this->kept[from];
    this->order[to]  = this->order[from];
    for (len_t i = 0; i < size; i++)
        this->data[to*size+i] = this->data[from*size+i];
}

/**
 * Returns the storage for the values of the step from 'ts' to 'te': the
 * entry of the same step if there is one, and otherwise a new entry (whose
 * values are to be set by the caller). Entries of discarded steps are
 * removed first.
 */
real_t *StepHistory::Store(const real_t ts, const real_t te) {
    // Remove the entries of discarded steps
    len_t m = 0;
    for (len_t i = 0; i < n; i++) {
        if (tEnd[i] > ts && !(tStart[i] >= ts && tEnd[i] <= te))
            continue;
        if (m != i)
            Copy(i, m);
        m++;
    }
    n = m;

    len_t idx = n;
    for (len_t i = 0; i < n; i++)
        if (tStart[i] == ts && tEnd[i] == te)
            idx = i;

    if (idx == n) {
        if (n == capacity) {
            // Replace the entry which ends first
            idx = 0;
            for (len_t i = 1; i < n; i++)
                if (tEnd[i] < tEnd[idx] || (tEnd[i] == tEnd[idx] && order[i] < order[idx]))
                    idx = i;
        } else
            n++;

        tStart[idx] = ts;
        tEnd[idx]   = te;
        kept[idx]   = false;
    }

    order[idx] = nStores++;
    return data + idx*size;
}

/**
 * Returns the values of the step from 'ts' to 'te', or nullptr if they
 * are not kept.
 */
real_t *StepHistory::Find(const real_t ts, const real_t te) {
    for (len_t i = 0; i < n; i++)
        if (tStart[i] == ts && tEnd[i] == te)
            return data + i*size;

    return nullptr;
}

/**
 * Returns the values of the step which ended at time 't', or nullptr if
 * none are kept. If several steps ended at 't', the values of the step
 * marked as kept are returned, and otherwise those stored most recently.
 */
real_t *StepHistory::FindEnd(const real_t t) {
    len_t idx = n;
    for (len_t i = 0; i < n; i++) {
        if (tEnd[i] != t)
            continue;
        if (idx == n || (kept[i] && !kept[idx]) ||
            (kept[i] == kept[idx] && order[i] > order[idx]))
            idx = i;
    }

    return (idx == n ? nullptr : data + idx*size);
}

/**
 * Mark the step from 'ts' to 'te' as the one whose solution was kept at
 * time 'te' (and no other step ending at 'te').
 */
void StepHistory::MarkKept(const real_t ts, const real_t te) {
    for (len_t i = 0; i < n; i++)
        if (tEnd[i] == te)
            kept[i] = (tStart[i] == ts);
}
