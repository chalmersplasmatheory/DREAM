#ifndef _DREAM_RUNAWAY_PROBABILITY_HPP
#define _DREAM_RUNAWAY_PROBABILITY_HPP

#include <vector>
#include "DREAM/config.h"

namespace DREAM {
    class EquationSystem;

    /** Single-particle first passage on a frozen superthermal surface. */
    class RunawayProbability {
        EquationSystem *eqsys;
        len_t lower, upper;
        real_t pLower, pUpper;
        std::vector<real_t> background, probability, moment;

        void Rebuild(real_t);

    public:
        RunawayProbability(EquationSystem*, real_t, real_t, bool);
        const real_t *GetLower() const { return &pLower; }
        const real_t *GetUpper() const { return &pUpper; }
        const real_t *GetProbability(real_t t) { Rebuild(t); return probability.data(); }
        const real_t *GetTimeMoment(real_t t) { Rebuild(t); return moment.data(); }
    };
}

#endif
