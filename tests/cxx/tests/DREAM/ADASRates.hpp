#ifndef _DREAMTESTS_DREAM_ADAS_RATES_HPP
#define _DREAMTESTS_DREAM_ADAS_RATES_HPP

#include <string>
#include "DREAM/ADASRateInterpolator.hpp"
#include "UnitTest.hpp"

namespace DREAMTESTS::_DREAM {
    class ADASRates : public UnitTest {
    public:
        ADASRates(const std::string& s) : UnitTest(s) {}

        bool CheckContinuityAtEdges();
        real_t MaxJumpAtEdges(DREAM::ADASRateInterpolator*, const len_t);

        virtual bool Run(bool) override;
    };
}

#endif/*_DREAMTESTS_DREAM_ADAS_RATES_HPP*/
