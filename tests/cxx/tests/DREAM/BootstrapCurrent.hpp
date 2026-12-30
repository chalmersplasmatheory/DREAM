#pragma once

#include "UnitTest.hpp"

namespace DREAMTESTS::_DREAM {
    class BootstrapCurrent : public UnitTest {
    public:
        using UnitTest::UnitTest;
        bool Run(bool) override;
    };
}
