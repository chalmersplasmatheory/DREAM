#ifndef _DREAMTESTS_KINETIC_PRECONDITIONER_HPP
#define _DREAMTESTS_KINETIC_PRECONDITIONER_HPP

#include "UnitTest.hpp"

namespace DREAMTESTS::_DREAM {
    class KineticPreconditioner : public UnitTest {
      public:
        using UnitTest::UnitTest;
        bool Run(bool) override;
    };
} // namespace DREAMTESTS::_DREAM
#endif
