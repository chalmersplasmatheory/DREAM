#ifndef _DREAMTESTS_FVM_XI_TRAPPED_PASSING_GRID_HPP
#define _DREAMTESTS_FVM_XI_TRAPPED_PASSING_GRID_HPP

#include <vector>
#include "UnitTest.hpp"

namespace DREAMTESTS::FVM {
    class XiTrappedPassingGrid : public UnitTest {
    public:
        XiTrappedPassingGrid(const std::string& name) : UnitTest(name) {}

        bool CheckFaces(
            const std::vector<real_t>&, const real_t, const len_t,
            const real_t, const real_t, const real_t, const len_t
        );
        bool TestUnrefined();
        bool TestRefined();
        bool TestInvalid();

        virtual bool Run(bool) override;
    };
}

#endif/*_DREAMTESTS_FVM_XI_TRAPPED_PASSING_GRID_HPP*/
