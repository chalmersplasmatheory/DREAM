#ifndef _DREAMTESTS_FVM_XI_BOUNDARY_LAYER_INSERTION_HPP
#define _DREAMTESTS_FVM_XI_BOUNDARY_LAYER_INSERTION_HPP

#include <string>
#include <vector>
#include "UnitTest.hpp"

namespace DREAMTESTS::FVM {
    class XiBoundaryLayerInsertion : public UnitTest {
    public:
        XiBoundaryLayerInsertion(const std::string& name) : UnitTest(name) {}

        bool CheckExact(
            const std::string&, const std::vector<real_t>&,
            const std::vector<real_t>&, const real_t, const std::vector<real_t>&
        );
        bool CheckProperties(
            const std::vector<real_t>&, const std::vector<real_t>&, const real_t, const bool
        );

        bool TestNoBoundaries();
        bool TestExact();
        bool TestProperties();
        bool TestSymmetryCheck();
        bool TestBoundaryLayerCheck();
        bool TestInvalid();

        virtual bool Run(bool) override;
    };
}

#endif/*_DREAMTESTS_FVM_XI_BOUNDARY_LAYER_INSERTION_HPP*/
