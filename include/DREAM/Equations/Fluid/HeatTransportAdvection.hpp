#ifndef _DREAM_EQUATIONS_HEAT_TRANSPORT_ADVECTION_HPP
#define _DREAM_EQUATIONS_HEAT_TRANSPORT_ADVECTION_HPP

#include <memory>
#include "FVM/Equation/AdvectionTerm.hpp"
#include "FVM/Interpolator1D.hpp"

namespace DREAM {
    class HeatTransportAdvection : public FVM::AdvectionTerm {
    private:
        std::unique_ptr<FVM::Interpolator1D> velocity;
        const len_t id_ncold;
        real_t time = 0;

    public:
        HeatTransportAdvection(FVM::Grid*, FVM::Interpolator1D*, FVM::UnknownQuantityHandler*);
        void Rebuild(real_t, real_t, FVM::UnknownQuantityHandler*) override;
        void SetPartialAdvectionTerm(len_t, len_t) override;
    };
}

#endif
