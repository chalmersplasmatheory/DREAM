#ifndef _DREAM_EQUATIONS_RECHESTER_ROSENBLUTH_TRANSMISSION_HPP
#define _DREAM_EQUATIONS_RECHESTER_ROSENBLUTH_TRANSMISSION_HPP

#include <functional>
#include <vector>
#include "FVM/Equation/BoundaryCondition.hpp"
#include "FVM/Equation/DiffusionTerm.hpp"

namespace DREAM {
    class PitchScatterFrequency;

    /**
     * Transmission at the end of a passing interval at fixed |xi0|.
     * The ordinary radial stencil carries the even flux. This condition
     * adds the local exchange between the two passing signs.
     */
    class RechesterRosenbluthTransmission : public FVM::BC::BoundaryCondition {
    private:
        struct Crossing {
            len_t ir, face, plus, minus;  // passing centre, radial face, pitch cells
            real_t distance, spacing, resistance;
            // A closed face has spacing=0 and only exchanges the two signs.
            std::vector<real_t> exchange, dg;
        };
        std::vector<Crossing> crossings;
        PitchScatterFrequency *nuD;
        len_t id_ncold, id_Tcold, id_ions, nIons;

        void AddExchange(const std::function<void(len_t,len_t,real_t)>&) const;
        real_t Inventory(len_t, len_t, len_t) const;

    public:
        RechesterRosenbluthTransmission(FVM::Grid*, PitchScatterFrequency*, FVM::UnknownQuantityHandler*, bool);

        virtual bool GridRebuilt() override;
        // The RR term calls this with its current perturbation on each rebuild.
        void AddCoefficients(FVM::DiffusionTerm&, const real_t*, real_t);
        virtual bool Rebuild(real_t, FVM::UnknownQuantityHandler*) override { return false; }
        virtual len_t GetNumberOfNonZerosPerRow() const override { return 1; }
        // A passing row uses the local background. A trapped row can
        // receive flux from at most two neighbouring passing centres.
        virtual len_t GetNumberOfNonZerosPerRow_jac() const override { return 1+2*(2+nIons); }

        virtual bool AddToJacobianBlock(len_t, len_t, FVM::Matrix*, const real_t*) override;
        virtual void AddToMatrixElements(FVM::Matrix*, real_t*) override;
        virtual void AddToVectorElements(real_t*, const real_t*) override;
        virtual bool SetJacobianBlock(len_t, len_t, FVM::Matrix*, const real_t*) override { return false; }
        virtual void SetMatrixElements(FVM::Matrix*, real_t*) override {}
        virtual void SetVectorElements(real_t*, const real_t*) override {}
    };
}

#endif
