#ifndef _DREAM_SOLVER_AVALANCHE_HPP
#define _DREAM_SOLVER_AVALANCHE_HPP

#include "DREAM/Solver/Solver.hpp"

namespace DREAM {
    class Settings;

    /**
     * Normalized avalanche mode at fixed E, or its marginal field at Gamma=0.
     * Only f_hot and (optionally) the external primary density are dynamic.
     * The plasma is frozen at initialization. No physical time step is taken.
     */
    class SolverAvalanche final : public Solver {
        using Vector = std::vector<real_t>;

        FVM::BlockMatrix jacobian;
        const bool marginal, external;
        const len_t maxiter;
        const real_t tolerance;
        len_t idF, idR, idE, n;
        Vector weight, mass, normalization;
        real_t t0 = 0, field = 0, gamma = 0, residual = 0, mirror = 0;
        real_t negativeFraction = 0, scalarChange = 0, shapeChange = 0, balance = 0;
        len_t iterations = 0;
        bool converged = false;

        void initialize_internal(len_t, std::vector<len_t>&) override;
        void BuildWeights();
        void Evaluate(const Vector&, Vector&);
        void FieldColumn(const Vector&, Vector&);
        real_t Normalize(Vector&) const;
        void AssembleShifted(real_t);
        void Iterate(Vector&, real_t);
        void Accept(Vector&);

        // These are populated only on explicit request.
        Vector value;
        real_t slope = 0, leftResidual = 0;
        void SolveAdjoint(const Vector&);
    public:
        SolverAvalanche(EquationSystem*, Settings*);
        static void ValidateSettings(EquationSystem*, Settings*);
        std::vector<len_t> ActiveUnknowns() const;

        const real_t *GetAvalancheValue() const { return value.data(); }
        const real_t *GetExternalValue() const { return &value[n]; }
        bool IsStationary() const override { return true; }
        bool HasSolution() const override { return converged; }
        void SetInitialGuess(const real_t*) override {}  // Read initialized unknowns in Solve().
        void Solve(real_t, real_t) override;
        void PrintTimings() override;
        void SaveTimings(SFile*, const std::string&) override;
        void WriteDataSFile(SFile*, const std::string&) override;
    };
}

#endif
