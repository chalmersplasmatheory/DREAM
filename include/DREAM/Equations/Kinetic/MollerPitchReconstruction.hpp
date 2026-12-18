#ifndef _DREAM_EQUATIONS_MOLLER_PITCH_RECONSTRUCTION_HPP
#define _DREAM_EQUATIONS_MOLLER_PITCH_RECONSTRUCTION_HPP

#include <vector>
#include "DREAM/Equations/KnockOnUtilities.hpp"

namespace DREAM {

/**
 * Recover nodal primary values from cell inventories. Incoming and outgoing
 * arrays use the compact pitch indexing of MollerDeltaAngleKernel.
 */
class MollerPitchReconstruction {
   public:
    enum Scheme { CONSTANT, LINEAR };
    void Build(
        const FVM::Grid *, len_t ir, const std::vector<len_t> &indices,
        const KnockOnUtilities::FieldDistribution &
    );
    void AddColumn(
        len_t l, const FVM::MomentumGrid *, const real_t *mass,
        const KnockOnUtilities::PitchSlopes &, real_t *matrix
    ) const;
    bool HasSolve() const { return !diagonal.empty(); }
    void SolveTranspose(real_t *row) const;
    void Solve(real_t *row) const;

   private:
    struct Side {
        len_t neighbour;
        real_t inverseWidth, mean, scale;
    };
    struct Cell {
        Side left, right;
    };
    std::vector<Cell> cells;
    std::vector<real_t> lower, diagonal, upper;
};
} // namespace DREAM
#endif
