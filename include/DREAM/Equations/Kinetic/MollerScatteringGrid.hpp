#ifndef _DREAM_EQUATIONS_MOLLER_SCATTERING_GRID_HPP
#define _DREAM_EQUATIONS_MOLLER_SCATTERING_GRID_HPP

#include <vector>

#include "FVM/config.h"

namespace DREAM::FVM {
class MomentumGrid;
}

namespace DREAM {

/**
 * Positive interpolation in the scattering cosine chi = xi_star(p,p1).
 * Linear panels for resolved primaries, quadratic panels for sharp contacts
 * and constant panels for poles in a constant magnetic field.
 * Only the integrated weights and their indices survive initialization.
 */
class MollerScatteringGrid {
   public:
    // Number of angular panels per radian before geometry grading.
    static constexpr len_t DEFAULT_RESOLUTION = 40;

    // The weights of one angular sample at fixed outgoing momentum i.
    // The primary momenta k are consecutive, starting at firstPrimary.
    struct Group {
        len_t angular, firstPrimary, count, offset;
    };
    struct Weights {
        std::vector<len_t> rowOffsets;
        std::vector<Group> groups;
        std::vector<real_t> values;
    };

    MollerScatteringGrid(
        const FVM::MomentumGrid *, real_t pCutoff, real_t betaMax, len_t nXi,
        const FVM::MomentumGrid *fullPrimary = nullptr, len_t resolution = DEFAULT_RESOLUTION
    );

    const std::vector<real_t> &GetSamples() const { return samples; }
    bool IsQuadratic() const { return order == QUADRATIC; }
    Weights BuildWeights(const FVM::MomentumGrid *primary) const;

   private:
    class FluxMoments;

    const FVM::MomentumGrid *target;
    real_t pCutoff;
    std::vector<real_t> samples, edges;
    // A panel of degree d uses d+1 consecutive samples. The constant
    // case stores one interior point instead of sharing the endpoints.
    enum Order { CONSTANT, LINEAR, QUADRATIC } order;
    void
    BuildLinearGrid(real_t lower, real_t upper, real_t betaMax, len_t resolution, real_t poleAngle);

    void BuildQuadraticGrid(
        const std::vector<real_t> &contacts, len_t nXi, len_t resolution, bool poles
    );
    len_t IntegrateCell(
        const FluxMoments &, real_t lowerP, real_t upperP, std::vector<long double> &weights
    ) const;
};

} // namespace DREAM
#endif
