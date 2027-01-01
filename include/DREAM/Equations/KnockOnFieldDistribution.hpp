#ifndef _DREAM_EQUATIONS_KNOCK_ON_FIELD_DISTRIBUTION_HPP
#define _DREAM_EQUATIONS_KNOCK_ON_FIELD_DISTRIBUTION_HPP

#include "DREAM/Equations/KnockOnQuadrature.hpp"

namespace DREAM::FVM {
class RadialGrid;
}

namespace DREAM::KnockOnUtilities {

// Orbit integrals of 1, min(u-c,0) and max(u-c,0). Here u is the
// incident pitch at Bmin and c is the centre of its kinetic cell.
struct PitchMoments {
    real_t mass = 0, left = 0, right = 0;

    PitchMoments &operator+=(const PitchMoments &other) {
        mass += other.mass;
        left += other.left;
        right += other.right;
        return *this;
    }
    friend PitchMoments operator*(real_t a, const PitchMoments &p) {
        return {a * p.mass, a * p.left, a * p.right};
    }
};

/**
 * Distribution of beta = 1-Bmin/B with respect to J B dtheta on one
 * flux surface. PoleMass evaluates a CDF difference. CellMass integrates
 * the gyro probability over local primary pitch and the inverse CDF.
 * Both return the mass in a physical pitch interval, before division
 * by the receiving cell width or normalization of the whole column.
 */
class FieldDistribution {
    real_t betaMax, orbitScale;
    std::vector<real_t> cumulative;

    real_t ProbabilityBelow(real_t beta) const;
    real_t FieldAtProbability(real_t probability) const;

    template <typename Weight>
    auto IntegrateCell(
        real_t chi, Quadrature::Interval primary, Quadrature::Interval target, bool mirror,
        const Quadrature::GaussLegendreRule &fieldRule,
        const Quadrature::GaussLegendreRule &pitchRule, Weight weight
    ) const;

   public:
    FieldDistribution(const FVM::RadialGrid *, len_t ir, len_t fieldNodes);
    const std::vector<real_t>& GetCumulative() const { return cumulative; }
    real_t GetBetaMax() const { return betaMax; }
    // (2 pi)^2 int J B/Bmin dtheta, for comparison with native raw volumes.
    real_t GetOrbitScale() const { return orbitScale; }

    real_t PoleMass(real_t chi, real_t pole, Quadrature::Interval target) const;
    PitchMoments CellMoments(
        real_t chi, Quadrature::Interval primary, Quadrature::Interval target, bool mirror,
        const Quadrature::GaussLegendreRule &fieldRule,
        const Quadrature::GaussLegendreRule &pitchRule, real_t centre
    ) const;
    real_t CellMass(
        real_t chi, Quadrature::Interval primary, Quadrature::Interval target, bool mirror,
        const Quadrature::GaussLegendreRule &fieldRule,
        const Quadrature::GaussLegendreRule &pitchRule
    ) const;
};

} // namespace DREAM::KnockOnUtilities
#endif
