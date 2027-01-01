/**
 * Use magnetic field strength as the integration variable for Møller
 * scattering. Flux surface geometry enters through the distribution of
 * beta. The remaining integrals use only local kinematics.
 */
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "DREAM/DREAMException.hpp"
#include "DREAM/Equations/KnockOnUtilities.hpp"

namespace DREAM::KnockOnUtilities {
using Quadrature::GaussLegendreRule;
using Quadrature::Interval;
namespace {

template <typename Function>
auto IntegratePanel(real_t lower, real_t upper, const GaussLegendreRule &rule, Function fn) {
    using Result = decltype(fn(lower));
    if (upper <= lower)
        return Result{};
    const real_t width = upper - lower;
    Result sum{};
    for (len_t i = 0; i < rule.GetOrder(); ++i) {
        const real_t t = rule.GetMappedNode(i);
        const real_t x = t <= 0.5 ? lower + width * t : upper - width * (1 - t);
        sum += rule.GetMappedWeight(i) * fn(x);
    }
    return width * sum;
}

real_t LocalPitch(real_t face, real_t beta) {
    if (beta == 0)
        return face;
    return std::copysign(std::sqrt(std::max(real_t(0), (face * face - beta) / (1 - beta))), face);
}

// Largest dot product of two unit vectors with projections in the
// given intervals. If they overlap, the vectors can coincide. Otherwise
// the nearest endpoints and equal gyro angles give the upper bound.
real_t LargestCosine(Interval a, Interval b) {
    if (b.upper < a.lower)
        std::swap(a, b);
    if (a.upper >= b.lower)
        return 1;
    const real_t u = a.upper, v = b.lower;
    return u * v + std::sqrt((1 - u) * (1 + u) * (1 - v) * (1 + v));
}

/** At fixed field, |u/xi1| du = (1-beta) dxi1 on either primary branch.
 * The integrand in local primary pitch is consequently a bounded gyro probability. */
template <typename Weight>
auto LocalCellIntegral(
    real_t chi, real_t beta, Interval primary, Interval target, bool mirror,
    const GaussLegendreRule &pitchRule, Weight weight
) {
    using Result = decltype(weight(beta, chi, chi));
    const real_t lo = LocalPitch(primary.lower, beta), hi = LocalPitch(primary.upper, beta);
    const real_t a = LocalPitch(target.lower, beta), b = LocalPitch(target.upper, beta);
    if (hi <= lo || b <= a)
        return Result{};

    // The scattering cone meets a target face at chi*f +/- sin(theta*)*sin(theta_f).
    // Two endpoints and at most two contacts per face and sign.
    std::array<real_t, 10> cuts{lo, hi};
    len_t count = 2;
    const auto add = [&](real_t x) {
        if (x > lo && x < hi)
            cuts[count++] = x;
    };
    const real_t sinSquared = (1 - chi) * (1 + chi);
    for (real_t f : {a, b}) {
        const real_t spread = std::sqrt(sinSquared * (1 - f) * (1 + f));
        add(chi * f - spread);
        add(chi * f + spread);
        if (mirror) {
            add(-chi * f - spread);
            add(-chi * f + spread);
        }
    }
    std::sort(cuts.begin(), cuts.begin() + count);
    const auto probability = [&](real_t x) {
        real_t mass = AnalyticDelta::EvaluateXiIntegral(a, b, x, chi);
        if (mirror)
            mass += AnalyticDelta::EvaluateXiIntegral(a, b, x, -chi);
        return weight(beta, x, mass);
    };
    Result mass{};
    for (len_t i = 1; i < count; ++i)
        mass += IntegratePanel(cuts[i - 1], cuts[i], pitchRule, probability);
    return (1 - beta) * mass;
}
} // namespace

/**
 * Invert the field on both branches about Bmin. Add the positive measure
 * between consecutive level sets. Uniform spacing in asin(sqrt(beta/betaMax))
 * resolves the square-root behaviour at both smooth extrema.
 */
FieldDistribution::FieldDistribution(const FVM::RadialGrid *rg, len_t ir, len_t fieldNodes) {
    if (fieldNodes < 2)
        throw DREAMException("Boltzmann field distribution requires at least two nodes.");
    auto *fsa = rg->GetFluxSurfaceAverager();
    Quadrature::OrbitGeometry geometry(fsa, ir);
    betaMax = geometry.GetBetaMax();
    if (geometry.IsConstantField()) {
        orbitScale = 2 * M_PI * rg->GetVpVol(ir);
        return;
    }
    const real_t bMin = fsa->GetBmin(ir, FVM::FLUXGRIDTYPE_DISTRIBUTION);
    // The smooth geometry measure is independent of the angular quadrature orders.
    const GaussLegendreRule geometryRule(16);
    const auto weightedJacobian = [&](real_t theta) {
        real_t field, jacobian, radius, gradR2;
        fsa->GeometricQuantitiesAtTheta(
            ir, theta, field, jacobian, radius, gradR2, FVM::FLUXGRIDTYPE_DISTRIBUTION
        );
        return jacobian * std::max(real_t(1), field / bMin);
    };
    auto previous = geometry.InvertBeta(0);
    cumulative.resize(fieldNodes);
    long double integral = 0;
    for (len_t m = 1; m < fieldNodes; ++m) {
        const real_t sine = std::sin((M_PI / 2) * m / (fieldNodes - 1));
        const real_t beta = m + 1 == fieldNodes ? betaMax : betaMax * sine * sine;
        const auto roots = geometry.InvertBeta(beta);
        integral += IntegratePanel(roots.lower, previous.lower, geometryRule, weightedJacobian) +
                    IntegratePanel(previous.upper, roots.upper, geometryRule, weightedJacobian);
        cumulative[m] = integral;
        previous = roots;
    }
    if (!(integral > 0) || !std::isfinite(integral))
        throw DREAMException("Invalid weighted magnetic-field measure at radius %zu.", ir);
    orbitScale = 4 * M_PI * M_PI * integral;
    for (auto &value : cumulative)
        value /= integral;
    cumulative.back() = 1;
}

real_t FieldDistribution::ProbabilityBelow(real_t beta) const {
    if (beta < 0)
        return 0;
    if (beta >= betaMax)
        return 1;
    const real_t x = (2 / M_PI) * std::asin(std::sqrt(beta / betaMax)) * (cumulative.size() - 1);
    const len_t i = std::min(static_cast<len_t>(x), cumulative.size() - 2);
    return cumulative[i] + (x - i) * (cumulative[i + 1] - cumulative[i]);
}

real_t FieldDistribution::FieldAtProbability(real_t z) const {
    if (z <= 0)
        return 0;
    if (z >= 1)
        return betaMax;
    const auto right = std::upper_bound(cumulative.begin(), cumulative.end(), z);
    const len_t i = right - cumulative.begin() - 1;
    const real_t x = i + (z - cumulative[i]) / (cumulative[i + 1] - cumulative[i]);
    const real_t sine = std::sin((M_PI / 2) * x / (cumulative.size() - 1));
    return betaMax * sine * sine;
}

/**
 * For a field-aligned primary the local outgoing pitch is +/-chi.
 * Its squared reference pitch is chi^2 + beta (1-chi^2). Reflect the
 * negative pole so that the same increasing map applies on both branches.
 */
real_t FieldDistribution::PoleMass(real_t chi, real_t pole, Interval target) const {
    if (pole < 0)
        target = {-target.upper, -target.lower};
    if (target.upper <= 0)
        return 0;
    if (betaMax == 0 || chi == 1) {
        // Half-open ownership measured along the pole. chi=0 is the positive limit.
        const bool aboveLower = target.lower < chi || (chi == 0 && target.lower == 0);
        return aboveLower && chi <= target.upper ? 1 : 0;
    }
    const auto belowFace = [&](real_t face) {
        if (face <= 0)
            return real_t(0);
        return ProbabilityBelow(((face - chi) * (face + chi)) / ((1 - chi) * (1 + chi)));
    };
    return belowFace(target.upper) - belowFace(target.lower);
}

/**
 * Integrate in z = F(beta). Split at bounce and cone contacts before
 * evaluating beta = F^{-1}(z), so a narrow accessible interval cannot
 * disappear between quadrature nodes. A constant field has one atom.
 */
template <typename Weight>
auto FieldDistribution::IntegrateCell(
    real_t chi, Interval primary, Interval target, bool mirror, const GaussLegendreRule &fieldRule,
    const GaussLegendreRule &pitchRule, Weight weight
) const {
    using Result = decltype(weight(chi, chi, chi));
    const auto atField = [&](real_t beta) {
        return LocalCellIntegral(chi, beta, primary, target, mirror, pitchRule, weight);
    };

    const real_t reach = std::min(
        {betaMax, std::max(primary.lower * primary.lower, primary.upper * primary.upper),
         std::max(target.lower * target.lower, target.upper * target.upper)}
    );
    // A reference pitch moves monotonically towards zero as B rises.
    // Enclose both local cells for every reachable field before doing
    // the more expensive contact search and quadratures.
    const auto envelope = [&](Interval cell) -> Interval {
        return {
            std::min(cell.lower, LocalPitch(cell.lower, reach)),
            std::max(cell.upper, LocalPitch(cell.upper, reach))
        };
    };
    const Interval x = envelope(primary), y = envelope(target);
    const real_t upperCosine = LargestCosine(x, y);
    const real_t lowerCosine = -LargestCosine(x, {-y.upper, -y.lower});
    const real_t tol = 32 * std::numeric_limits<real_t>::epsilon();
    const auto outside = [&](real_t c) { return c < lowerCosine - tol || c > upperCosine + tol; };
    if (outside(chi) && (!mirror || outside(-chi)))
        return Result{};
    if (betaMax == 0)
        return atField(0);
    if (reach <= 0)
        return Result{};
    const real_t upper = ProbabilityBelow(reach);
    std::vector<real_t> cuts{0, upper};
    const auto add = [&](real_t beta) {
        if (beta > 0 && beta < reach)
            cuts.push_back(ProbabilityBelow(beta));
    };
    for (real_t u : {primary.lower, primary.upper}) {
        add(u * u);
        for (real_t f : {target.lower, target.upper}) {
            // Either local face can be clipped to zero at its bounce.
            for (auto level : Quadrature::ContactFieldLevels(u, f, chi, betaMax))
                add(level);
            if (u * u < f * f)
                for (auto level : Quadrature::ContactFieldLevels(f, u, chi, betaMax))
                    add(level);
        }
    }
    add(target.lower * target.lower);
    add(target.upper * target.upper);
    std::sort(cuts.begin(), cuts.end());
    const auto last = std::unique(cuts.begin(), cuts.end());
    Result mass{};
    for (auto it = cuts.begin() + 1; it != last; ++it)
        mass += IntegratePanel(*(it - 1), *it, fieldRule, [&](real_t z) {
            return atField(FieldAtProbability(z));
        });
    return mass;
}

real_t FieldDistribution::CellMass(
    real_t chi, Interval primary, Interval target, bool mirror, const GaussLegendreRule &fieldRule,
    const GaussLegendreRule &pitchRule
) const {
    return IntegrateCell(
        chi, primary, target, mirror, fieldRule, pitchRule,
        [](real_t, real_t, real_t mass) { return mass; }
    );
}

// All three moments use the same contacts, field nodes and gyro probabilities.
// Use the reference pitch when evaluating the trial functions, even though
// the quadrature is in local pitch x.
PitchMoments FieldDistribution::CellMoments(
    real_t chi, Interval primary, Interval target, bool mirror, const GaussLegendreRule &fieldRule,
    const GaussLegendreRule &pitchRule, real_t centre
) const {
    const auto weight = [centre](real_t beta, real_t x, real_t mass) -> PitchMoments {
        const real_t u = std::copysign(std::sqrt(beta + (1 - beta) * x * x), x);
        const real_t d = (u - centre) * mass;
        return {mass, std::min(real_t(0), d), std::max(real_t(0), d)};
    };
    return IntegrateCell(chi, primary, target, mirror, fieldRule, pitchRule, weight);
}
} // namespace DREAM::KnockOnUtilities
