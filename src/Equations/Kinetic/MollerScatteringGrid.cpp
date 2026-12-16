/**
 * Integrate the angular reconstruction against the Møller flux.
 * See the large-angle collision operator in doc/notes/theory.tex.
 */
#include "DREAM/Equations/Kinetic/MollerScatteringGrid.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>

#include "DREAM/DREAMException.hpp"
#include "DREAM/Equations/KnockOnUtilities.hpp"

using namespace DREAM;
namespace K = KnockOnUtilities::Kinematics;
namespace Q = KnockOnUtilities::Quadrature;

namespace {
using Wide = long double;

constexpr real_t minimumPitchScale = 0.25;
// Below this angle the polar cell limits every step of the default
// linear table, independently of the magnetic geometry.
constexpr real_t narrowPoleAngle = minimumPitchScale / MollerScatteringGrid::DEFAULT_RESOLUTION;

// A polar primary cell spans a cap of this angular radius. Between
// successive samples its outgoing cones must overlap at both poles.
real_t PolarCellAngle(const FVM::MomentumGrid *primary) {
    if (!primary || primary->GetNp2() < 2)
        return M_PI / 2;
    const real_t left = primary->GetP2_f(1);
    const real_t right = primary->GetP2_f(primary->GetNp2() - 1);
    return std::acos(std::min(real_t(1), std::max(-left, right)));
}

// On a fine pitch grid the cone edges of even one narrow primary cell
// can introduce hundreds of contacts. Compare the number of angular
// columns before building either table. Keep the choice fixed when K
// changes so that a convergence scan refines the same interpolant.
bool PreferLinearGrid(const std::vector<real_t> &contacts, real_t poleAngle) {
    if (poleAngle <= 0)
        return false;
    const real_t span = std::acos(contacts.front()) - std::acos(contacts.back());
    const real_t linear = std::ceil(span / poleAngle);
    len_t quadratic = 0;
    for (len_t m = 1; m < contacts.size(); ++m) {
        const real_t gap = std::acos(contacts[m - 1]) - std::acos(contacts[m]);
        quadratic += std::max<len_t>(1, std::ceil(gap * MollerScatteringGrid::DEFAULT_RESOLUTION));
    }
    // Both tables share endpoints. Each quadratic panel also needs a midpoint.
    return linear <= 2 * quadratic;
}

std::vector<real_t> AngularKnots(
    const FVM::MomentumGrid *grid, real_t cutoff, real_t betaMax, const FVM::MomentumGrid *primary,
    bool automatic, bool contacts
) {
    // All models use the same envelope, including infinite primary energy.
    // At fixed outgoing p: chi_min=p/(gamma+1), chi_max=sqrt(gamma/(gamma+1)).
    const real_t lowerP = std::max(cutoff, grid->GetP1_f(0));
    const real_t upperP = grid->GetP1_f(grid->GetNp1());
    if (upperP <= lowerP)
        return {};
    const real_t loRapidity = std::asinh(lowerP) / 2;
    const real_t hiRapidity = std::asinh(std::sqrt(std::hypot(real_t(1), upperP)));
    const real_t lower = std::tanh(loRapidity), upper = std::tanh(hiRapidity);
    std::vector<real_t> knots{lower, upper};
    if (!contacts)
        return knots;

    // A pole crosses a pitch face first at Bmax and last at Bmin.
    // Include both contacts and the boundary introduced by trapped folding.
    const auto addFace = [&](real_t face) {
        const real_t f = std::abs(face);
        if (f > lower && f < upper)
            knots.push_back(f);
        if (betaMax > 0 && f * f > betaMax) {
            const real_t contact = std::sqrt((f * f - betaMax) / (1 - betaMax));
            if (contact > lower && contact < upper)
                knots.push_back(contact);
        }
    };
    for (len_t j = 0; j <= grid->GetNp2(); ++j)
        addFace(grid->GetP2_f(j));
    addFace(std::sqrt(betaMax));
    // A very narrow primary cell near a pole has two cone edges close
    // to each pole contact. Resolve these edges if their angular offset
    // is below half a typical target pitch angle. On automatic meshes
    // also include every face that triggered the narrow-pole fallback.
    if (primary) {
        const real_t resolution =
            std::max(M_PI / (2 * grid->GetNp2()), automatic ? narrowPoleAngle : real_t(0));
        const auto addCone = [&](real_t u, real_t beta) {
            if (u * u <= beta)
                return;
            const real_t x = std::sqrt((u * u - beta) / (1 - beta));
            for (len_t j = 0; j <= grid->GetNp2(); ++j) {
                const real_t f = grid->GetP2_f(j);
                if (f * f < beta)
                    continue;
                const real_t y = std::sqrt((f * f - beta) / (1 - beta));
                const real_t spread = std::sqrt((1 - x) * (1 + x) * (1 - y) * (1 + y));
                for (real_t c : {std::abs(x * y - spread), std::abs(x * y + spread)})
                    if (c > lower && c < upper)
                        knots.push_back(c);
            }
        };
        for (len_t l = 1; l < primary->GetNp2(); ++l) {
            const real_t u = std::abs(primary->GetP2_f(l));
            if (std::acos(u) >= resolution)
                continue;
            addCone(u, 0);
            if (betaMax > 0)
                addCone(u, betaMax);
        }
    }
    std::sort(knots.begin(), knots.end());
    knots.erase(std::unique(knots.begin(), knots.end()), knots.end());
    return knots;
}

} // namespace

/**
 * Compute flux differences and their first two moments in chi.
 * Form the differences analytically, since subtracting two primitives can
 * lose all significant digits in a clipped cell. The common prefactor
 * cancels when the weights of each (i,k) pair are normalized.
 *
 * With eta = (gamma1-1)/(gamma1+1), the dimensionless primitive is
 *   s = A/(1-chi^2) - B/chi^2 - C log(chi^2/(1-chi^2)) + D/(1-eta chi^2).
 * Keep 1-eta separately for relativistic primaries.
 */
class MollerScatteringGrid::FluxMoments {
    Wide eta, oneMinusEta, A, B, C, D;
    bool infinite;

   public:
    explicit FluxMoments(real_t p1) : infinite(std::isinf(p1)) {
        const Wide gamma = std::hypot(Wide(1), Wide(p1));
        eta = infinite ? 1 : std::pow(Wide(p1) / (gamma + 1), 2);
        oneMinusEta = infinite ? 0 : 2 / (gamma + 1);
        A = std::pow(oneMinusEta * (1 + eta), 2) / (8 * eta * eta);
        B = std::pow(1 + eta, 2) / (8 * eta * eta);
        C = (1 + 3 * eta) * oneMinusEta * oneMinusEta / (8 * eta * eta);
        D = oneMinusEta * oneMinusEta / (2 * eta);
    }
    real_t Cosine(real_t p) const {
        return (Wide(p) / (std::hypot(Wide(1), Wide(p)) + 1)) / std::sqrt(eta);
    }
    // Integrals of ds, chi ds and chi^2 ds over [a,b].
    struct Moments {
        Wide mass, first, second;
    };
    Moments Integrate(Wide a, Wide b) const {
        const Wide h = b - a;
        if (infinite)
            return {h * (a + b) / (2 * a * a * b * b), h / (a * b), std::log1p(h / a)};
        const Wide la = (1 - a) * (1 + a), lb = (1 - b) * (1 + b);
        const Wide ta = la + oneMinusEta * a * a, tb = lb + oneMinusEta * b * b;
        const Wide oneMinusAB = (1 - a) + a * (1 - b);
        const Wide v = h * (a + b);
        const Wide logX = std::log1p(h / a), logL = std::log1p(v / lb);
        const Wide logDifference = 2 * logX + logL;
        const Wide atanhDifference = std::atanh(h / oneMinusAB);
        const Wide etaDifference =
            std::atanh(std::sqrt(eta) * h / (oneMinusAB + oneMinusEta * a * b)) / std::sqrt(eta);
        const Wide mass =
            h * (a + b) * (A / (la * lb) + B / (a * a * b * b) + D * eta / (ta * tb)) -
            C * logDifference;
        const Wide first = h * (A * (1 + a * b) / (la * lb) + 2 * B / (a * b) +
                                D * (1 + eta * a * b) / (ta * tb)) -
                           (A + 2 * C) * atanhDifference - D * etaDifference;
        // The primitive of chi^2 ds contains the same rational terms
        // as s, with log(1-chi^2) and log(1-eta chi^2) corrections.
        const Wide second = A * v / (la * lb) - (A + C) * logL + 2 * B * logX +
                            D * (v / (ta * tb) - std::log1p(eta * v / tb) / eta);
        return {mass, first, second};
    }
    // d(S/kappa)/dchi. Used only for a numerically ill-conditioned moment.
    Wide Density(Wide x) const {
        if (infinite)
            return 1 / (x * x * x);
        const Wide l = (1 - x) * (1 + x), t = l + oneMinusEta * x * x;
        return 2 * x * (A / (l * l) + B / (x * x * x * x) + D * eta / (t * t)) - 2 * C / (x * l);
    }
};

MollerScatteringGrid::MollerScatteringGrid(
    const FVM::MomentumGrid *target, real_t pCutoff, real_t betaMax, len_t nXi,
    const FVM::MomentumGrid *fullPrimary, len_t resolution
)
    : target(target), pCutoff(pCutoff), order(QUADRATIC) {
    if (!target || resolution == 0 || nXi == 1 || !(pCutoff > 0) || !(betaMax >= 0 && betaMax < 1))
        throw DREAMException("MollerScatteringGrid: invalid grid, cutoff or field range.");

    // Finite primary cells smooth the steps of the pole kernel. Use
    // contacts for an exceptionally thin cap only if they save work.
    // Explicit nxi settings retain the previous contact construction.
    const real_t poleAngle = PolarCellAngle(fullPrimary);
    const bool automaticFull = fullPrimary && nXi == 0;
    if (!fullPrimary && betaMax == 0)
        order = CONSTANT;
    else if (automaticFull && poleAngle >= narrowPoleAngle)
        order = LINEAR;

    auto contacts = AngularKnots(target, pCutoff, betaMax, fullPrimary, nXi == 0, order != LINEAR);
    if (contacts.size() < 2)
        return;

    if (automaticFull && order == QUADRATIC && PreferLinearGrid(contacts, poleAngle))
        order = LINEAR;

    if (order == LINEAR)
        BuildLinearGrid(contacts.front(), contacts.back(), betaMax, resolution, poleAngle);
    else if (order == QUADRATIC)
        BuildQuadraticGrid(contacts, nXi, resolution, !fullPrimary);
    else {
        // The entire open interval has one pole column. If no interior
        // float exists, its right endpoint belongs to it by convention.
        edges = std::move(contacts);
        for (len_t m = 1; m < edges.size(); ++m) {
            const real_t mid = edges[m - 1] + (edges[m] - edges[m - 1]) / 2;
            samples.push_back(mid > edges[m - 1] ? mid : edges[m]);
        }
    }
}

/**
 * At a pole the largest reference pitch reached at scattering cosine
 * chi is sqrt(chi^2 + betaMax*(1-chi^2)). Use this scale to grade the
 * step in acos(chi). Low-energy births need the finest sampling in a
 * cylinder. Orbit averaging broadens the kernel in a varying field.
 * A primary cap of half-angle delta illuminates outgoing polar angles
 * between alpha-delta and alpha+delta, clipped at the poles. Use at
 * most delta between samples, leaving a factor of two for overlap.
 */
void MollerScatteringGrid::BuildLinearGrid(
    real_t lower, real_t upper, real_t betaMax, len_t resolution, real_t poleAngle
) {
    // Refine the polar cap along with the rest of the table above the
    // default resolution. Coarser settings must still give cone overlap.
    const real_t poleStep = poleAngle * std::min(real_t(1), real_t(DEFAULT_RESOLUTION) / resolution);
    edges.push_back(lower);
    while (edges.back() < upper) {
        const real_t chi = edges.back();
        const real_t pitch = std::sqrt(chi * chi + betaMax * (1 - chi * chi));
        const real_t step = std::min(poleStep, std::max(minimumPitchScale, pitch) / resolution);
        const real_t angle = std::max(real_t(0), std::acos(chi) - step);
        const real_t next = std::min(upper, std::cos(angle));
        if (next <= chi)
            throw DREAMException("MollerScatteringGrid: angular step below machine precision.");
        edges.push_back(next);
    }
    samples = edges;
}

/**
 * Split at every pole contact before refining the intervening intervals.
 * Choose edges in angle and midpoints in chi so the flux moments are
 * analytic. Adjacent panels share an endpoint. Each split adds two samples.
 */
void MollerScatteringGrid::BuildQuadraticGrid(
    const std::vector<real_t> &contacts, len_t nXi, len_t resolution, bool poles
) {
    const len_t gaps = contacts.size() - 1;
    std::vector<real_t> length(gaps);
    std::vector<len_t> count(gaps, 1);
    for (len_t m = 0; m < gaps; ++m)
        length[m] = std::acos(contacts[m]) - std::acos(contacts[m + 1]);

    if (nXi == 0) {
        // Pole CDFs can change from zero to one even across a very short
        // contact interval. Refine these intervals too. Each angular
        // sample only needs the two incident signs. For finite incident
        // cells start with one panel and refine above DEFAULT_RESOLUTION.
        // The sine-squared map has maximum derivative pi/2. Allow for
        // this factor when imposing the maximum angular step.
        const len_t minimum = 1 + (resolution - 1) / (poles ? 10 : DEFAULT_RESOLUTION);
        const real_t scale = poles ? M_PI / 2 : 1;
        for (len_t m = 0; m < gaps; ++m)
            count[m] = std::max<len_t>(minimum, std::ceil(scale * length[m] * resolution));
    }

    // Reproduce saved calculations using the previous explicit nxi budget.
    for (len_t k = 1; k < nXi / 2; ++k) {
        len_t longest = 0;
        for (len_t m = 1; m < gaps; ++m)
            if (length[m] / count[m] > length[longest] / count[longest])
                longest = m;
        ++count[longest];
    }
    edges.push_back(contacts.front());
    samples.push_back(contacts.front());
    for (len_t m = 0; m < gaps; ++m) {
        const real_t angle = std::acos(contacts[m]);
        for (len_t q = 1; q <= count[m]; ++q) {
            // The field CDF has a square-root edge at both extrema.
            // Cluster the pole panels near these known contacts.
            real_t offset = length[m] * q / count[m];
            if (poles && nXi == 0) {
                const real_t s = std::sin((M_PI / 2) * (real_t(q) / count[m]));
                offset = length[m] * (s * s);
            }
            const real_t x = q == count[m] ? contacts[m + 1] : std::cos(angle - offset);
            if (x <= edges.back())
                continue;
            edges.push_back(x);
            samples.push_back(samples.back() + (x - samples.back()) / 2);
            samples.push_back(x);
        }
    }
}

/**
 * Return the first active angular index and one weight per consecutive
 * sample. Split a clipped p cell at panel boundaries. For a quadratic
 * panel integrate (1-t)^2, 2t(1-t), t^2, where t is the local coordinate.
 */
len_t MollerScatteringGrid::IntegrateCell(
    const FluxMoments &flux, real_t lowerP, real_t upperP, std::vector<Wide> &weights
) const {
    const real_t a = std::clamp(flux.Cosine(lowerP), edges.front(), edges.back());
    const real_t b = std::clamp(flux.Cosine(upperP), edges.front(), edges.back());
    const len_t begin = std::min<len_t>(
        edges.size() - 2, std::upper_bound(edges.begin(), edges.end(), a) - edges.begin() - 1
    );
    const len_t firstIndex = order == QUADRATIC ? 2 * begin : begin;
    if (b <= a) {
        // Both endpoints rounded to the same cosine. Use the limiting
        // interpolant even if the primary energy is extremely large.
        if (order != CONSTANT) {
            const Wide t = (Wide(a) - edges[begin]) / (Wide(edges[begin + 1]) - edges[begin]);
            if (order == LINEAR)
                weights = {1 - t, t};
            else
                weights = {(1 - t) * (1 - t), 2 * t * (1 - t), t * t};
        } else
            weights = {1};
        return firstIndex;
    }
    const len_t end = std::lower_bound(edges.begin(), edges.end(), b) - edges.begin();
    const len_t stride = order == QUADRATIC ? 2 : 1;
    weights.assign(stride * (end - begin) + (order != CONSTANT), 0);
    for (len_t m = begin; m < end; ++m) {
        const Wide left = std::max(a, edges[m]), right = std::min(b, edges[m + 1]);
        const auto moments = flux.Integrate(left, right);
        const Wide mass = moments.mass;
        if (order == CONSTANT) {
            weights[m - begin] = mass;
            continue;
        }

        const Wide origin = edges[m], width = Wide(edges[m + 1]) - origin;
        const Wide first = (moments.first - origin * mass) / width;
        const len_t offset = stride * (m - begin);
        if (order == LINEAR && mass > 0 && first >= 0 && first <= mass) {
            weights[offset] += mass - first;
            weights[offset + 1] += first;
            continue;
        }
        const Wide second =
            (moments.second - origin * (moments.first + width * first)) / (width * width);

        // Centring loses about (chi/width)^2 in relative precision.
        // Aim for ten significant digits. Also check the moment bounds
        // on 0 <= t <= 1 before accepting the analytic result.
        constexpr Wide tolerance = 1e-10L;
        const Wide epsilon = std::numeric_limits<Wide>::epsilon();
        if (order == QUADRATIC && mass > 0 && first >= second && second >= 0 && first <= mass &&
            first * first <= mass * second && mass - 2 * first + second >= 0 &&
            width * width * tolerance >= epsilon * right * right) {
            weights[offset] += mass - 2 * first + second;
            weights[offset + 1] += 2 * (first - second);
            weights[offset + 2] += second;
        } else {
            // Integrate the positive basis directly on thin panels.
            static const Q::GaussLegendreRule fallback(8);
            for (len_t q = 0; q < fallback.GetOrder(); ++q) {
                const Wide x = left + (right - left) * fallback.GetNode(q);
                const Wide w = (right - left) * fallback.GetWeight(q) * flux.Density(x);
                const Wide t = (x - origin) / width;
                if (order == LINEAR) {
                    weights[offset] += w * (1 - t);
                    weights[offset + 1] += w * t;
                } else {
                    weights[offset] += w * (1 - t) * (1 - t);
                    weights[offset + 1] += 2 * w * t * (1 - t);
                    weights[offset + 2] += w * t * t;
                }
            }
        }
    }
    const Wide total = std::accumulate(weights.begin(), weights.end(), Wide(0));
    if (!(total > 0) || !std::isfinite(total))
        throw DREAMException("Invalid Moller flux on [%.16g, %.16g].", lowerP, upperP);
    for (auto &weight : weights) {
        if (weight < 0)
            throw DREAMException("Negative Moller weight on [%.16g, %.16g].", lowerP, upperP);
        weight /= total;
    }

    return firstIndex;
}

/**
 * For each i transpose the pair weights b_ikm into groups at fixed m.
 * Since chi decreases with p1, the k support of a sample is usually
 * contiguous. Store its full span, including any interior zeros.
 * A null primary grid gives the single p1 = infinity column of RP.
 */
MollerScatteringGrid::Weights
MollerScatteringGrid::BuildWeights(const FVM::MomentumGrid *primary) const {
    Weights result;
    result.rowOffsets.resize(target->GetNp1() + 1);
    if (samples.empty())
        return result;

    struct Primary {
        len_t k;
        real_t cap;
        FluxMoments flux;
    };
    const len_t np = primary ? primary->GetNp1() : 1;
    std::vector<Primary> primaries;
    for (len_t k = 0; k < np; ++k) {
        const real_t p1 = primary ? primary->GetP1(k) : std::numeric_limits<real_t>::infinity();
        const real_t cap = K::MaximumKnockOnMomentum(p1);
        if (cap > pCutoff)
            primaries.push_back({k, cap, FluxMoments(p1)});
    }

    std::vector<real_t> byAngle(samples.size() * np);
    std::vector<Wide> coefficients;
    for (len_t i = 0; i < target->GetNp1(); ++i) {
        result.rowOffsets[i] = result.groups.size();
        const real_t lower = std::max(pCutoff, target->GetP1_f(i));
        if (target->GetP1_f(i + 1) <= lower)
            continue;

        std::fill(byAngle.begin(), byAngle.end(), 0);
        for (const auto &p : primaries) {
            const real_t upper = std::min(p.cap, target->GetP1_f(i + 1));
            if (upper <= lower)
                continue;
            const len_t first = IntegrateCell(p.flux, lower, upper, coefficients);
            for (len_t q = 0; q < coefficients.size(); ++q)
                byAngle[(first + q) * np + p.k] = coefficients[q];
        }
        for (len_t m = 0; m < samples.size(); ++m) {
            const real_t *begin = byAngle.data() + m * np;
            const real_t *end = begin + np;
            const real_t *first = std::find_if(begin, end, [](real_t a) { return a != 0; });
            if (first == end)
                continue;
            while (*(end - 1) == 0)
                --end;
            result.groups.push_back(
                {m, len_t(first - begin), len_t(end - first), result.values.size()}
            );
            result.values.insert(result.values.end(), first, end);
        }
    }
    result.rowOffsets.back() = result.groups.size();
    result.groups.shrink_to_fit();
    result.values.shrink_to_fit();
    return result;
}
