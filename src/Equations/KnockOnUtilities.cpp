/**
 * Implementation of calculations that show up in kinetic models of
 * knock-on collisions of relativistic electrons (e.g. Møller scattering).
 *
 * The theory is described in detail in doc/notes/theory.tex,
 * and variable names throughout this file mirrors the corresponding
 * ones in the notes.
 *
 * There are a few recurring definitions throughout this implementation.
 * xi01 - is the incident electron pitch
 * [xi0_f1, xi0_f2] - is the knock-on pitch cell range over which we average the source.
 * xi_star - is the cosine of the true scattering angle (which is smeared out
 *   due to gyro-, orbit- and FVM averaging).
 */
#include "DREAM/Equations/KnockOnUtilities.hpp"
#include "MollerSharedTable.hpp"
#include <cstdio>
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

#include "DREAM/Constants.hpp"
#include "DREAM/DREAMException.hpp"

using namespace DREAM;

namespace {

constexpr real_t RELAXED_EPS = 5 * std::numeric_limits<real_t>::epsilon();


/*
 * RELAXED_EPS:
 * Used to guard against accumulated floating-point roundoff in chained
 * geometric and momentum-space transformations (e.g. xi0 → xi → xi1),
 * particularly near trapped–passing and endpoint boundaries.
 *
 * Chosen to be safely above machine epsilon while remaining negligible
 * on physical scales.
 *
 */

}  // anonymous namespace

// Functions related to relativistic collision kinematics and Møller cross sections.

/**
 * Cosine of the angle between incident electron and knock-on,
 * as function of their respective momenta.
 *   p1: momentum magnitude of the incident electron (assumed to
 *       collide with stationary electron).
 *   p: knock-on momentum magnitude.
 */
real_t KnockOnUtilities::Kinematics::EvaluateXiStar(real_t p, real_t p1) {
    real_t g = sqrt(1 + p * p);
    // Handle the limit of an infinitely energetic incident electron.
    if (std::isinf(p1)) {
        return p / (g + 1);
    }
    real_t g1 = sqrt(1 + p1 * p1);
    return sqrt((g1 + 1) * (g - 1) / ((g1 - 1) * (g + 1)));
}

/**
 * Møller differential cross section, between collisions (p1, 0) -> (p, p')
 * where p1 is the momentum of the incident particle (on a stationary one),
 * and p is interpreted as the knock-on momentum (when gamma1 > 2*gamma - 1)
 */
real_t KnockOnUtilities::Kinematics::EvaluateMollerDifferentialCrossSection(real_t p, real_t p1) {
    real_t prefactor = 2 * M_PI * Constants::r0 * Constants::r0 * Constants::c;
    real_t g = sqrt(1 + p * p);
    if (std::isinf(p1)) {
        return prefactor / ((g - 1) * (g - 1));
    }
    real_t g1 = sqrt(1 + p1 * p1);
    real_t term1 = (g1 - 1) * (g1 - 1);
    real_t term2 =
        -(g - 1) * (g1 - g) / (g1 * g1) * (2 * g1 * g1 + 2 * g1 - 1 - (g - 1) * (g1 - g));
    return prefactor * (term1 + term2) * g1 * g1 /
           (p1 * p1 * (g - 1) * (g - 1) * (g1 - g) * (g1 - g));
}

/**
 * Returns the function 'S' obtained by writing the
 * Møller differential cross section Sigma on the form
 *   Sigma = gamma/p * dS/dp = dS/dgamma.
 * Is obtained when exactly integrating the knock-on source
 * over a FVM momentum grid cell (in the knock-on momentum p).
 */
real_t KnockOnUtilities::Kinematics::EvaluateMollerFlux(real_t p, real_t p1) {
    real_t prefactor = 2 * M_PI * Constants::r0 * Constants::r0 * Constants::c;

    real_t g = sqrt(1 + p * p);
    if (std::isinf(p1)) {
        return -prefactor * (g + 1) / (p * p);
    }

    real_t g1 = sqrt(1 + p1 * p1);
    real_t term1 = g1 * g1 * (1 / (g1 - g) - 1 / (g - 1));
    real_t term2 = g;
    real_t term3 = -(2 * g1 - 1) / (g1 - 1) * log((g - 1) / (g1 - g));

    return prefactor / (p1 * p1) * (term1 + term2 + term3);
}

/**
 * Returns the maximum momentum considered "knock-on" due to relativistic kinematics.
 * This is the momentum corresponding to half the kinetic energy of the primary electron.
 */
real_t KnockOnUtilities::Kinematics::MaximumKnockOnMomentum(real_t p1) {
    if (std::isinf(p1)) {
        return std::numeric_limits<real_t>::infinity();
    }
    real_t gamma1 = sqrt(1 + p1 * p1);
    real_t gammaMax = (gamma1 + 1) / 2;

    real_t pMax2 = std::max(0.0, gammaMax * gammaMax - 1);
    return sqrt(pMax2);
}

/**
 * Analytic antiderivative of the gyro-averaged kinematic delta function.
 * Evaluates the variable "F" defined in the theory notes.
 */
real_t KnockOnUtilities::AnalyticDelta::EvaluateXiAntiderivative(
    real_t y, real_t xi1, real_t xi_star
) {
    real_t a = xi_star * xi1;
    real_t b2 = (1 - xi_star * xi_star) * (1 - xi1 * xi1);
    const real_t argument = (y - a) / sqrt(b2);
    // Contacts sampled from either side can round the argument a few ulps
    // outside [-1,1]. Use the exact saturated antiderivative at those edges.
    return asin(std::clamp(argument,real_t(-1),real_t(1))) / M_PI;
}

/**
 * Analytic pitch integration of the gyro-averaged kinematic delta function,
 * from xi=t1 to xi=t2 (clipped to the kinematically available region [a-b, a+b],
 * in which case the values of F are limited to +/- 0.5).
 * Evaluates the variable "D" defined in the theory notes.
 */
real_t KnockOnUtilities::AnalyticDelta::EvaluateXiIntegral(
    real_t t1, real_t t2, real_t xi1, real_t xi_star
) {
    if (t2<=t1) return 0;
    real_t a = xi_star * xi1;
    real_t b2 = (1 - xi_star * xi_star) * (1 - xi1 * xi1);

    // handle singular (but analytically well-posed) case of
    // EvaluateXiAntiderivative when the denominator is 0
    if (b2 <= RELAXED_EPS) {
        return (t1 < a && a <= t2) ? 1.0 : 0.0;
    }

    real_t b = sqrt(b2);
    if (t2<=a-b || t1>=a+b) return 0;
    real_t F1 = -0.5;
    real_t F2 = 0.5;
    if (t2 < a + b) {
        F2 = EvaluateXiAntiderivative(t2, xi1, xi_star);
    }
    if (t1 > a - b) {
        F1 = EvaluateXiAntiderivative(t1, xi1, xi_star);
    }

    return F2 - F1;
}

/**
 * Compute the local bounds [t1, t2] obtained when changing from low-field side pitch [xi0_f1,
 * xi0_f2] in the FVM cell average to their local values xi(xi0, theta). The derivation of t1 and t2
 * is given in the theory notes.
 *
 * xi0Cutoff is the minimum low-field side pitch that can reach
 * this poloidal location (i.e. this value of BOverBmin).
 */
void KnockOnUtilities::AnalyticDelta::ComputeXiIntegrationBounds(
    real_t &t1, real_t &t2, real_t xi0_f1, real_t xi0_f2, real_t BOverBmin, real_t xi0Cutoff
) {
    // At B = Bmin, local and invariant pitch coincide. Preserve faces
    // near zero so even a narrow interval can receive a pole source.
    if (BOverBmin == 1) {
        t1 = xi0_f1;
        t2 = xi0_f2;
        return;
    }

    // Clamp local pitch to zero where xi0 cannot reach this theta
    if (-RELAXED_EPS <= xi0_f1 && xi0_f1 <= xi0Cutoff) {
        t1 = 0;
    } else {
        t1 = FVM::MomentumGrid::XiFromXi0(xi0_f1, BOverBmin);
    }
    if (-xi0Cutoff <= xi0_f2 && xi0_f2 <= RELAXED_EPS) {
        t2 = 0;
    } else {
        t2 = FVM::MomentumGrid::XiFromXi0(xi0_f2, BOverBmin);
    }
}

/**
 * Evaluates the local limits [z1, z2] that xi1 spans when xi is swept between [t1, t2]
 * (e.g. when xi0 is cell-averaged over [xi0_f1, xi0_f2]), at fixed scattering angle cosine xi_star.
 * These limits are derived in the theory notes.
 */
void KnockOnUtilities::AnalyticDelta::ComputeXi1Bounds(
    real_t &z1, real_t &z2, real_t t1, real_t t2, real_t xi_star
) {
    if (t2 < -xi_star) {
        z1 = t2 * xi_star - sqrt(1 - t2 * t2) * sqrt(1 - xi_star * xi_star);
    } else if (t1 <= -xi_star && -xi_star <= t2) {
        z1 = -1;
    } else {
        z1 = t1 * xi_star - sqrt(1 - t1 * t1) * sqrt(1 - xi_star * xi_star);
    }

    if (t2 < xi_star) {
        z2 = t2 * xi_star + sqrt(1 - t2 * t2) * sqrt(1 - xi_star * xi_star);
    } else if (t1 <= xi_star && xi_star <= t2) {
        z2 = 1;
    } else {
        z2 = t1 * xi_star + sqrt(1 - t1 * t1) * sqrt(1 - xi_star * xi_star);
    }
}

/**
 * Evaluates the analytically gyro- and xi-cell-averaged kinematic
 * delta function at a fixed poloidal location, characterized
 * by its BOverBmin and xi0Cutoff values.
 *
 * The pitch integral is D_j in the theory notes. This function returns
 * D_j divided by the low-field-side cell width xi0_f2 - xi0_f1.
 *
 * Returns 0 if no contribution exists at this theta, and
 * handles the xi01 = +/-1 (CH/RP) limits carefully.
 */
real_t KnockOnUtilities::AnalyticDelta::EvaluateLocalContribution(
    real_t xi0_f1, real_t xi0_f2, real_t xi01, real_t BOverBmin, real_t xi_star, real_t xi0Cutoff,
    real_t &xi1_over_xi01
) {
    real_t t1;
    real_t t2;
    AnalyticDelta::ComputeXiIntegrationBounds(t1, t2, xi0_f1, xi0_f2, BOverBmin, xi0Cutoff);

    // Apply (lower, upper] ownership in the primary's direction, so
    // opposite poles on mirrored faces deposit into mirrored cells.
    if (fabs(fabs(xi01) - 1.0) < RELAXED_EPS) {
        xi1_over_xi01 = 1.0;
        const real_t lower = xi01 > 0 ? t1 : -t2;
        const real_t upper = xi01 > 0 ? t2 : -t1;
        if (!((lower < xi_star && xi_star <= upper) || (xi_star == -1 && lower == -1)))
            return 0;
        return 1.0 / (xi0_f2 - xi0_f1);
    }

    real_t z1;
    real_t z2;
    AnalyticDelta::ComputeXi1Bounds(z1, z2, t1, t2, xi_star);

    real_t xi1 = FVM::MomentumGrid::XiFromXi0(xi01, BOverBmin);

    if (fabs(xi01) > RELAXED_EPS) {
        xi1_over_xi01 = xi1 / xi01;
    } else {
        xi1_over_xi01 = 1.0;
    }
    if (!(z1 < xi1 && xi1 <= z2)) {
        return 0.0;
    }
    return AnalyticDelta::EvaluateXiIntegral(t1, t2, xi1, xi_star) / (xi0_f2 - xi0_f1);
}

/**
 * Evaluates the geometric quantities BOverBmin, Jacobian and xi0Cutoff at this poloidal location.
 * Returns true if this poloidal location can be reached both by some xi0 in [xi0_f1, xi0_f2] and by
 * xi01.
 */
bool KnockOnUtilities::CheckIfReachableAndSetGeometricQuantities(
    len_t ir, real_t theta, real_t xi0_f1, real_t xi0_f2, real_t xi01, real_t &BOverBmin,
    real_t &Jacobian, real_t &xi0Cutoff, FVM::FluxSurfaceAverager *fsa
) {
    real_t Bmin = fsa->GetBmin(ir, FVM::FLUXGRIDTYPE_DISTRIBUTION);
    real_t B_;
    real_t ROverR0_;
    real_t NablaR2_;
    fsa->GeometricQuantitiesAtTheta(
        ir, theta, B_, Jacobian, ROverR0_, NablaR2_, FVM::FLUXGRIDTYPE_DISTRIBUTION
    );
    BOverBmin = Bmin == 0 && B_ == 0 ? 1 : B_ / Bmin;
    // Clamp BOverBmin to avoid issues with numerical geometry
    BOverBmin = std::max(BOverBmin, 1.0);

    xi0Cutoff = sqrt(1 - 1 / BOverBmin);

    if (xi0Cutoff >= fabs(xi01) && BOverBmin > 1) {
        // xi01 orbit cannot reach this poloidal location => return 0.
        return false;
    }
    if (xi0Cutoff >= std::max(fabs(xi0_f1), fabs(xi0_f2))) {
        // no xi0 orbit in [xi0_f1, xi0_f2] can reach this poloidal location => return 0.
        return false;
    }
    return true;
}

/**
 * Orbit-dependent integrand of the analytically gyro- and FVM-averaged
 * kinematic delta function.
 *
 * Returns zero whenever kinematic or trapping constraints are violated
 * at the given poloidal angle theta.
 */
real_t KnockOnUtilities::OrbitDeltaIntegrand(
    real_t theta, len_t ir, real_t xi0_f1, real_t xi0_f2, real_t xi01, real_t xi_star,
    const FVM::RadialGrid *rg
) {
    real_t BOverBmin;
    real_t Jacobian;
    real_t xi0Cutoff;
    bool isReachable = CheckIfReachableAndSetGeometricQuantities(
        ir, theta, xi0_f1, xi0_f2, xi01, BOverBmin, Jacobian, xi0Cutoff,
        rg->GetFluxSurfaceAverager()
    );
    if (!isReachable) {
        return 0.0;
    }

    real_t xi1_over_xi01;
    real_t D = AnalyticDelta::EvaluateLocalContribution(
        xi0_f1, xi0_f2, xi01, BOverBmin, xi_star, xi0Cutoff, xi1_over_xi01
    );

    real_t sqrtG = Jacobian * FVM::MomentumGrid::evaluatePXiMetricOverP2(xi1_over_xi01, BOverBmin);

    return sqrtG * D;
}

real_t KnockOnUtilities::OrbitNumeratorIntegrand(
    real_t theta, len_t ir, real_t xi0_f1, real_t xi0_f2, real_t xi01, real_t xi_star,
    const FVM::RadialGrid *rg
) {
    // OrbitDeltaIntegrand contains the metric over p1^2 and the outgoing
    // pitch-cell average. Supply the remaining toroidal factor, without ever
    // dividing by the (singular at the separatrix) pointwise primary volume.
    return 2*M_PI*OrbitDeltaIntegrand(theta,ir,xi0_f1,xi0_f2,xi01,xi_star,rg);
}

namespace {

namespace Quadrature = KnockOnUtilities::Quadrature;

// Outgoing subcell to integrate at one primary-pitch sample. The weight
// converts its contribution to the stored row and includes multiplicity.
struct OrbitPiece {
    Quadrature::Interval cell;
    len_t row;
    real_t weight;
    bool mirror;
};

// Split a fixed-pitch orbit integral before applying trapped multiplicities.
void AddTrappedPieces(
    std::vector<OrbitPiece> &pieces, real_t lo, real_t hi, len_t row,
    real_t primaryPitch, real_t xiT
) {
    const auto faces = Quadrature::SplitPoints({lo, hi}, {-xiT, 0, xiT});
    const bool primaryTrapped = primaryPitch >= 0 && primaryPitch < xiT;
    for (len_t i = 1; i < faces.size(); ++i) {
        const real_t lower = faces[i - 1];
        const real_t upper = faces[i];
        if (lower >= -xiT && upper <= 0)
            continue;

        const bool secondaryTrapped = lower >= 0 && upper <= xiT;
        const int multiplicity = primaryTrapped && secondaryTrapped ? 2 : 1;
        pieces.push_back({
            {lower, upper}, row, (upper - lower) / (hi - lo) * multiplicity,
            primaryTrapped || secondaryTrapped
        });
    }
}

// Both trapped signs use the same contacts, metric and geometric quantities.
real_t CombinedOrbitIntegrand(
    real_t theta, len_t ir, Quadrature::Interval cell, real_t primaryPitch, real_t xiStar,
    bool mirror, const FVM::RadialGrid *rg
) {
    real_t BOverBmin;
    real_t jacobian;
    real_t xi0Cutoff;
    const bool reachable = KnockOnUtilities::CheckIfReachableAndSetGeometricQuantities(
        ir, theta, cell.lower, cell.upper, primaryPitch, BOverBmin, jacobian, xi0Cutoff,
        rg->GetFluxSurfaceAverager()
    );
    if (!reachable)
        return 0;

    real_t xi1OverXi01;
    real_t delta = KnockOnUtilities::AnalyticDelta::EvaluateLocalContribution(
        cell.lower, cell.upper, primaryPitch, BOverBmin, xiStar, xi0Cutoff, xi1OverXi01
    );

    if (mirror) {
        real_t unused;
        delta += KnockOnUtilities::AnalyticDelta::EvaluateLocalContribution(
            cell.lower, cell.upper, primaryPitch, BOverBmin, -xiStar, xi0Cutoff, unused
        );
    }

    return 2 * M_PI * jacobian
        * FVM::MomentumGrid::evaluatePXiMetricOverP2(xi1OverXi01, BOverBmin) * delta;
}

/**
 * Accumulate the poloidal numerators for one primary pitch. Each outgoing
 * piece has its own panels, with common field levels inverted as a batch.
 */
void IntegratePieces(
    len_t ir, real_t xiStar, real_t primaryPitch, const std::vector<OrbitPiece> &pieces,
    const FVM::RadialGrid *rg, Quadrature::OrbitGeometry &geometry,
    const Quadrature::GaussLegendreRule &poloidalRule, real_t *numerators
) {
    if (pieces.empty())
        return;

    if (geometry.IsConstantField()) {
        const real_t orbitMeasure = 2 * M_PI * rg->GetVpVol(ir);
        for (const auto &piece : pieces) {
            real_t ratio;
            real_t delta = KnockOnUtilities::AnalyticDelta::EvaluateLocalContribution(
                piece.cell.lower, piece.cell.upper, primaryPitch, 1, xiStar, 0, ratio
            );
            if (piece.mirror) {
                delta += KnockOnUtilities::AnalyticDelta::EvaluateLocalContribution(
                    piece.cell.lower, piece.cell.upper, primaryPitch, 1, -xiStar, 0, ratio
                );
            }
            numerators[piece.row] += piece.weight * orbitMeasure * delta;
        }
        return;
    }

    std::vector<Quadrature::Interval> cells;
    cells.reserve(pieces.size());
    for (const auto &piece : pieces) {
        cells.push_back(piece.cell);
    }

    const auto panels = Quadrature::PoloidalSplitPoints(geometry, primaryPitch, xiStar, cells);
    for (len_t j = 0; j < pieces.size(); ++j) {
        const auto &piece = pieces[j];
        const auto &cuts = panels[j];
        real_t integral = 0;
        for (len_t k = 1; k < cuts.size(); ++k) {
            const Quadrature::Interval panel{cuts[k - 1], cuts[k]};
            for (const auto &point : poloidalRule.MappedPoints(panel)) {
                integral += point.weight * CombinedOrbitIntegrand(
                    point.x, ir, piece.cell, primaryPitch, xiStar, piece.mirror, rg
                );
            }
        }
        if (!std::isfinite(integral) || integral < 0) {
            throw DREAMException(
                "Knock-on orbit quadrature produced numerator %.17g at ir=%ld, "
                "u=%.17g, chi=%.17g, cell=[%.17g,%.17g].",
                integral, (long)ir, primaryPitch, xiStar, piece.cell.lower, piece.cell.upper
            );
        }
        numerators[piece.row] += piece.weight * integral;
    }
}

// A target piece describes the outgoing geometry before primary-pitch
// weights and trapped multiplicities are applied. Its width is measured
// relative to the receiving row, including for reassigned boundary pieces.
struct TargetPiece {
    Quadrature::Interval cell;
    len_t row;
    real_t rowWidthFraction;
    bool trapped;
};

void AddTargetPieces(
    std::vector<TargetPiece> &pieces, Quadrature::Interval cell, len_t row,
    real_t rowWidth, real_t xiT
) {
    const auto cuts = Quadrature::SplitPoints(cell, {-xiT, 0, xiT});
    for (len_t k = 1; k < cuts.size(); ++k) {
        const real_t lower = cuts[k - 1];
        const real_t upper = cuts[k];
        if (lower >= -xiT && upper <= 0)
            continue;

        const bool trapped = lower >= 0 && upper <= xiT;
        pieces.push_back({{lower, upper}, row, (upper - lower) / rowWidth, trapped});
    }
}

/**
 * Integrate A_jl over the represented part of the primary cell.
 * Use an outer partition for each outgoing piece, then evaluate the inner
 * poloidal integrals together for pieces that share a primary-pitch node.
 */
void IntegratePrimaryCell(
    len_t ir, real_t xiStar, Quadrature::Interval primary, const std::vector<TargetPiece> &targets,
    const FVM::RadialGrid *rg, Quadrature::OrbitGeometry &geometry,
    const Quadrature::GaussLegendreRule &poloidalRule,
    const Quadrature::GaussLegendreRule &pitchRule, real_t *numerators
) {
    const real_t betaMax = geometry.GetBetaMax();
    const real_t xiT = std::sqrt(betaMax);

    std::map<real_t, std::vector<OrbitPiece>> piecesByPitch;
    for (const auto &target : targets) {
        const auto cuts = Quadrature::PrimaryPitchSplitPoints(
            primary, xiStar, betaMax, {target.cell.lower, target.cell.upper}
        );
        for (len_t k = 1; k < cuts.size(); ++k) {
            const Quadrature::Interval panel{cuts[k - 1], cuts[k]};
            // Positive trapped pitch represents both orbit directions.
            if (panel.lower >= -xiT && panel.upper <= 0)
                continue;

            for (const auto &point : pitchRule.MappedPoints(panel)) {
                const real_t primaryPitch = point.x;
                // A panel near the separatrix can round onto its singular
                // pointwise orbit measure. Skip such unresolved nodes.
                if (betaMax > 0 && (std::abs(primaryPitch) == xiT
                    || primaryPitch * primaryPitch == betaMax)) {
                    continue;
                }

                const bool primaryTrapped = primaryPitch >= 0 && primaryPitch < xiT;
                const int multiplicity = primaryTrapped && target.trapped ? 2 : 1;
                piecesByPitch[primaryPitch].push_back({
                    target.cell, target.row, point.weight * target.rowWidthFraction * multiplicity,
                    primaryTrapped || target.trapped
                });
            }
        }
    }

    for (const auto &sample : piecesByPitch) {
        IntegratePieces(
            ir, xiStar, sample.first, sample.second, rg, geometry, poloidalRule, numerators
        );
    }
}

// Both the pitch-cell average and the field-aligned limit use the same
// outgoing cells, including DREAM's trapped-passing row transfer.
std::vector<TargetPiece> BuildTargetPieces(
    len_t ir, const FVM::Grid *gridK, len_t firstRow, len_t endRow, real_t xiT
) {
    const auto *mgK = gridK->GetMomentumGrid(ir);
    std::vector<TargetPiece> targets;
    for (len_t j = firstRow; j < endRow; ++j) {
        if (gridK->GetVpOverP2AtZero(ir)[j] == 0)
            continue;

        const real_t lower = mgK->GetP2_f(j);
        const real_t upper = mgK->GetP2_f(j + 1);
        const real_t rowWidth = mgK->GetDp2(j);
        AddTargetPieces(targets, {lower, upper}, j - firstRow, rowWidth, xiT);

        // DREAM can mark a negative cell as void when its upper face
        // lies exactly at -xiT. Fold all of its passing part, even in
        // that case. Use the receiving width to preserve the integral.
        if (xiT > 0 && lower <= xiT && xiT < upper) {
            for (len_t k = 0; k < mgK->GetNp2(); ++k) {
                if (mgK->GetP2_f(k) < -xiT && gridK->GetVpOverP2AtZero(ir)[k] == 0) {
                    const real_t end = std::min(mgK->GetP2_f(k + 1), -xiT);
                    AddTargetPieces(
                        targets, {mgK->GetP2_f(k), end}, j - firstRow, rowWidth, xiT
                    );
                }
            }
        }
    }
    return targets;
}

/**
 * Assemble outgoing rows of the raw cell-averaged kernel A_jl / Hgrid_l.
 * The discrete primary cell measure Hgrid_l is applied after integration,
 * so the integrand can carry the full orbit measure near the separatrix.
 */
void EvaluateGridRows(
    len_t ir, real_t xiStar, len_t l, const FVM::Grid *gridK, const FVM::Grid *gridP,
    len_t firstRow, len_t endRow, Quadrature::OrbitGeometry &geometry,
    const Quadrature::GaussLegendreRule &poloidalRule, const Quadrature::GaussLegendreRule &pitchRule,
    real_t *out
) {
    const len_t nRows = endRow - firstRow;
    std::fill(out, out + nRows, 0);
    const auto *mgP = gridP->GetMomentumGrid(ir);
    const real_t primaryMetric = gridP->GetVpOverP2AtZero(ir)[l];

    // A void primary column carries no stored particles, even where its
    // interval includes passing pitch.
    if (primaryMetric == 0)
        return;

    const real_t Hgrid = mgP->GetDp2(l) * primaryMetric;
    if (!(Hgrid > 0) || !std::isfinite(Hgrid))
        throw DREAMException("Knock-on primary cell has invalid volume.");

    const Quadrature::Interval primary{mgP->GetP2_f(l), mgP->GetP2_f(l + 1)};
    const auto targets = BuildTargetPieces(ir, gridK, firstRow, endRow, std::sqrt(geometry.GetBetaMax()));
    IntegratePrimaryCell(
        ir, xiStar, primary, targets, gridP->GetRadialGrid(), geometry,
        poloidalRule, pitchRule, out
    );
    for (len_t j = 0; j < nRows; ++j) {
        out[j] /= Hgrid;
    }
}

real_t NormalizeDeltaColumn(const FVM::MomentumGrid *mg, len_t ir, real_t xiStar, real_t *column) {
    const len_t nRows = mg->GetNp2();
    real_t integral = 0;
    for (len_t j = 0; j < nRows; ++j) {
        integral += mg->GetDp2(j) * column[j];
    }
    if (!(integral > 0) || !std::isfinite(integral)) {
        throw DREAMException(
            "Knock-on quadrature expected a positive column at ir=%ld, xi_star=%.16g.",
            (long)ir, xiStar
        );
    }
    for (len_t j = 0; j < nRows; ++j) {
        column[j] /= integral;
    }
    return integral;
}

}  // namespace

// Use the same physical pieces and row assignment as SetFieldDistributionColumn.
// Both incident and receiving intervals are split before converting to magnitudes.
std::unique_ptr<KnockOnUtilities::SharedTable> KnockOnUtilities::TrySharedTable(
    len_t ir, const FVM::Grid *target, const FVM::Grid *primary,
    const FieldDistribution &field, const std::vector<len_t> &incidentPitch, bool timing
) {
    const auto *mg = target->GetMomentumGrid(ir);
    const auto *incident = primary->GetMomentumGrid(ir);
    const real_t top = field.GetBetaMax();
    real_t xiT = std::sqrt(top);
    // Geometry forms sqrt((Bmax-Bmin)/Bmax), while RadialGrid forms
    // sqrt(1-Bmin/Bmax). On aligned grids the last few bits can differ.
    // Use the common native face for splitting ONLY when both signs on
    // both grids are aligned and any displacement is negligible even
    // relative to the narrower adjacent cell. Keep the field CDF intact.
    const real_t gridXi = target->GetRadialGrid()->GetXi0TrappedBoundary(ir);
    const real_t gap = std::abs(xiT-gridXi);
    if (gap>0 && 0<gridXi && gridXi<1 &&
        gap<=8*std::numeric_limits<real_t>::epsilon()*gridXi &&
        gridXi==primary->GetRadialGrid()->GetXi0TrappedBoundary(ir)) {
        auto aligned = [&](const FVM::MomentumGrid *grid, real_t face) {
            for (len_t j=1; j<grid->GetNp2(); ++j)
                if (grid->GetP2_f(j)==face)
                    return gap<=1e-10*std::min(grid->GetDp2(j-1),grid->GetDp2(j));
            return false;
        };
        if (aligned(incident,-gridXi) && aligned(incident,gridXi) &&
            aligned(mg,-gridXi) && aligned(mg,gridXi)) {
            xiT = gridXi;
            if (timing)
                std::fprintf(stderr, "Shared Moller: aligned native faces surface=%zu gap=%.5g.\n",
                    size_t(ir), double(gap));
        }
    }
    auto F = field.GetCumulative();
    if (top == 0) F = {0, 1};
    if (F.size() < 2 || F.front() != 0 || F.back() != 1)
        return nullptr;
    for (size_t j=1; j<F.size(); ++j)
        if (!(F[j] > F[j-1])) return nullptr;
    ko::Field measure(top, std::move(F));
    if (measure.literal && top > 0) {
        if (timing)
            std::fprintf(stderr, "Shared Moller: numerical CDF fallback on surface %zu (rough %d, limited %d).\n",
                size_t(ir), int(measure.rough), measure.limited);
        return nullptr;
    }
    ko::Grid in{int(incidentPitch.size()), {}}, out{int(mg->GetNp2()), {}};
    const auto add = [](ko::Grid &grid, len_t row, real_t a, real_t b, bool trapped) {
        if (!(a < b)) return;
        const int sign = trapped ? 0 : (b <= 0 ? -1 : 1);
        const ko::Band band = b <= 0 ? ko::Band{-b,-a} : ko::Band{a,b};
        grid.pieces.push_back({band,sign,int(row)});
    };
    for (len_t l=0; l<incidentPitch.size(); ++l) {
        const auto i = incidentPitch[l];
        const auto cuts = Quadrature::SplitPoints(
            {incident->GetP2_f(i), incident->GetP2_f(i+1)}, {-xiT,0,xiT}
        );
        for (len_t k=1; k<cuts.size(); ++k) {
            const real_t a = cuts[k-1], b = cuts[k];
            if (a >= -xiT && b <= 0) continue;
            add(in, l, a, b, a >= 0 && b <= xiT);
        }
    }
    for (const auto &p : BuildTargetPieces(ir,target,0,mg->GetNp2(),xiT))
        add(out, p.row, p.cell.lower, p.cell.upper, p.trapped);
    return std::make_unique<SharedTable>(std::move(measure),in,out);
}

/**
 * Use the same physical pitch pieces as the direct orbit quadrature.
 * Combine both signs once if either particle is trapped. When both are
 * trapped the four sign combinations occur in two identical pairs.
 * Return the raw measure ratio so normalization errors remain testable.
 */
real_t KnockOnUtilities::SetFieldDistributionColumn(
    len_t ir, real_t chi, len_t l, const FVM::Grid *target, const FVM::Grid *primary,
    const FieldDistribution &field, const Quadrature::GaussLegendreRule &fieldRule,
    const Quadrature::GaussLegendreRule &pitchRule, real_t *column, PitchSlopes *slopes
) {
    const auto *mg = target->GetMomentumGrid(ir);
    std::fill_n(column, mg->GetNp2(), 0);
    if (primary && primary->GetVpOverP2AtZero(ir)[l] == 0)
        return 0;
    const real_t xiT = std::sqrt(field.GetBetaMax());
    const auto pieces = BuildTargetPieces(ir, target, 0, mg->GetNp2(), xiT);
    if (!primary) {
        const real_t pole = l == 0 ? 1 : -1;
        for (const auto &piece : pieces) {
            real_t mass = field.PoleMass(chi, pole, piece.cell);
            if (piece.trapped)
                mass += field.PoleMass(chi, -pole, piece.cell);
            column[piece.row] += mass / mg->GetDp2(piece.row);
        }
        return NormalizeDeltaColumn(mg, ir, chi, column);
    }

    const auto *incident = primary->GetMomentumGrid(ir);
    const real_t centre = incident->GetP2(l);
    if (slopes) {
        slopes->left.assign(mg->GetNp2(), 0);
        slopes->right.assign(mg->GetNp2(), 0);
    }
    const auto cuts =
        Quadrature::SplitPoints({incident->GetP2_f(l), incident->GetP2_f(l + 1)}, {-xiT, 0, xiT});
    for (len_t i = 1; i < cuts.size(); ++i) {
        const Quadrature::Interval cell{cuts[i - 1], cuts[i]};
        if (cell.lower >= -xiT && cell.upper <= 0)
            continue;
        const bool trapped = cell.lower >= 0 && cell.upper <= xiT;
        for (const auto &piece : pieces) {
            const int multiplicity = trapped && piece.trapped ? 2 : 1;
            if (slopes) {
                const auto moments = field.CellMoments(
                    chi, cell, piece.cell, trapped || piece.trapped, fieldRule, pitchRule, centre
                );
                const real_t weight = multiplicity / mg->GetDp2(piece.row);
                slopes->left[piece.row] += weight * moments.left;
                slopes->right[piece.row] += weight * moments.right;
                column[piece.row] += multiplicity * moments.mass / mg->GetDp2(piece.row);
            } else {
                const real_t mass = field.CellMass(
                    chi, cell, piece.cell, trapped || piece.trapped, fieldRule, pitchRule
                );
                column[piece.row] += multiplicity * mass / mg->GetDp2(piece.row);
            }
        }
    }
    const real_t nativeVolume = incident->GetDp2(l) * primary->GetVpOverP2AtZero(ir)[l];
    const real_t norm = NormalizeDeltaColumn(mg, ir, chi, column);
    if (slopes)
        for (len_t j = 0; j < mg->GetNp2(); ++j) {
            slopes->left[j] /= norm;
            slopes->right[j] /= norm;
        }
    return field.GetOrbitScale() * norm / nativeVolume;
}

// Explicit-pitch, unnormalized interface: no grid-centre substitution or
// primary-volume division. Also used by the independent numerical tests.
real_t KnockOnUtilities::EvaluateOrbitNumerator(
    len_t ir, real_t xi_star, real_t xi01, real_t xi0_f1, real_t xi0_f2,
    const FVM::RadialGrid *rg, Quadrature::OrbitGeometry& geometry,
    const Quadrature::GaussLegendreRule& rule, bool mirror
) {
    if (!(xi0_f2>xi0_f1))
        throw DREAMException("Knock-on orbit quadrature needs a nonempty outgoing cell.");
    real_t result=0;
    IntegratePieces(ir,xi_star,xi01,{{{xi0_f1,xi0_f2},0,1,mirror}},rg,geometry,rule,&result);
    return result;
}

// Integrate the orbit-weighted shape h(u) delta_j(chi,u) over the represented
// pieces of the primary pitch cell. Keeping h inside the integral avoids
// dividing by the pointwise orbit measure near the separatrix.
real_t KnockOnUtilities::EvaluatePitchCellNumerator(
    len_t ir, real_t xi_star, Quadrature::Interval primary, Quadrature::Interval secondary,
    const FVM::RadialGrid *rg, Quadrature::OrbitGeometry& geometry,
    const Quadrature::GaussLegendreRule& poloidalRule,
    const Quadrature::GaussLegendreRule& pitchRule
) {
    if (!(primary.upper>primary.lower) || !(secondary.upper>secondary.lower))
        throw DREAMException("Knock-on cell integral requires nonempty pitch intervals.");
    std::vector<TargetPiece> targets;
    AddTargetPieces(targets,secondary,0,secondary.upper-secondary.lower,std::sqrt(geometry.GetBetaMax()));
    real_t result=0;
    IntegratePrimaryCell(ir,xi_star,primary,targets,rg,geometry,poloidalRule,pitchRule,&result);
    return result;
}

// Orbit-average the local gyro-integrated scattering kernel at fixed primary
// pitch u and scattering cosine chi. Dividing the poloidal numerator by
// the primary orbit measure gives the outgoing cell average delta_j(chi,u).
real_t KnockOnUtilities::EvaluateOrbitAveragedDelta(
    len_t ir, real_t xi_star, real_t xi01, real_t xi0_f1, real_t xi0_f2, real_t Vp1,
    const FVM::RadialGrid *rg, len_t poloidalOrder
) {
    Quadrature::OrbitGeometry geometry(rg->GetFluxSurfaceAverager(),ir);
    Quadrature::GaussLegendreRule rule(poloidalOrder);
    if (!(Vp1>0)) throw DREAMException("Knock-on orbit average requires positive primary volume.");
    return EvaluateOrbitNumerator(ir,xi_star,xi01,xi0_f1,xi0_f2,rg,geometry,rule)/Vp1;
}

// Fold the trapped contributions into DREAM's stored pitch domain. The
// positive trapped branch represents both directions of motion, so combine
// the mirrored contributions before averaging over the primary orbit.
real_t KnockOnUtilities::EvaluateOrbitAveragedDeltaWithTrappingCorrection(
    len_t ir, real_t xi_star, real_t xi01, real_t xi0_f1, real_t xi0_f2, real_t Vp1,
    const FVM::RadialGrid *rg, len_t poloidalOrder
) {
    Quadrature::OrbitGeometry geometry(rg->GetFluxSurfaceAverager(),ir);
    Quadrature::GaussLegendreRule rule(poloidalOrder);
    if (!(Vp1>0) || !(xi0_f2>xi0_f1))
        throw DREAMException("Knock-on orbit average requires positive volume and cell width.");
    std::vector<OrbitPiece> pieces;
    AddTrappedPieces(pieces,xi0_f1,xi0_f2,0,xi01,rg->GetXi0TrappedBoundary(ir));
    real_t result=0;
    IntegratePieces(ir,xi_star,xi01,pieces,rg,geometry,rule,&result);
    return result/Vp1;
}

// Evaluate one entry of the finite-volume angular kernel for a fixed
// scattering cosine. The outgoing row receives contributions from the
// full represented primary pitch cell, with f held constant in that cell.
real_t KnockOnUtilities::EvaluateDeltaMatrixElementOnGrid(
    len_t ir, real_t xi_star, len_t j, len_t l, const FVM::Grid *grid_knockon,
    const FVM::Grid *grid_primary, len_t poloidalOrder, len_t pitchOrder
) {
    Quadrature::OrbitGeometry geometry(grid_primary->GetRadialGrid()->GetFluxSurfaceAverager(), ir);
    const Quadrature::GaussLegendreRule poloidalRule(poloidalOrder);
    const Quadrature::GaussLegendreRule pitchRule(pitchOrder);
    real_t result;
    EvaluateGridRows(
        ir, xi_star, l, grid_knockon, grid_primary, j, j + 1, geometry, poloidalRule, pitchRule,
        &result
    );
    return result;
}

real_t KnockOnUtilities::SetDeltaMatrixColumnOnGrid(
    len_t ir, real_t xi_star, len_t l, const FVM::Grid *grid_knockon, const FVM::Grid *grid_primary,
    real_t *deltaCol, len_t poloidalOrder, len_t pitchOrder
) {
    Quadrature::OrbitGeometry geometry(grid_primary->GetRadialGrid()->GetFluxSurfaceAverager(), ir);
    const Quadrature::GaussLegendreRule poloidalRule(poloidalOrder);
    const Quadrature::GaussLegendreRule pitchRule(pitchOrder);
    return SetDeltaMatrixColumnOnGrid(
        ir, xi_star, l, grid_knockon, grid_primary, deltaCol, geometry, poloidalRule, pitchRule
    );
}

/**
 * Normalize a complete angular column to conserve the outgoing particle
 * count. Return its width-weighted integral Hquad_l / Hgrid_l so the raw
 * quadrature measure can be checked independently.
 */
real_t KnockOnUtilities::SetDeltaMatrixColumnOnGrid(
    len_t ir, real_t xi_star, len_t l, const FVM::Grid *grid_knockon, const FVM::Grid *grid_primary,
    real_t *deltaCol, Quadrature::OrbitGeometry &geometry,
    const Quadrature::GaussLegendreRule &poloidalRule, const Quadrature::GaussLegendreRule &pitchRule
) {
    const auto *mg = grid_knockon->GetMomentumGrid(ir);
    const len_t nRows = mg->GetNp2();
    EvaluateGridRows(
        ir, xi_star, l, grid_knockon, grid_primary, 0, nRows, geometry, poloidalRule, pitchRule,
        deltaCol
    );
    if (grid_primary->GetVpOverP2AtZero(ir)[l] == 0)
        return 0;
    return NormalizeDeltaColumn(mg, ir, xi_star, deltaCol);
}

/**
 * Split the stored primary weight between the two poles at fixed (r,p).
 * For a mixed cell, split the orbit measure h(u) from the theory note into
 * counter-passing, trapped (both directions) and co-passing pieces. Use
 * their ratios so the total remains the native discrete cell inventory.
 */
void KnockOnUtilities::BuildPrimaryPoleFractions(
    const FVM::Grid *grid, std::vector<real_t> &positivePoleFraction
) {
    const auto *rg = grid->GetRadialGrid();
    positivePoleFraction.clear();
    for (len_t ir = 0; ir < grid->GetNr(); ++ir) {
        const auto *mg = grid->GetMomentumGrid(ir);
        auto *fsa = rg->GetFluxSurfaceAverager();
        const real_t xiT = rg->GetXi0TrappedBoundary(ir);
        const auto measure = [&](real_t lower, real_t upper) -> real_t {
            if (upper <= lower)
                return 0;
            return (upper - lower) * fsa->EvaluateCellAveragedBounceIntegralOverP2(
                ir, lower, upper, FVM::FLUXGRIDTYPE_DISTRIBUTION,
                FVM::RadialGrid::BA_FUNC_UNITY, nullptr, FVM::RadialGrid::BA_PARAM_UNITY
            );
        };

        for (len_t l = 0; l < mg->GetNp2(); ++l) {
            const real_t lower = mg->GetP2_f(l);
            const real_t upper = mg->GetP2_f(l + 1);
            real_t fraction;
            if (grid->GetVpOverP2AtZero(ir)[l] == 0 || upper <= -xiT) {
                // A void row contributes no primary inventory.
                fraction = 0;
            } else if (lower >= xiT) {
                fraction = 1;
            } else if (lower >= -xiT && upper <= xiT) {
                fraction = 0.5;
            } else if (xiT == 0) {
                // Constant field and a pitch cell that straddles zero.
                fraction = upper / (upper - lower);
            } else {
                // The passing measure is even in pitch. Reflect this piece so
                // the native integral includes it up to the separatrix.
                const real_t counterPassing = measure(std::max(-upper, xiT), -lower);
                const real_t trapped = measure(std::max(lower, real_t(0)), std::min(upper, xiT));
                const real_t coPassing = measure(std::max(lower, xiT), upper);
                const real_t total = counterPassing + trapped + coPassing;
                if (!(total > 0) || !std::isfinite(total))
                    throw DREAMException("Primary pitch cell has invalid orbit measure for the pole split.");
                fraction = (coPassing + 0.5 * trapped) / total;
            }
            positivePoleFraction.push_back(fraction);
        }
    }
}

/**
 * Evaluate h(u) delta_j(chi,u) at u = +1 or -1, where h is the primary orbit
 * measure from the theory note. Column normalization cancels h(u).
 */
void KnockOnUtilities::SetFieldAlignedDeltaColumnOnGrid(
    len_t ir, real_t xi_star, real_t primaryPole, const FVM::Grid *gridK, real_t *deltaCol,
    Quadrature::OrbitGeometry &geometry, const Quadrature::GaussLegendreRule &poloidalRule
) {
    if (primaryPole != 1 && primaryPole != -1)
        throw DREAMException("The field-aligned primary pitch must be +1 or -1.");

    const auto *mg = gridK->GetMomentumGrid(ir);
    const len_t nRows = mg->GetNp2();
    std::fill(deltaCol, deltaCol + nRows, 0);

    const auto targets = BuildTargetPieces(ir, gridK, 0, nRows, std::sqrt(geometry.GetBetaMax()));
    std::vector<OrbitPiece> pieces;
    pieces.reserve(targets.size());
    for (const auto &target : targets) {
        // The primary is passing at all poloidal angles. The existing orbit
        // integral evaluates the local pitch delta at the pole analytically.
        pieces.push_back({target.cell, target.row, target.rowWidthFraction, target.trapped});
    }
    // At zero scattering cosine take the limit from positive chi. This
    // assigns the local bounce point once when the trapped piece is mirrored.
    const real_t chi = xi_star == 0 ? std::numeric_limits<real_t>::min() : xi_star;
    IntegratePieces(
        ir, chi, primaryPole, pieces, gridK->GetRadialGrid(), geometry, poloidalRule, deltaCol
    );
    NormalizeDeltaColumn(mg, ir, xi_star, deltaCol);
}

/**
 * Evaluates the momentum-space knock-on kernel S_{ik} on a DREAM grid.
 *
 * Assumes a p-xi grid that is identical at all radii.
 *
 * Uses p1 on primary grid centers at index k and p_{i-1/2}, p_{i+1/2}
 * on the knock-on momentum grid at index i.
 *
 * This function is a grid-aware convenience wrapper around
 * Kinematics::EvaluateMollerFlux(), including the primary speed factor v1,
 * with kinematic clamping to the relativistically allowed knock-on domain.
 *
 * Corresponds to the matrix element S_{ik} in the theory notes.
 */
real_t KnockOnUtilities::EvaluateMollerFluxMatrixElementOnGrid(
    len_t i, len_t k, const FVM::Grid *grid_knockon, const FVM::Grid *grid_primary, real_t pCutoff
) {
    if (!(pCutoff > RELAXED_EPS)) {
        throw DREAMException(
            "EvaluateMollerFluxMatrixElementOnGrid(): invalid pCutoff=%.16g (must satisfy pCutoff "
            "> %.3g). "
            "This is required because the Møller flux antiderivative is singular at p=0.",
            pCutoff, RELAXED_EPS
        );
    }

    real_t p_f1 = grid_knockon->GetMomentumGrid(0)->GetP1_f(i);
    real_t p_f2 = grid_knockon->GetMomentumGrid(0)->GetP1_f(i + 1);

    if (p_f2 <= pCutoff) {
        // entire momentum cell below the admissible interval
        return 0.0;
    }

    real_t p1 = grid_primary->GetMomentumGrid(0)->GetP1(k);
    real_t pMax = KnockOnUtilities::Kinematics::MaximumKnockOnMomentum(p1);

    if (p_f1 > pMax) {
        // entire momentum cell above the admissible interval
        return 0.0;
    }

    // Clamp range to [pCutoff, pMax]
    real_t pLower = std::max(p_f1, pCutoff);
    real_t pUpper = std::min(p_f2, pMax);
    if (!(pUpper > pLower + RELAXED_EPS)) {
        return 0.0;
    }

    real_t S2 = KnockOnUtilities::Kinematics::EvaluateMollerFlux(pUpper, p1);
    real_t S1 = KnockOnUtilities::Kinematics::EvaluateMollerFlux(pLower, p1);
    real_t v1 = p1 / sqrt(1 + p1 * p1);
    return v1 * (S2 - S1) / (p_f2 - p_f1);
}

/**
 * Evaluate the total Møller flux on the entire knock-on grid
 * This is an O(1) shortcut to evaluate the commonly appearing
 *   sum_i dp_i * EvaluateMollerFluxMatrixElementOnGrid(i,k,...)
 * that appears when the total production rate of knock-ons due
 * to a primary distribution is evaluated.
 */
real_t KnockOnUtilities::EvaluateMollerFluxIntegratedOverKnockonGrid(
    len_t k, const FVM::Grid *grid_knockon, const FVM::Grid *grid_primary, real_t pCutoff
) {
    if (!(pCutoff > RELAXED_EPS)) {
        throw DREAMException(
            "EvaluateMollerFluxIntegratedOverKnockonGrid(): invalid pCutoff=%.16g (must satisfy "
            "pCutoff > %.3g).",
            pCutoff, RELAXED_EPS
        );
    }

    const auto *mgK = grid_knockon->GetMomentumGrid(0);
    const auto *mgP = grid_primary->GetMomentumGrid(0);

    const real_t p1 = mgP->GetP1(k);
    const real_t v1 = p1 / sqrt(1 + p1 * p1);

    const real_t pMax = KnockOnUtilities::Kinematics::MaximumKnockOnMomentum(p1);

    // Knock-on grid extent
    const real_t pBottom = mgK->GetP1_f(0);
    const real_t pTop = mgK->GetP1_f(mgK->GetNp1());

    const real_t plo = std::max(pCutoff, pBottom);
    const real_t phi = std::min(pMax, pTop);

    if (!(phi > plo + RELAXED_EPS)) {
        return 0.0;
    }

    const real_t Fhi = KnockOnUtilities::Kinematics::EvaluateMollerFlux(phi, p1);
    const real_t Flo = KnockOnUtilities::Kinematics::EvaluateMollerFlux(plo, p1);

    // This equals sum_i dp_i * EvaluateMollerFluxMatrixElementOnGrid(i,k,...)
    return v1 * (Fhi - Flo);
}
