#include "MollerDeltaAngleKernel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

#include "DREAM/DREAMException.hpp"
#include "DREAM/Equations/Kinetic/MollerDeltaAngleKernel.hpp"
#include "DREAM/Equations/Kinetic/MollerEnergyKernel.hpp"
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"
#include "FVM/Grid/CylindricalRadialGridGenerator.hpp"
#include "KnockOnTestGrid.hpp"

using namespace DREAMTESTS::_DREAM;

namespace {
// Independent reference for the cylindrical dipole moment and angular
// shape. Integrate the differential cross section in log p, without the
// scattering grid, analytic first moment or field distribution.
real_t MeanScatteringCosine(
    const DREAM::FVM::Grid *target, const DREAM::FVM::Grid *primary, len_t i, len_t k,
    real_t cutoff, std::vector<real_t> *column = nullptr
) {
    namespace KO = DREAM::KnockOnUtilities;
    namespace K = KO::Kinematics;
    const auto *mgK = target->GetMomentumGrid(0);
    const auto *mgP = primary->GetMomentumGrid(0);
    const real_t p1 = mgP->GetP1(k);
    const real_t lower = std::max(cutoff, mgK->GetP1_f(i));
    const real_t upper = std::min(mgK->GetP1_f(i + 1), K::MaximumKnockOnMomentum(p1));
    static const KO::Quadrature::GaussLegendreRule rule(32);
    real_t mass = 0, first = 0;
    std::vector<real_t> d(column ? mgK->GetNp2() : 0);
    if (column)
        std::fill(column->begin(), column->end(), 0);

    for (len_t q = 0; q < rule.GetOrder(); ++q) {
        const real_t p = lower * std::pow(upper / lower, rule.GetNode(q));
        const real_t w = rule.GetWeight(q) * p * p / std::hypot(1., p) *
                         K::EvaluateMollerDifferentialCrossSection(p, p1);
        const real_t chi = K::EvaluateXiStar(p, p1);
        mass += w;
        first += w * chi;
        if (column) {
            KO::SetDeltaMatrixColumnOnGrid(
                0, chi, mgP->GetNp2() - 1, target, primary, d.data(), 16, 8
            );
            for (len_t j = 0; j < d.size(); ++j)
                (*column)[j] += w * d[j];
        }
    }
    if (column)
        for (auto &v : *column)
            v /= mass;
    return first / mass;
}

// Cylindrical p-xi grid with the given pitch faces.
KnockOnTest::OwnedGrid CylindricalGrid(const std::vector<real_t> &faces, len_t np, real_t pMax) {
    using namespace DREAM::FVM;
    auto *radial = new RadialGrid(new CylindricalRadialGridGenerator(1, 1));
    auto *momentum = new PXiGrid::PXiMomentumGrid(
        new PXiGrid::MomentumGridGenerator(
            new PXiGrid::PUniformGridGenerator(np, 0, pMax),
            new PXiGrid::XiCustomGridGenerator(faces.data(), faces.size() - 1)
        ),
        0, radial
    );
    KnockOnTest::OwnedGrid grid(new Grid(radial, momentum));
    grid->Rebuild(0);
    return grid;
}
// Quadratic Bernstein controls for 1, chi and chi^2 are respectively
// (1,1,1), (a,(a+b)/2,b) and (a^2,ab,b^2). These tests bypass the
// pitch table and compare the raw weights with direct log-p quadrature.
bool CheckFluxMoments(bool quadratic) {
    namespace KO = DREAM::KnockOnUtilities;
    namespace K = KO::Kinematics;
    const KO::Quadrature::GaussLegendreRule rule(32);
    auto target = CylindricalGrid({-1, -.9995, -.74, 0, .1, .10000001, .68, .9995, 1}, 30, 200);
    auto primary = CylindricalGrid({-1, 0, quadratic ? .999999 : .9995, 1}, 13, 420);
    const auto *mg = target->GetMomentumGrid(0), *pg = primary->GetMomentumGrid(0);
    for (real_t beta : {0., .46}) {
        const DREAM::MollerScatteringGrid mesh(mg, .1, beta, quadratic ? 56 : 0, pg);
        const auto &x = mesh.GetSamples();
        if (mesh.IsQuadratic() != quadratic || (quadratic && x.size() % 2 != 1) || x.size() < 2 ||
            !std::is_sorted(x.begin(), x.end()))
            return false;
        // Automatic spacing must resolve even a very coarse target mesh.
        if (!quadratic)
            for (len_t m = 1; m < x.size(); ++m)
                if (std::acos(x[m - 1]) - std::acos(x[m]) > 1. / 32 + 1e-13)
                    return false;
        const auto weights = mesh.BuildWeights(pg);
        for (len_t i = 0; i < mg->GetNp1(); ++i)
            for (len_t k = 0; k < pg->GetNp1(); ++k) {
                real_t sum = 0, first = 0, second = 0;
                for (len_t g = weights.rowOffsets[i]; g < weights.rowOffsets[i + 1]; ++g) {
                    const auto &group = weights.groups[g];
                    if (k < group.firstPrimary || k - group.firstPrimary >= group.count)
                        continue;
                    const len_t m = group.angular;
                    const real_t w = weights.values[group.offset + k - group.firstPrimary];
                    if (!(w >= 0 && w <= 1))
                        return false;
                    sum += w;
                    first += w * x[m];
                    if (quadratic)
                        second += w * (m % 2 ? x[m - 1] * x[m + 1] : x[m] * x[m]);
                }
                const real_t p1 = pg->GetP1(k);
                const real_t lo = std::max(.1, mg->GetP1_f(i));
                const real_t hi = std::min(mg->GetP1_f(i + 1), K::MaximumKnockOnMomentum(p1));
                if (hi <= lo) {
                    if (sum != 0)
                        return false;
                    continue;
                }
                real_t s = 0, m1 = 0, m2 = 0;
                for (len_t q = 0; q < rule.GetOrder(); ++q) {
                    const real_t p = lo * std::pow(hi / lo, rule.GetNode(q)),
                                 chi = K::EvaluateXiStar(p, p1);
                    const real_t w = rule.GetWeight(q) * p * p / std::hypot(real_t(1), p) *
                                     K::EvaluateMollerDifferentialCrossSection(p, p1);
                    s += w;
                    m1 += w * chi;
                    m2 += w * chi * chi;
                }
                if (std::abs(sum - 1) > 2e-13 || std::abs(first - m1 / s) > 2e-12 ||
                    (quadratic && std::abs(second - m2 / s) > 2e-12))
                    return false;
            }
    }
    return true;
}

// A face exactly at -xiT can give the entire adjacent passing cell
// zero native volume. Check the raw mass before column normalization,
// which would otherwise mask the loss of this piece of the cone.
bool CheckPoleContacts() {
    namespace KO = DREAM::KnockOnUtilities;
    using Mesh = DREAM::MollerScatteringGrid;
    auto radial = KnockOnTest::ToroidalGrid(.3, {-1., 0., 1.});
    const KO::FieldDistribution field(radial->GetRadialGrid(), 0, 257);
    const real_t beta = field.GetBetaMax(), x = std::sqrt(beta);
    const std::vector<real_t> faces{-1., -x - .02, -x, 0., x, x + .02, 1.};
    auto grid = KnockOnTest::ToroidalGrid(.3, faces);
    const auto *mg = grid->GetMomentumGrid(0);
    const KO::Quadrature::GaussLegendreRule rule(4);
    std::vector<real_t> d(mg->GetNp2());
    for (real_t chi : {x - .01, x, x + .01}) {
        for (len_t pole = 0; pole < 2; ++pole) {
            const real_t raw = KO::SetFieldDistributionColumn(
                0, chi, pole, grid.get(), nullptr, field, rule, rule, d.data()
            );
            if (std::abs(raw - 1) > 1e-12)
                return false;
            for (len_t j = 0; j < d.size(); ++j)
                if (d[j] < 0 || (grid->GetVpOverP2AtZero(0)[j] == 0 && d[j] != 0))
                    return false;
        }
    }

    // Refinement may add panels but must retain all physical pole contacts.
    for (len_t k : {40, 80}) {
        const Mesh mesh(mg, .1, beta, 0, nullptr, k);
        const auto &s = mesh.GetSamples();
        if (!mesh.IsQuadratic() || s.size() < 3)
            return false;
        const auto covered = [&](real_t c) {
            if (c <= s.front() || c >= s.back())
                return true;
            for (len_t i = 0; i < s.size(); i += 2)
                if (std::abs(c - s[i]) < 1e-14)
                    return true;
            return false;
        };
        for (real_t f : faces) {
            if (!covered(std::abs(f)))
                return false;
            if (f * f > beta && !covered(std::sqrt((f * f - beta) / (1 - beta))))
                return false;
        }
        for (len_t i = 2; i < s.size(); i += 2)
            if (std::acos(s[i - 2]) - std::acos(s[i]) > 1. / k + 1e-13)
                return false;
    }
    return true;
}

// The geometry changes continuously from a cylinder to a shaped surface.
// Increasing the inverse step must refine the same linear reconstruction.
bool CheckAutomaticResolution() {
    using Mesh = DREAM::MollerScatteringGrid;
    auto grid = CylindricalGrid({-1., -.3, 0., .3, .9995, 1.}, 4, 200);
    const auto *mg = grid->GetMomentumGrid(0);
    len_t previous = 0;
    for (real_t beta : {0., 1e-7, .01, .46}) {
        len_t coarse = 0;
        for (len_t k : {40, 80, 160}) {
            const Mesh mesh(mg, .1, beta, 0, mg, k);
            const auto &s = mesh.GetSamples();
            if (mesh.IsQuadratic() || s.size() <= coarse)
                return false;
            for (len_t i = 1; i < s.size(); ++i)
                if (s[i] <= s[i - 1] || std::acos(s[i - 1]) - std::acos(s[i]) > 1. / k + 1e-13)
                    return false;
            coarse = s.size();
        }
        if (previous != 0 && coarse > previous)
            return false;
        previous = coarse;
    }
    // Grading can leave the unmodified high-energy step wider than
    // the polar cap. Check both signs.
    for (real_t sign : {-1., 1.}) {
        auto beam = CylindricalGrid({-1., sign * .999968, 1.}, 1, 2000);
        const Mesh mesh(mg, .1, 0, 0, beam->GetMomentumGrid(0));
        const auto &s = mesh.GetSamples();
        if (mesh.IsQuadratic() || s.size() < 2)
            return false;
        for (len_t i = 1; i < s.size(); ++i)
            if (std::acos(s[i - 1]) - std::acos(s[i]) > std::acos(.999968) + 1e-13)
                return false;
    }
    // Crossing 1/128 rad used to switch every column to a contact mesh.
    // On a fine target grid the overlapping linear table is smaller.
    // Also cover the narrower caps of a forward-refined grid.
    auto fine = CylindricalGrid(KnockOnTest::UniformPitchFaces(200), 2, 384);
    for (real_t delta : {.00782, .00780, .005, .0035}) {
        const real_t u = std::cos(delta);
        auto narrow = CylindricalGrid({-1., 0., u, 1.}, 1, 2000);
        for (real_t beta : {0., .39}) {
            len_t coarse = 0;
            for (len_t k : {40, 80}) {
                const Mesh mesh(
                    fine->GetMomentumGrid(0), .04, beta, 0, narrow->GetMomentumGrid(0), k
                );
                const auto &s = mesh.GetSamples();
                if (mesh.IsQuadratic() || s.size() < 2 || s.size() <= coarse)
                    return false;
                for (len_t i = 1; i < s.size(); ++i)
                    if (std::acos(s[i - 1]) - std::acos(s[i]) > delta * 40 / k + 1e-12)
                        return false;
                coarse = s.size();
            }
        }
    }
    try {
        Mesh invalid(mg, .1, 0, 0, mg, 0);
    } catch (const DREAM::DREAMException &) {
        return true;
    }
    return false;
}
// A linear primary transfers its dipole with exactly the first flux
// moment. Check the entire outgoing profile on two different grids.
bool CheckLinearPitch() {
    using OC = DREAM::OptionConstants;
    auto target = CylindricalGrid({-1., -.82, -.64, -.3, 0., .18, .5, .75, .9, 1.}, 8, 4);
    auto primary = CylindricalGrid({-1., -.73, -.26, 0., .3, .57, .89, 1.}, 1, 10);
    const auto *mgK = target->GetMomentumGrid(0), *mgP = primary->GetMomentumGrid(0);
    const real_t chi = MeanScatteringCosine(target.get(), primary.get(), 0, 0, .1);
    std::vector<real_t> weights(mgP->GetNp2());
    for (len_t l = 0; l < mgP->GetNp2(); ++l)
        weights[l] = mgP->GetDp2(l) * (1 + .8 * mgP->GetP2(l)) / 2;

    for (len_t nXi : {0, 12}) {
        DREAM::MollerDeltaAngleKernel angle(
            target.get(), primary.get(), .1, nXi, 8, 14, OC::BOLTZMANN_MODEL_FULL_MOLLER, 257, 40,
            DREAM::MollerPitchReconstruction::LINEAR
        );
        std::vector<real_t> out(mgK->GetNp2());
        angle.AccumulatePitch(0, 0, 0, weights.data(), 1, out.data());
        real_t integral = 0;
        for (len_t j = 0; j < mgK->GetNp2(); ++j) {
            integral += mgK->GetDp2(j) * out[j];
            const real_t exact = (1 + .8 * chi * mgK->GetP2(j)) / 2;
            if (!std::isfinite(out[j]) || std::abs(out[j] - exact) > 1e-6)
                return false;
        }
        if (std::abs(integral - 1) > 1e-12)
            return false;
    }
    return true;
}
} // namespace

bool MollerDeltaAngleKernel::Run(bool) {
    bool success = true;
    if (CheckPoleContacts() && CheckAutomaticResolution())
        PrintOK("Pole contacts, raw mass at the trapped boundary and angular refinement passed.");
    else {
        PrintError("Incomplete pole support or invalid scattering resolution.");
        success = false;
    }
    if (CheckFluxMoments(false) && CheckFluxMoments(true))
        PrintOK("Linear and quadratic weights reproduce their respective flux moments.");
    else {
        PrintError("Angular flux moments failed.");
        success = false;
    }
    if (CheckMDK_DeltaInterpolationConservation())
        PrintOK("Toroidal columns conserve mass and respect void pitch cells.");
    else {
        success = false;
        PrintError("Angle interpolation/normalization test failed.");
    }
    if (CheckMDK_KinematicEdgeCases())
        PrintOK(
            "Low energies, empty/singleton ranges and selected default-resolution columns passed."
        );
    else {
        success = false;
        PrintError("Angle kinematic/default-resolution test failed.");
    }
    if (CheckMDK_IsotropicAndDipoleMoments())
        PrintOK("Isotropic shape/zero drift and dipole transfer passed on unlike odd/even grids.");
    else {
        success = false;
        PrintError("Angle isotropic/dipole test failed.");
    }
    if (CheckMDK_GridRebuilt())
        PrintOK("Small angle-table rebuild/lifetime regression passed.");
    else {
        success = false;
        PrintError("Angle-table rebuild regression failed.");
    }
    if (CheckMDK_ChiuHarveyNarrowCells())
        PrintOK("Both CH poles give the analytic flux in narrow cylindrical pitch cells.");
    else {
        success = false;
        PrintError("Chiu-Harvey narrow-cell test failed.");
    }
    if (CheckMDK_CellIntegratedHierarchy())
        PrintOK("CDF momentum-cell integral conserves mass and reproduces both pole reductions.");
    else {
        success = false;
        PrintError("CDF cell-integrated hierarchy test failed.");
    }
    if (CheckLinearPitch())
        PrintOK("Linear primary pitch transfers the affine distribution on nonuniform grids.");
    else {
        success = false;
        PrintError("Affine primary pitch reconstruction failed.");
    }
    if (CheckMDK_GroupedSource())
        PrintOK(
            "Grouped CDF source agrees with individual columns, arbitrary energy weights and "
            "rebuilt grids."
        );
    else {
        success = false;
        PrintError("Grouped CDF source regression failed.");
    }
    return success;
}

bool MollerDeltaAngleKernel::CheckMDK_IsotropicAndDipoleMoments() {
    // The dipole moment is transferred with the flux-weighted mean cosine.
    for (const auto &size : {std::pair<len_t, len_t>{12, 15}, {15, 12}}) {
        const len_t nP = size.first, nK = size.second;
        KnockOnTest::OwnedGrid target(InitializeGridRCylPXi(1, 3, nK, 1, 0, 3));
        KnockOnTest::OwnedGrid primary(InitializeGridRCylPXi(1, 4, nP, 1, 0, 4));
        const auto *mgK = target->GetMomentumGrid(0), *mgP = primary->GetMomentumGrid(0);
        DREAM::MollerEnergyKernel energy(target.get(), primary.get(), 0.1);
        DREAM::MollerDeltaAngleKernel angle(target.get(), primary.get(), 0.1, 80, 8, 4);
        std::vector<real_t> isotropic(nP), dipole(nP), output(nK), outputDipole(nK);
        real_t incidentMoment = 0;
        for (len_t l = 0; l < nP; ++l) {
            const real_t xi = mgP->GetP2(l), dx = mgP->GetDp2(l);
            isotropic[l] = dx / 2;
            dipole[l] = dx * xi;
            incidentMoment += dx * xi * xi;
        }
        const real_t dxK = 2.0 / nK, momentTolerance = 2 * dxK * dxK;
        len_t active = 0;
        for (len_t i = 0; i < mgK->GetNp1(); ++i)
            for (len_t k = 0; k < mgP->GetNp1(); ++k) {
                if (energy.DifferentialCS(i, k) == 0)
                    continue;
                ++active;
                std::fill(output.begin(), output.end(), 0);
                std::fill(outputDipole.begin(), outputDipole.end(), 0);
                angle.AccumulatePitch(0, i, k, isotropic.data(), 1, output.data());
                angle.AccumulatePitch(0, i, k, dipole.data(), 1, outputDipole.data());
                real_t norm = 0, drift = 0, number = 0, moment = 0, even = 0, odd = 0, shape = 0;
                for (len_t j = 0; j < nK; ++j) {
                    const real_t dx = mgK->GetDp2(j), xi = mgK->GetP2(j);
                    norm += dx * output[j];
                    drift += dx * xi * output[j];
                    number += dx * outputDipole[j];
                    moment += dx * xi * outputDipole[j];
                    even += dx * std::abs(output[j] - output[nK - 1 - j]);
                    odd += dx * std::abs(outputDipole[j] + outputDipole[nK - 1 - j]);
                    shape += dx * std::abs(output[j] - 0.5);
                }
                const real_t chi = MeanScatteringCosine(target.get(), primary.get(), i, k, 0.1);
                if (!std::isfinite(norm) || !std::isfinite(moment) || !std::isfinite(shape) ||
                    std::abs(norm - 1) > 5e-13 || std::abs(drift) > 5e-13 ||
                    std::abs(number) > 5e-13 || even > 5e-12 || odd > 5e-12 || shape > 1e-3 ||
                    std::abs(moment / incidentMoment - chi) > momentTolerance) {
                    PrintError(
                        "Angular moments: nP=%ld nK=%ld i=%ld k=%ld norm=%g drift=%g shape=%g "
                        "moment error=%g",
                        (long)nP, (long)nK, (long)i, (long)k, norm, drift, shape,
                        moment / incidentMoment - chi
                    );
                    return false;
                }
            }
        if (active == 0)
            return false;
    }
    return true;
}

bool MollerDeltaAngleKernel::CheckMDK_KinematicEdgeCases() {
    struct Case {
        len_t npK;
        real_t maxK;
        len_t npP;
        real_t maxP;
        real_t cutoff;
        bool empty;
    };
    const Case cases[] = {
        {3, 1, 4, 1, 0.1, false}, // no primary reaches the old sqrt(3) threshold
        {1, 1, 1, 1, 2, true},    // empty support
        {1, 4, 1, 4, 0.2, false}, // one active momentum pair
        {1, 4, 3, 1, 0.1, false}, // target centre above the primary momentum
        {19, 1.9, 19, 1.9, 0.1,
         false} // default table resolution; old angular range clamped valid pairs
    };
    for (len_t cidx = 0; cidx < sizeof(cases) / sizeof(cases[0]); ++cidx) {
        const auto &c = cases[cidx];
        KnockOnTest::OwnedGrid target(InitializeGridRCylPXi(1, c.npK, 8, 1, 0, c.maxK));
        KnockOnTest::OwnedGrid primary(InitializeGridRCylPXi(1, c.npP, 9, 1, 0, c.maxP));
        bool rejected = false;
        try {
            DREAM::MollerDeltaAngleKernel invalid(target.get(), primary.get(), c.cutoff, 3, 8, 0);
        } catch (const DREAM::DREAMException &) {
            rejected = true;
        }
        if (!rejected)
            return false;
        DREAM::MollerEnergyKernel energy(target.get(), primary.get(), c.cutoff);
        const bool defaults = cidx == 4 || cidx == 2;
        DREAM::MollerDeltaAngleKernel angle(
            target.get(), primary.get(), c.cutoff, defaults ? 56 : 3, 8, defaults ? 8 : 4
        );
        std::vector<real_t> weights(9, 0), pitch(8, 0), direct(8, 0);
        weights.back() = 1;
        std::vector<std::pair<len_t, len_t>> active;
        for (len_t i = 0; i < c.npK; ++i)
            for (len_t k = 0; k < c.npP; ++k)
                if (energy.DifferentialCS(i, k) > 0)
                    active.emplace_back(i, k);
        if (c.empty) {
            angle.AccumulatePitch(0, 0, 0, weights.data(), 1, pitch.data());
            if (!active.empty())
                return false;
            for (real_t value : pitch)
                if (!std::isfinite(value) || value != 0)
                    return false;
            continue;
        }
        if (active.empty())
            return false;
        // Sample extremal and interior mean cosines and a clipped cell.
        auto cosine = [&](const auto &pair) {
            return MeanScatteringCosine(
                target.get(), primary.get(), pair.first, pair.second, c.cutoff
            );
        };
        std::sort(active.begin(), active.end(), [&](const auto &a, const auto &b) {
            return cosine(a) < cosine(b);
        });
        std::vector<std::pair<len_t, len_t>> selected{
            active.front(), active[active.size() / 2], active.back()
        };
        for (const auto &pair : active)
            if (target->GetMomentumGrid(0)->GetP1(pair.first) >
                DREAM::KnockOnUtilities::Kinematics::MaximumKnockOnMomentum(
                    primary->GetMomentumGrid(0)->GetP1(pair.second)
                )) {
                selected.push_back(pair);
                break;
            }
        std::sort(selected.begin(), selected.end());
        selected.erase(std::unique(selected.begin(), selected.end()), selected.end());
        for (const auto &pair : selected) {
            std::fill(pitch.begin(), pitch.end(), 0);
            angle.AccumulatePitch(0, pair.first, pair.second, weights.data(), 1, pitch.data());
            real_t norm = 0;
            for (len_t j = 0; j < pitch.size(); ++j) {
                if (!std::isfinite(pitch[j]) || pitch[j] < 0)
                    return false;
                norm += target->GetMomentumGrid(0)->GetDp2(j) * pitch[j];
            }
            if (std::abs(norm - 1) > 1e-12)
                return false;
            if (defaults) {
                MeanScatteringCosine(
                    target.get(), primary.get(), pair.first, pair.second, c.cutoff, &direct
                );
                real_t error = 0;
                for (len_t j = 0; j < pitch.size(); ++j)
                    error += target->GetMomentumGrid(0)->GetDp2(j) * std::abs(pitch[j] - direct[j]);
                if (!std::isfinite(error) || error > 0.02)
                    return false;
            }
        }
    }
    return true;
}

bool MollerDeltaAngleKernel::CheckMDK_DeltaInterpolationConservation() {
    auto target = KnockOnTest::ToroidalGrid(0.3, KnockOnTest::UniformPitchFaces(7), 2, 3, 0, 3);
    auto primary = KnockOnTest::ToroidalGrid(0.3, KnockOnTest::UniformPitchFaces(9), 2, 4, 0, 4);
    DREAM::MollerEnergyKernel energy(target.get(), primary.get(), 0.2);
    DREAM::MollerDeltaAngleKernel angle(target.get(), primary.get(), 0.2, 3, 8, 4);
    std::vector<std::pair<len_t, len_t>> active;
    for (len_t i = 0; i < 3; ++i)
        for (len_t k = 0; k < 4; ++k)
            if (energy.DifferentialCS(i, k) > 0)
                active.emplace_back(i, k);
    bool sawVoid = false, sawActive = false;
    for (len_t ir = 0; ir < 2; ++ir) {
        const auto *mg = target->GetMomentumGrid(ir);
        std::vector<real_t> weights(9, 0), column(7);
        for (const auto &pair : active) {
            for (len_t l = 0; l < 9; ++l) {
                std::fill(weights.begin(), weights.end(), 0);
                std::fill(column.begin(), column.end(), 0);
                weights[l] = 1;
                angle.AccumulatePitch(
                    ir, pair.first, pair.second, weights.data(), 1, column.data()
                );
                const bool isVoid = primary->GetVpOverP2AtZero(ir)[l] == 0;
                sawVoid |= isVoid;
                sawActive |= !isVoid;
                real_t mass = 0;
                for (len_t j = 0; j < 7; ++j) {
                    if (!std::isfinite(column[j]) || column[j] < 0)
                        return false;
                    if (target->GetVpOverP2AtZero(ir)[j] == 0 && column[j] != 0)
                        return false;
                    mass += mg->GetDp2(j) * column[j];
                }
                if (std::abs(mass - (isVoid ? 0 : 1)) > 1e-14)
                    return false;
            }
        }
    }
    return sawVoid && sawActive;
}

bool MollerDeltaAngleKernel::CheckMDK_GridRebuilt() {
    KnockOnTest::OwnedGrid target(InitializeGridRCylPXi(1, 1, 3, 1, 0, 4));
    KnockOnTest::OwnedGrid primary(InitializeGridRCylPXi(1, 1, 5, 1, 0, 4));
    DREAM::MollerDeltaAngleKernel angle(target.get(), primary.get(), 0.2, 3, 8, 4);
    real_t weights[] = {1, 0, 2, 0, 3}, before[3] = {}, after[3] = {};
    angle.AccumulatePitch(0, 0, 0, weights, 1, before);
    angle.GridRebuilt();
    angle.AccumulatePitch(0, 0, 0, weights, 1, after);
    real_t mass = 0;
    for (len_t j = 0; j < 3; ++j) {
        if (!std::isfinite(after[j]) || std::abs(after[j] - before[j]) > 1e-13)
            return false;
        mass += target->GetMomentumGrid(0)->GetDp2(j) * after[j];
    }
    return std::abs(mass - 6) < 1e-12;
}

/**
 * With only three base nodes, a cylindrical beam must still populate
 * every intersected pitch band, including the narrow high-energy cells.
 * Invert the pitch faces to p and difference the flux directly.
 */
bool MollerDeltaAngleKernel::CheckMDK_ChiuHarveyNarrowCells() {
    namespace K = DREAM::KnockOnUtilities::Kinematics;
    const std::vector<real_t> faces{-1, -.9995, -.999, -.998, -.995, -.99, -.95, -.8,   0,
                                    .7, .95,    .98,   .99,   .995,  .998, .999, .9995, 1};
    auto target = CylindricalGrid(faces, 40, 800);
    auto primary = CylindricalGrid({-1, 0, 1}, 1, 4000);
    DREAM::MollerDeltaAngleKernel angle(
        target.get(), primary.get(), .1, 3, 8, 4,
        DREAM::OptionConstants::BOLTZMANN_MODEL_CHIU_HARVEY
    );
    const auto *mg = target->GetMomentumGrid(0);
    const real_t p1 = primary->GetMomentumGrid(0)->GetP1(0);
    const real_t mu = p1 / (std::hypot(1., p1) + 1);
    const auto momentum = [&](real_t x) {
        const real_t y = mu * std::max(0., x);
        return 2 * y / ((1 - y) * (1 + y));
    };
    const auto flux = [&](real_t p) { return K::EvaluateMollerFlux(p, p1); };
    len_t narrowHits = 0;
    for (len_t i = 0; i < mg->GetNp1(); ++i) {
        const real_t lo = std::max(.1, mg->GetP1_f(i)), hi = mg->GetP1_f(i + 1);
        for (len_t pole = 0; pole < 2; ++pole) {
            const real_t w[2] = {real_t(pole == 0), real_t(pole == 1)};
            std::vector<real_t> out(mg->GetNp2());
            angle.AccumulatePitch(0, i, 0, w, 1, out.data());
            for (len_t j = 0; j < mg->GetNp2(); ++j) {
                const real_t a = std::max(lo, momentum(pole ? -faces[j + 1] : faces[j]));
                const real_t b = std::min(hi, momentum(pole ? -faces[j] : faces[j + 1]));
                const real_t expected = b > a ? (flux(b) - flux(a)) / (flux(hi) - flux(lo)) : 0;
                const real_t actual = mg->GetDp2(j) * out[j];
                if (!std::isfinite(actual) || std::abs(actual - expected) > 2e-10)
                    return false;
                if (actual > 0 && mg->GetDp2(j) < .001)
                    ++narrowHits;
            }
        }
    }
    return narrowHits > 0;
}

bool MollerDeltaAngleKernel::CheckMDK_CellIntegratedHierarchy() {
    using OC = DREAM::OptionConstants;
    namespace KO = DREAM::KnockOnUtilities;
    namespace K = KO::Kinematics;
    namespace Q = KO::Quadrature;
    const std::vector<real_t> faces{-1, -.8, -.5, 0, .5, .8, 1};
    auto target = CylindricalGrid(faces, 1, 8);
    auto primary = CylindricalGrid({-1, -1 + 1e-8, 0, 1 - 1e-8, 1}, 1, 100);
    const real_t cutoff = .1, p1 = primary->GetMomentumGrid(0)->GetP1(0);
    const real_t inf = std::numeric_limits<real_t>::infinity();
    const auto *mg = target->GetMomentumGrid(0);
    // At this width a uniform cap-limited table would need thousands
    // of samples. The exact contacts remain cheaper even on refinement.
    len_t count = 0;
    for (len_t k : {40, 80}) {
        const DREAM::MollerScatteringGrid mesh(mg, cutoff, 0, 0, primary->GetMomentumGrid(0), k);
        if (!mesh.IsQuadratic() || mesh.GetSamples().size() <= count)
            return false;
        count = mesh.GetSamples().size();
    }
    DREAM::MollerDeltaAngleKernel full(
        target.get(), primary.get(), cutoff, 0, 8, 4, OC::BOLTZMANN_MODEL_FULL_MOLLER, 257
    );
    DREAM::MollerDeltaAngleKernel ch(
        target.get(), primary.get(), cutoff, 64, 8, 4, OC::BOLTZMANN_MODEL_CHIU_HARVEY, 257
    );
    DREAM::MollerDeltaAngleKernel rp(
        target.get(), nullptr, cutoff, 64, 8, 4, OC::BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI
    );
    for (len_t pole = 0; pole < 2; ++pole) {
        const real_t W[2] = {real_t(pole == 0), real_t(pole == 1)};
        real_t incident[4] = {};
        incident[pole == 0 ? 3 : 0] = 1;
        std::vector<real_t> a(mg->GetNp2()), b(a.size()), c(a.size()), batch(a.size());
        full.AccumulatePitch(0, 0, 0, incident, 1, a.data());
        ch.AccumulatePitch(0, 0, 0, W, 1, b.data());
        rp.AccumulatePitch(0, 0, 0, W, 1, c.data());
        std::vector<real_t> scratch(full.GetPitchScratchSize());
        const real_t sigma = 1;
        full.AccumulatePitchAllPrimaries(0, 0, incident, &sigma, scratch.data(), batch.data());

        for (len_t j = 0; j < a.size(); ++j) {
            const auto exact = [&](real_t pPrimary) {
                real_t lo = faces[j], hi = faces[j + 1];
                if (pole == 1) {
                    lo = -faces[j + 1];
                    hi = -faces[j];
                }
                if (hi <= 0)
                    return real_t(0);
                const real_t mu =
                    std::isinf(pPrimary) ? 1 : pPrimary / (std::hypot(real_t(1), pPrimary) + 1);
                const auto momentum = [&](real_t x) {
                    const real_t v = mu * std::max(real_t(0), x);
                    return v == 1 ? inf : 2 * v / ((1 - v) * (1 + v));
                };
                const real_t pLo = std::max(cutoff, momentum(lo)),
                             pHi = std::min(real_t(8), momentum(hi));
                if (pHi <= pLo)
                    return real_t(0);
                return (K::EvaluateMollerFlux(pHi, pPrimary) -
                        K::EvaluateMollerFlux(pLo, pPrimary)) /
                       (K::EvaluateMollerFlux(8, pPrimary) -
                        K::EvaluateMollerFlux(cutoff, pPrimary));
            };
            const real_t width = mg->GetDp2(j);
            // At a finite distance from the pole the full angular
            // distribution has a small physical correction to CH. At
            // fixed u and gyro angle phi, invert the *outgoing* face
            // y = u chi + b sqrt(1-chi^2) and integrate the exact flux.
            // These cells lie on the monotone part of that map.
            const auto beamCDF = [&](real_t face) {
                if (face <= 0)
                    return real_t(0);
                if (face >= 1)
                    return real_t(1);
                static const Q::GaussLegendreRule rule(8);
                const real_t mu = p1 / (std::hypot(real_t(1), p1) + 1);
                const real_t lower = K::EvaluateMollerFlux(cutoff, p1);
                const real_t total = K::EvaluateMollerFlux(8, p1) - lower;
                real_t sum = 0;
                for (len_t q = 0; q < rule.GetOrder(); ++q) {
                    const real_t u = 1 - 1e-8 * rule.GetNode(q);
                    for (len_t n = 0; n < 16; ++n) {
                        const real_t v = std::sqrt((1 - u) * (1 + u)) * std::cos(2 * M_PI * n / 16);
                        const real_t r2 = u * u + v * v;
                        const real_t chi = (u * face - v * std::sqrt(r2 - face * face)) / r2;
                        const real_t y = mu * chi;
                        const real_t p = 2 * y / ((1 - y) * (1 + y));
                        sum += rule.GetWeight(q) * (K::EvaluateMollerFlux(p, p1) - lower) /
                               (16 * total);
                    }
                }
                return sum;
            };
            const real_t finiteBeam = pole ? beamCDF(-faces[j]) - beamCDF(-faces[j + 1])
                                           : beamCDF(faces[j + 1]) - beamCDF(faces[j]);
            if (!std::isfinite(a[j]) || a[j] < 0 || std::abs(width * (a[j] - batch[j])) > 1e-13 ||
                std::abs(width * a[j] - finiteBeam) > 1e-10 ||
                std::abs(width * b[j] - exact(p1)) > 1e-12 ||
                std::abs(width * c[j] - exact(inf)) > 1e-12)
                return false;
        }
    }

    // The same finite-energy CH columns approach RP at fixed receiving
    // grid. Compare their absolute production as well as the pitch shape.
    auto fast = CylindricalGrid({-1, 0, 1}, 1, 2e7);
    DREAM::MollerEnergyKernel energy(target.get(), fast.get(), cutoff);
    DREAM::MollerDeltaAngleKernel beam(
        target.get(), fast.get(), cutoff, 64, 8, 4, OC::BOLTZMANN_MODEL_CHIU_HARVEY
    );
    const real_t rate = (K::EvaluateMollerFlux(8, inf) - K::EvaluateMollerFlux(cutoff, inf)) / 8;
    for (len_t pole = 0; pole < 2; ++pole) {
        const real_t w[] = {real_t(pole == 0), real_t(pole == 1)};
        std::vector<real_t> finite(mg->GetNp2()), infinite(finite.size());
        beam.AccumulatePitch(0, 0, 0, w, energy.DifferentialCS(0, 0), finite.data());
        rp.AccumulatePitch(0, 0, 0, w, rate, infinite.data());
        real_t difference = 0;
        for (len_t j = 0; j < finite.size(); ++j)
            difference += mg->GetDp2(j) * std::abs(finite[j] - infinite[j]);
        if (!std::isfinite(difference) || difference > 1e-6 * rate)
            return false;
    }

    // Asymmetric toroidal pitch cells exercise trapped folding and passing slivers.
    auto torus = KnockOnTest::ToroidalGrid(.3, {-1, -.93, -.77, -.32, 0, .36, .83, .97, 1});
    auto other =
        KnockOnTest::ToroidalGrid(.3, {-1, -.98, -.84, -.79, -.36, 0, .24, .61, .77, .93, .975, 1});
    Q::OrbitGeometry geometry(torus->GetRadialGrid()->GetFluxSurfaceAverager(), 0);
    KO::FieldDistribution field(torus->GetRadialGrid(), 0, 257);
    const Q::GaussLegendreRule rule(16), pitch(8);
    std::vector<real_t> a(other->GetNp2(0)), b(a.size());
    for (len_t l = 0; l < torus->GetNp2(0); ++l) {
        const real_t rawReference = KO::SetDeltaMatrixColumnOnGrid(
            0, .51, l, other.get(), torus.get(), a.data(), geometry, rule, pitch
        );
        const real_t raw = KO::SetFieldDistributionColumn(
            0, .51, l, other.get(), torus.get(), field, rule, pitch, b.data()
        );
        real_t error = 0;
        for (len_t j = 0; j < a.size(); ++j) {
            if (!std::isfinite(b[j]) || b[j] < 0)
                return false;
            error += other->GetMomentumGrid(0)->GetDp2(j) * std::abs(a[j] - b[j]);
        }
        if (error > 1e-4 || !std::isfinite(raw) || std::abs(raw - rawReference) > 1e-4)
            return false;
    }
    return true;
}

bool MollerDeltaAngleKernel::CheckMDK_GroupedSource() {
    using OC = DREAM::OptionConstants;
    constexpr real_t cutoff = .1;
    auto target = KnockOnTest::ToroidalGrid(
        .3, {-1, -.98, -.84, -.79, -.36, 0, .24, .61, .77, .93, .975, 1}, 2, 7, 0, 9
    );
    auto primary =
        KnockOnTest::ToroidalGrid(.3, {-1, -.93, -.77, -.32, 0, .36, .83, .97, 1}, 2, 6, 0, 25);
    DREAM::MollerEnergyKernel energy(target.get(), primary.get(), cutoff);
    const auto *mg = target->GetMomentumGrid(0);
    const len_t ni = mg->GetNp1(), nj = mg->GetNp2(), nk = primary->GetNp1(0);

    using R = DREAM::MollerPitchReconstruction;
    for (const auto &[model, scheme] :
         {std::pair{OC::BOLTZMANN_MODEL_FULL_MOLLER, R::CONSTANT},
          std::pair{OC::BOLTZMANN_MODEL_FULL_MOLLER, R::LINEAR},
          std::pair{OC::BOLTZMANN_MODEL_CHIU_HARVEY, R::CONSTANT},
          std::pair{OC::BOLTZMANN_MODEL_CHIU_HARVEY, R::LINEAR}}) {
        DREAM::MollerDeltaAngleKernel angle(
            target.get(), primary.get(), cutoff, 0, 8, 4, model, 257, 40, scheme
        );
        const len_t nl = angle.GetPrimaryPitchColumns(0);
        std::vector<real_t> W(nk * nl), out(ni * nj), reference(nj), row(nj), modified(ni * nk);
        for (len_t k = 0; k < nk; ++k)
            for (len_t l = 0; l < nl; ++l)
                W[k * nl + l] =
                    (k + l) % 5 == 0
                        ? 0
                        : (1 + real_t(k) / nk) *
                              std::cos(real_t(k + 2 * l)); // signed as well as zero values
        const auto verify = [&](const real_t *sigma) {
            std::vector<real_t> scratch(angle.GetPitchScratchSize());
            for (len_t ir = 0; ir < 2; ++ir) {
                angle.SetSource(ir, W.data(), sigma, scratch.data(), out.data());
                for (len_t i = 0; i < ni; ++i) {
                    std::fill(reference.begin(), reference.end(), 0);
                    std::fill(row.begin(), row.end(), 0);
                    for (len_t k = 0; k < nk; ++k)
                        angle.AccumulatePitch(
                            ir, i, k, W.data() + k * nl, sigma[i * nk + k], reference.data()
                        );
                    angle.AccumulatePitchAllPrimaries(
                        ir, i, W.data(), sigma + i * nk, scratch.data(), row.data()
                    );
                    if (model == OC::BOLTZMANN_MODEL_FULL_MOLLER) {
                        real_t sum = 0, expected = 0, absolute = 0;
                        for (len_t j = 0; j < nj; ++j)
                            sum += mg->GetDp2(j) * out[j * ni + i];
                        for (len_t k = 0; k < nk; ++k)
                            for (len_t l = 0; l < nl; ++l)
                                if (primary->GetVpOverP2AtZero(ir)[l] != 0) {
                                    const real_t term = sigma[i * nk + k] * W[k * nl + l];
                                    expected += term;
                                    absolute += std::abs(term);
                                }
                        if (std::abs(sum - expected) > 2e-11 * absolute)
                            return false;
                    }
                    real_t scale = 0;
                    for (auto x : reference)
                        scale = std::max(scale, std::abs(x));
                    for (len_t j = 0; j < nj; ++j) {
                        const real_t tol = 1e-12 * scale + 1e-300;
                        if (!std::isfinite(out[j * ni + i]) ||
                            std::abs(out[j * ni + i] - reference[j]) > tol ||
                            std::abs(row[j] - reference[j]) > tol)
                            return false;
                        if (target->GetVpOverP2AtZero(ir)[j] == 0 && out[j * ni + i] != 0)
                            return false;
                    }
                }
            }
            return true;
        };
        for (len_t q = 0; q < modified.size(); ++q)
            modified[q] = (q % 3 == 0 ? 0 : 0.5 + 0.01 * q) * energy.DifferentialCS()[q];
        if (!verify(energy.DifferentialCS()) || !verify(modified.data()))
            return false;
        energy.GridRebuilt();
        angle.GridRebuilt();
        if (!verify(energy.DifferentialCS()))
            return false;
    }
    // Empty support must overwrite a previously nonzero source, even when
    // the compiler has allocated a zero-length scratch buffer.
    DREAM::MollerDeltaAngleKernel empty(
        target.get(), primary.get(), 100, 8, 4, 2, OC::BOLTZMANN_MODEL_FULL_MOLLER, 257
    );
    std::vector<real_t> zero(ni * nj, 1), W(nk * primary->GetNp2(0), 1);
    empty.SetSource(0, W.data(), energy.DifferentialCS(), nullptr, zero.data());
    return std::all_of(zero.begin(), zero.end(), [](real_t x) { return x == 0; });
}
