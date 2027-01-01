/**
 * Tabulate pitch redistribution once per flux surface. During a time step
 * only the primary weights change. First sum them over primary momentum
 * at fixed scattering cosine, then apply the corresponding pitch columns.
 */
#include "DREAM/Equations/Kinetic/MollerDeltaAngleKernel.hpp"
#include "../MollerSharedTable.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "DREAM/DREAMException.hpp"
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"
#include "DREAM/IO.hpp"

using namespace DREAM;

namespace {
constexpr len_t batchSize = 4;
} // namespace

MollerDeltaAngleKernel::MollerDeltaAngleKernel(
    const FVM::Grid *gridK, const FVM::Grid *gridP, real_t pCutoff, len_t nXiStars,
    len_t poloidalOrder, len_t pitchOrder, OptionConstants::boltzmann_model model, len_t fieldNodes,
    len_t scatteringResolution, MollerPitchReconstruction::Scheme scheme, bool printTiming
)
    : gridK(gridK), gridP(gridP), pCutoff(pCutoff), nXiStars(nXiStars),
      poloidalOrder(poloidalOrder), pitchOrder(pitchOrder),
      scatteringResolution(scatteringResolution), model(model), fieldNodes(fieldNodes),
      scheme(scheme), printTiming(printTiming) {
    if (model != OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER && !UsesChiuHarvey() &&
        model != OptionConstants::BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI)
        throw DREAMException("MollerDeltaAngleKernel: unknown Boltzmann model.");
    if (!std::isfinite(pCutoff) || pCutoff <= 0)
        throw DREAMException("MollerDeltaAngleKernel: expected a finite positive cutoff.");
    if (scatteringResolution == 0 || nXiStars == 1 || fieldNodes < 2 || poloidalOrder < 1 ||
        pitchOrder < 1)
        throw DREAMException("MollerDeltaAngleKernel: invalid quadrature order or table size.");

    GridRebuilt();
}

void MollerDeltaAngleKernel::ValidateGridAssumptions() const {
    const bool infinite = model == OptionConstants::BOLTZMANN_MODEL_ROSENBLUTH_PUTVINSKI;
    if (!gridK)
        throw DREAMException("MollerDeltaAngleKernel: missing knock-on grid.");
    if ((gridP == nullptr) != infinite)
        throw DREAMException("MollerDeltaAngleKernel: only RP requires a null primary grid.");
    if (gridP && gridP->GetNr() != gridK->GetNr())
        throw DREAMException("MollerDeltaAngleKernel: the grids must have the same Nr.");

    for (len_t ir = 1; ir < gridK->GetNr(); ++ir) {
        if (gridK->GetMomentumGrid(ir) != gridK->GetMomentumGrid(0) ||
            (gridP && gridP->GetMomentumGrid(ir) != gridP->GetMomentumGrid(0)))
            throw DREAMException(
                "MollerDeltaAngleKernel: momentum grids must be shared across radii."
            );
    }
}

void MollerDeltaAngleKernel::GridRebuilt() {
    ValidateGridAssumptions();
    surfaces.clear();
    surfaces.resize(gridK->GetNr());
    scratchSize = 0;

    for (len_t ir = 0; ir < gridK->GetNr(); ++ir) {
        const auto *incident = gridP ? gridP->GetMomentumGrid(ir) : nullptr;
        const KnockOnUtilities::FieldDistribution field(gridK->GetRadialGrid(), ir, fieldNodes);
        const MollerScatteringGrid mesh(
            gridK->GetMomentumGrid(ir), pCutoff, field.GetBetaMax(), nXiStars,
            UsesChiuHarvey() ? nullptr : incident, scatteringResolution
        );
        // The pitch table can dominate initialization. Report its actual
        // size before starting the quadrature, including in redirected logs.
        if (printTiming && model == OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER) {
            IO::PrintInfo(
                "Building full Møller table at radius %zu/%zu with %zu %s scattering samples "
                "(%zu primary and %zu secondary pitch cells).",
                ir + 1, gridK->GetNr(), mesh.GetSamples().size(),
                mesh.IsQuadratic() ? "quadratic contact" : "linear",
                incident->GetNp2(), gridK->GetNp2(ir)
            );
            std::fflush(stdout);
        }
        auto &s = surfaces[ir];
        s.momentum = mesh.BuildWeights(incident);
        if (s.momentum.groups.empty())
            continue;

        BuildPitchTable(ir, mesh, field);
        const len_t nl = s.incidentPitch.size();
        const len_t np = incident ? incident->GetNp1() : 1;
        const len_t packing =
            (nl == GetPrimaryPitchColumns(ir) && !s.reconstruction.HasSolve()) ? 0 : np * nl;
        const len_t ni = gridK->GetNp1(ir), nj = s.receivingPitch.size();
        if (nl > 2 && ni >= batchSize) {
            s.byAngle.resize(s.values.size());
            const auto &weights = s.momentum;
            for (len_t i = 0; i < ni; ++i)
                for (len_t g = weights.rowOffsets[i]; g < weights.rowOffsets[i + 1]; ++g)
                    s.byAngle[weights.groups[g].angular].push_back({i, g});
            scratchSize = std::max(scratchSize, packing + batchSize * nl + ni * nj);
        } else
            scratchSize = std::max(scratchSize, packing + nl + nj);
    }
}

/**
 * For a quadratic with endpoint columns L,R and midpoint M, the middle
 * Bernstein control is B = 2 M - (L+R)/2. Clip negative entries of B and
 * restore its unit pitch integral. All three controls are now probability
 * densities, as is any convex combination of them. Limit once at setup,
 * independently of the primary distribution and its sign.
 */
static void SetMiddleControl(
    const FVM::MomentumGrid *mg, const real_t *left, real_t *middle, const real_t *right
) {
    real_t integral = 0;
    for (len_t j = 0; j < mg->GetNp2(); ++j) {
        middle[j] = std::max(real_t(0), 2 * middle[j] - (left[j] + right[j]) / 2);
        integral += mg->GetDp2(j) * middle[j];
    }
    // Before clipping, the integral is one. Clipping can only raise it.
    if (!(integral > 0) || !std::isfinite(integral))
        throw DREAMException("MollerDeltaAngleKernel: invalid quadratic pitch control.");
    for (len_t j = 0; j < mg->GetNp2(); ++j)
        middle[j] /= integral;
}

/**
 * Store one angular slice at a time. Only the previous endpoint of each
 * primary column has to survive until the next panel. Remove void cells
 * and trim exact zeros from the ends without discarding small tails.
 */
void MollerDeltaAngleKernel::BuildPitchTable(
    len_t ir, const MollerScatteringGrid &mesh, const KnockOnUtilities::FieldDistribution &field
) {
    using KnockOnUtilities::Quadrature::GaussLegendreRule;
    const GaussLegendreRule fieldRule(poloidalOrder), pitchRule(pitchOrder);
    const auto *primary = model == OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER ? gridP : nullptr;
    const auto *mg = gridK->GetMomentumGrid(ir);
    const auto &samples = mesh.GetSamples();
    const bool quadratic = mesh.IsQuadratic();
    const len_t nTargets = mg->GetNp2();
    auto &s = surfaces[ir];
    for (len_t l = 0; l < GetPrimaryPitchColumns(ir); ++l)
        if (!primary || primary->GetVpOverP2AtZero(ir)[l] != 0)
            s.incidentPitch.push_back(l);
    for (len_t j = 0; j < nTargets; ++j)
        if (gridK->GetVpOverP2AtZero(ir)[j] != 0)
            s.receivingPitch.push_back(j);

    const len_t nl = s.incidentPitch.size(), nj = s.receivingPitch.size();
    s.columns.resize(samples.size() * nl);
    s.values.resize(samples.size());
    // Keep short runs quiet. For a slow Full table, report completed
    // samples even with timing disabled. Check once per angular block,
    // outside both pitch loops, and flush redirected campaign logs.
    using Clock = std::chrono::steady_clock;
    auto nextReport = Clock::now() + std::chrono::seconds(10);
    const auto reportProgress = [&](len_t completed) {
        if (!primary || completed == samples.size() || Clock::now() < nextReport)
            return;
        IO::PrintInfo(
            "Full Møller table at radius %zu/%zu, %zu of %zu scattering samples complete.",
            ir + 1, gridK->GetNr(), completed, samples.size()
        );
        std::fflush(stdout);
        nextReport = Clock::now() + std::chrono::minutes(1);
    };

    std::vector<real_t> compact(nj);
    const auto store = [&](len_t m, len_t l, const real_t *column) {
        for (len_t j = 0; j < nj; ++j)
            compact[j] = column[s.receivingPitch[j]];
        len_t first = 0, end = nj;
        while (first < end && compact[first] == 0)
            ++first;
        while (end > first && compact[end - 1] == 0)
            --end;
        auto &values = s.values[m];
        s.columns[m * nl + l] = {first, end - first, values.size()};
        values.insert(values.end(), compact.begin() + first, compact.begin() + end);
    };

    if (primary && scheme != MollerPitchReconstruction::CONSTANT) {
        s.reconstruction.Build(primary, ir, s.incidentPitch, field);
        KnockOnUtilities::PitchSlopes slopes;
        std::vector<real_t> column(nTargets), matrix(nl * nTargets), previous, middle;
        for (len_t m = 0; m < samples.size(); ++m) {
            std::fill(matrix.begin(), matrix.end(), 0);
            for (len_t l = 0; l < nl; ++l) {
                KnockOnUtilities::SetFieldDistributionColumn(
                    ir, samples[m], s.incidentPitch[l], gridK, primary, field, fieldRule, pitchRule,
                    column.data(), &slopes
                );
                s.reconstruction.AddColumn(l, mg, column.data(), slopes, matrix.data());
            }
            // Signed basis functions need the linear transformation to
            // Bernstein controls, without clipping or renormalizing them.
            if (quadratic && m % 2) {
                middle.swap(matrix);
                matrix.resize(nl * nTargets);
                continue;
            }
            if (quadratic && m > 0) {
                for (len_t i = 0; i < matrix.size(); ++i)
                    middle[i] = 2 * middle[i] - (matrix[i] + previous[i]) / 2;
                for (len_t l = 0; l < nl; ++l)
                    store(m - 1, l, middle.data() + l * nTargets);
                s.values[m - 1].shrink_to_fit();
            }
            for (len_t l = 0; l < nl; ++l)
                store(m, l, matrix.data() + l * nTargets);
            s.values[m].shrink_to_fit();
            if (quadratic)
                previous = matrix;
            reportProgress(m + 1);
        }
        return;
    }

    // Build the default constant-primary Full table from shared pitch faces.
    // Respect explicit quadrature orders. Pole and slope columns still use
    // their specialized integrals. The direct evaluator is also the fallback
    // for unsupported field distributions or poorly conditioned columns.
    const bool useShared = primary && poloidalOrder == 8 && pitchOrder == 8;
    const auto start = Clock::now();
    auto shared = useShared ? KnockOnUtilities::TrySharedTable(
        ir,gridK,primary,field,s.incidentPitch,printTiming
    ) : nullptr;
    if (useShared && !shared && printTiming)
        std::fprintf(stderr, "Shared Moller: direct integration on surface=%zu.\n", size_t(ir));
    std::vector<real_t> endpoint, midpoint;
    len_t fallbacks = 0;
    auto slice = [&](len_t index, std::vector<real_t> &masses) {
        try {
            masses = shared->engine.run(samples[index]);
        } catch (const std::runtime_error &) {
            masses.clear();
            ++fallbacks;
        }
    };

    std::vector<real_t> previous(quadratic ? nl * nTargets : 0), middle(nTargets), right(nTargets);
    for (len_t m = 0; m < samples.size(); m += quadratic ? 2 : 1) {
        if (shared) {
            slice(m,endpoint);
            if (quadratic && m>0) slice(m-1,midpoint);
        }
        s.values[m].reserve(nl * nj);
        if (quadratic && m > 0)
            s.values[m - 1].reserve(nl * nj);
        for (len_t l = 0; l < nl; ++l) {
            const auto evaluate = [&](len_t index, real_t *column) {
                if (shared) {
                    const auto &mass = index==m ? endpoint : midpoint;
                    if (!mass.empty()) {
                        const real_t *row = mass.data() + l*nTargets;
                        real_t norm=0;
                        for (len_t j=0; j<nTargets; ++j) norm += row[j];
                        if (std::isfinite(norm) && norm>0) {
                            for (len_t j=0; j<nTargets; ++j)
                                column[j] = row[j]/norm/mg->GetDp2(j);
                            return;
                        }
                        ++fallbacks;
                    }
                }
                KnockOnUtilities::SetFieldDistributionColumn(
                    ir, samples[index], s.incidentPitch[l], gridK, primary, field, fieldRule,
                    pitchRule, column
                );
            };
            evaluate(m, right.data());
            if (quadratic) {
                real_t *left = previous.data() + l * nTargets;
                if (m > 0) {
                    evaluate(m - 1, middle.data());
                    SetMiddleControl(mg, left, middle.data(), right.data());
                    store(m - 1, l, middle.data());
                }
                std::copy(right.begin(), right.end(), left);
            }
            store(m, l, right.data());
        }
        s.values[m].shrink_to_fit();
        if (quadratic && m > 0)
            s.values[m - 1].shrink_to_fit();
        reportProgress(m + 1);
    }
    if (shared && printTiming) {
        const auto &q = shared->engine.stats;
        std::fprintf(stderr, "Shared Moller: surface=%zu samples=%zu columns=%zu seconds=%.8g active=%lld repairs=%lld numeric_fallbacks=%zu\n",
            size_t(ir),samples.size(),size_t(nl),std::chrono::duration<real_t>(Clock::now()-start).count(),
            q.active,q.repair,size_t(fallbacks));
    }
}

/** Pack represented primary columns once, leaving the rest of the buffer for one row. */
const real_t *
MollerDeltaAngleKernel::PackPrimaryWeights(len_t ir, const real_t *W, real_t *&work) const {
    const auto &indices = surfaces[ir].incidentPitch;
    const len_t nColumns = GetPrimaryPitchColumns(ir);
    const auto &reconstruction = surfaces[ir].reconstruction;
    if (indices.size() == nColumns && !reconstruction.HasSolve())
        return W;

    const len_t np = gridP ? gridP->GetNp1(ir) : 1;
    const real_t *packed = work;
    for (len_t k = 0; k < np; ++k) {
        real_t *row = work;
        for (len_t l : indices)
            *work++ = W[k * nColumns + l];
        if (reconstruction.HasSolve())
            reconstruction.Solve(row);
    }

    return packed;
}

/** U_iml = sum_k S_ik b_ikm W_kl at fixed outgoing row and angle. */
static void SumPrimaryMomenta(
    const MollerScatteringGrid::Weights &weights, const MollerScatteringGrid::Group &group,
    const real_t *packed, const real_t *sigma, len_t nl, real_t *u
) {
    const real_t *b = weights.values.data() + group.offset;
    const real_t *S = sigma + group.firstPrimary;
    const real_t *w = packed + group.firstPrimary * nl;

    // Accumulate four consecutive momenta per pass over u. Preserve
    // the order of the k sum, including the final incomplete group.
    std::fill_n(u, nl, 0);
    len_t k = 0;
    for (; k + 3 < group.count; k += 4, w += 4 * nl) {
        const real_t a0 = b[k] * S[k], a1 = b[k + 1] * S[k + 1];
        const real_t a2 = b[k + 2] * S[k + 2], a3 = b[k + 3] * S[k + 3];
        for (len_t l = 0; l < nl; ++l)
            u[l] = u[l] + a0 * w[l] + a1 * w[nl + l] + a2 * w[2 * nl + l] + a3 * w[3 * nl + l];
    }
    for (; k < group.count; ++k, w += nl) {
        const real_t a = b[k] * S[k];
        for (len_t l = 0; l < nl; ++l)
            u[l] += a * w[l];
    }
}

/**
 * Reuse a pitch column for up to four outgoing momentum rows. The order
 * of the sums in k, m and l for any one output is unchanged. Accumulate
 * on the compact pitch grid, then transpose once to DREAM's [j][i] order.
 */
void MollerDeltaAngleKernel::AccumulateByAngle(
    const Surface &s, len_t npK, len_t npP, const real_t *packed, const real_t *sigma, real_t *work,
    real_t *out
) {
    const len_t nl = s.incidentPitch.size(), nj = s.receivingPitch.size();
    real_t *u = work, *pitch = work + batchSize * nl;
    std::fill_n(pitch, npK * nj, 0);
    for (len_t m = 0; m < s.byAngle.size(); ++m) {
        const auto &rows = s.byAngle[m];
        for (len_t first = 0; first < rows.size(); first += batchSize) {
            const len_t count = std::min<len_t>(batchSize, rows.size() - first);
            real_t *dest[batchSize];
            for (len_t r = 0; r < count; ++r) {
                const auto &entry = rows[first + r];
                const auto &group = s.momentum.groups[entry.group];
                dest[r] = pitch + entry.row * nj;
                SumPrimaryMomenta(
                    s.momentum, group, packed, sigma + entry.row * npP, nl, u + r * nl
                );
            }
            for (len_t l = 0; l < nl; ++l) {
                const auto &column = s.columns[m * nl + l];
                if (column.count == 0)
                    continue;
                const real_t *d = s.values[m].data() + column.offset;
                if (count == 4 && u[l] && u[nl + l] && u[2 * nl + l] && u[3 * nl + l]) {
                    const real_t a0 = u[l], a1 = u[nl + l], a2 = u[2 * nl + l], a3 = u[3 * nl + l];
                    real_t *p0 = dest[0] + column.first, *p1 = dest[1] + column.first;
                    real_t *p2 = dest[2] + column.first, *p3 = dest[3] + column.first;
                    // Each angle has at most one group per outgoing momentum.
                    // The four pitch rows are disjoint and d is a separate table.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC ivdep
#endif
                    for (len_t j = 0; j < column.count; ++j) {
                        p0[j] += a0 * d[j];
                        p1[j] += a1 * d[j];
                        p2[j] += a2 * d[j];
                        p3[j] += a3 * d[j];
                    }
                } else {
                    // Incomplete batch or sparse incident distribution.
                    for (len_t r = 0; r < count; ++r) {
                        const real_t a = u[r * nl + l];
                        if (a == 0)
                            continue;
                        real_t *p = dest[r] + column.first;
                        for (len_t j = 0; j < column.count; ++j)
                            p[j] += a * d[j];
                    }
                }
            }
        }
    }
    for (len_t i = 0; i < npK; ++i)
        for (len_t j = 0; j < nj; ++j)
            out[s.receivingPitch[j] * npK + i] = pitch[i * nj + j];
}

/**
 * U_ml = sum_k S_ik b_ikm W_kl,   C_ij += sum_ml D_mjl U_ml.
 * Complete one (i,m) group at a time to keep both pitch vectors small.
 * Multiplying by the shared energy table here avoids duplicating S*b
 * for each radius. The contiguous inner loops run over pitch.
 */
void MollerDeltaAngleKernel::AccumulateRow(
    const Surface &s, len_t i, const real_t *packed, const real_t *sigma, real_t *work, real_t *out,
    len_t stride
) {
    const len_t nl = s.incidentPitch.size(), nj = s.receivingPitch.size();
    real_t *u = work, *pitch = work + nl;
    std::fill_n(pitch, nj, 0);
    const auto &weights = s.momentum;
    for (len_t g = weights.rowOffsets[i]; g < weights.rowOffsets[i + 1]; ++g) {
        const auto &group = weights.groups[g];
        SumPrimaryMomenta(weights, group, packed, sigma, nl, u);
        for (len_t l = 0; l < nl; ++l) {
            const auto &column = s.columns[group.angular * nl + l];
            if (u[l] == 0 || column.count == 0)
                continue;
            const real_t *d = s.values[group.angular].data() + column.offset;
            const real_t factor = u[l];
            for (len_t j = 0; j < column.count; ++j)
                pitch[column.first + j] += factor * d[j];
        }
    }
    for (len_t j = 0; j < nj; ++j)
        out[s.receivingPitch[j] * stride] += pitch[j];
}

void MollerDeltaAngleKernel::SetSource(
    len_t ir, const real_t *W, const real_t *sigma, real_t *scratch, real_t *out
) const {
    const auto &s = surfaces[ir];
    std::fill_n(out, gridK->GetMomentumGrid(ir)->GetNCells(), 0);
    if (s.incidentPitch.empty())
        return;

    const len_t npK = gridK->GetNp1(ir), npP = gridP ? gridP->GetNp1(ir) : 1;
    const real_t *packed = PackPrimaryWeights(ir, W, scratch);
    if (!s.byAngle.empty()) {
        AccumulateByAngle(s, npK, npP, packed, sigma, scratch, out);
        return;
    }
    for (len_t i = 0; i < npK; ++i)
        AccumulateRow(s, i, packed, sigma + i * npP, scratch, out + i, npK);
}

void MollerDeltaAngleKernel::AccumulatePitchAllPrimaries(
    len_t ir, len_t i, const real_t *W, const real_t *sigma, real_t *scratch, real_t *out
) const {
    const auto &s = surfaces[ir];
    if (s.incidentPitch.empty())
        return;
    const real_t *packed = PackPrimaryWeights(ir, W, scratch);
    AccumulateRow(s, i, packed, sigma, scratch, out, 1);
}

/** Apply a single incident momentum column without packing the primary grid. */
void MollerDeltaAngleKernel::AccumulatePitch(
    len_t ir, len_t i, len_t k, const real_t *W, real_t sigma, real_t *out
) const {
    const auto &s = surfaces[ir];
    const auto &weights = s.momentum;
    const len_t nl = s.incidentPitch.size();
    std::vector<real_t> solved;
    if (s.reconstruction.HasSolve()) {
        solved.reserve(nl);
        for (len_t l : s.incidentPitch)
            solved.push_back(W[l]);
        s.reconstruction.Solve(solved.data());
    }
    for (len_t g = weights.rowOffsets[i]; g < weights.rowOffsets[i + 1]; ++g) {
        const auto &group = weights.groups[g];
        if (k < group.firstPrimary || k - group.firstPrimary >= group.count)
            continue;
        const real_t factor = sigma * weights.values[group.offset + k - group.firstPrimary];
        for (len_t l = 0; l < nl; ++l) {
            const real_t a = factor * (solved.empty() ? W[s.incidentPitch[l]] : solved[l]);
            const auto &column = s.columns[group.angular * nl + l];
            for (len_t j = 0; j < column.count; ++j)
                out[s.receivingPitch[column.first + j]] +=
                    a * s.values[group.angular][column.offset + j];
        }
    }
}
