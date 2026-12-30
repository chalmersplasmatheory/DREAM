/**
 * Finite-volume reconstruction in the pitch at minimum field. At fixed
 * momentum, T maps centre heights to orbit-weighted averages. The code
 * works with inventories, so the corresponding matrix is H T H^{-1},
 * where H contains DREAM's native pitch volumes. Factor it once at setup.
 */
#include "DREAM/Equations/Kinetic/MollerPitchReconstruction.hpp"
#include "DREAM/DREAMException.hpp"
#include "DREAM/Equations/KnockOnFieldDistribution.hpp"
#include <algorithm>
#include <cmath>

using namespace DREAM;
namespace KO = KnockOnUtilities;

void MollerPitchReconstruction::Build(
    const FVM::Grid *grid, len_t ir, const std::vector<len_t> &indices,
    const KO::FieldDistribution &field
) {
    const auto *mg = grid->GetMomentumGrid(ir);
    const len_t n = indices.size();
    const real_t xiT = std::sqrt(field.GetBetaMax());
    const KO::Quadrature::GaussLegendreRule rule(16);
    const auto volume = [&](len_t i) { return mg->GetDp2(i) * grid->GetVpOverP2AtZero(ir)[i]; };
    // Never connect two different orbit branches or cross a void cell.
    // In a uniform field zero is an ordinary pitch.
    const auto branch = [&](len_t i) {
        if (xiT == 0 || mg->GetP2_f(i) >= xiT)
            return 1;
        if (mg->GetP2_f(i + 1) <= -xiT)
            return -1;
        if (mg->GetP2_f(i) >= 0 && mg->GetP2_f(i + 1) <= xiT)
            return 2;
        return 0;
    };
    cells.assign(n, {});
    lower.assign(n, 0);
    upper.assign(n, 0);
    diagonal.assign(n, 1);
    for (len_t l = 0; l < n; ++l) {
        const len_t i = indices[l];
        const int group = branch(i);
        const bool left = group && l > 0 && indices[l - 1] + 1 == i && branch(i - 1) == group;
        const bool right = group && l + 1 < n && indices[l + 1] == i + 1 && branch(i + 1) == group;
        if (!left && !right)
            continue;
        const real_t c = mg->GetP2(i);
        // Integrate over the entire outgoing sphere (unit probability).
        // Splitting here is cheap and makes the average matrix independent
        // of the contacts at any one scattering angle.
        const auto half = [&](real_t lo, real_t hi) {
            return field.CellMoments(1, {lo, hi}, {-1, 1}, false, rule, rule, c);
        };
        auto moments = half(mg->GetP2_f(i), c);
        moments += half(c, mg->GetP2_f(i + 1));
        if (!(moments.mass > 0))
            throw DREAMException("MollerPitchReconstruction: empty primary pitch cell.");
        const auto side = [&](len_t r, real_t integral) -> Side {
            const len_t k = indices[r];
            const real_t inverse = 1 / (mg->GetP2(k) - c);
            const real_t mean = inverse * integral / moments.mass;
            const real_t scale = volume(i) / volume(k);
            diagonal[l] -= mean;
            (r < l ? lower[l] : upper[l]) += mean * scale;
            return {r, inverse, mean, scale};
        };
        // At the end of each branch extrapolate from the last two centres.
        auto &cell = cells[l];
        cell.left = side(left ? l - 1 : l + 1, moments.left);
        cell.right = side(right ? l + 1 : l - 1, moments.right);
    }

    // Thomas factorization. Store reciprocal pivots for the repeated solves.
    for (len_t l = 0; l < n; ++l) {
        if (l > 0) {
            lower[l] *= diagonal[l - 1];
            diagonal[l] -= lower[l] * upper[l - 1];
        }
        if (!(diagonal[l] > 0))
            throw DREAMException("MollerPitchReconstruction: invalid pivot.");
        diagonal[l] = 1 / diagonal[l];
    }
}

/**
 * Form one matrix of signed basis responses per scattering cosine. Subtract
 * the numerical mean of each side moment and restore its prescribed mean.
 * This keeps the column sums consistent with the same T at every angle.
 */
void MollerPitchReconstruction::AddColumn(
    len_t l, const FVM::MomentumGrid *mg, const real_t *mass, const KO::PitchSlopes &slopes,
    real_t *matrix
) const {
    const auto &cell = cells[l];
    const len_t nj = mg->GetNp2();
    real_t *own = matrix + l * nj;
    for (len_t j = 0; j < nj; ++j)
        own[j] += mass[j];
    if (cell.left.inverseWidth == 0)
        return;

    const auto distribute = [&](const Side &side, const std::vector<real_t> &moment) {
        real_t mean = 0;
        for (len_t j = 0; j < nj; ++j)
            mean += mg->GetDp2(j) * moment[j];
        const real_t correction = side.mean - side.inverseWidth * mean;
        real_t *neighbour = matrix + side.neighbour * nj;
        for (len_t j = 0; j < nj; ++j) {
            const real_t change = moment[j] * side.inverseWidth + mass[j] * correction;
            own[j] -= change;
            neighbour[j] += side.scale * change;
        }
    };
    distribute(cell.left, slopes.left);
    distribute(cell.right, slopes.right);
}

void MollerPitchReconstruction::Solve(real_t *row) const {
    const len_t n = diagonal.size();
    for (len_t l = 1; l < n; ++l)
        row[l] -= lower[l] * row[l - 1];
    if (!n)
        return;
    row[n - 1] *= diagonal[n - 1];
    for (len_t l = n - 1; l > 0; --l)
        row[l - 1] = (row[l - 1] - upper[l - 1] * row[l]) * diagonal[l - 1];
}

/** Apply the transposed inverse of the inventory-to-nodal system. */
void MollerPitchReconstruction::SolveTranspose(real_t *row) const {
    const len_t n = diagonal.size();
    if (!n) return;
    row[0] *= diagonal[0];
    for (len_t l = 1; l < n; ++l)
        row[l] = (row[l] - upper[l-1]*row[l-1])*diagonal[l];
    for (len_t l = n-1; l > 0; --l)
        row[l-1] -= lower[l]*row[l];
}
