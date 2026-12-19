/**
 * Left mode of the frozen avalanche operator. This quantity counts the
 * future contribution of descendants and need not lie between zero and one.
 */
#include <algorithm>
#include <cmath>
#include <numeric>
#include "DREAM/EquationSystem.hpp"
#include "DREAM/Equations/Kinetic/MollerBoltzmannOperator.hpp"
#include "DREAM/Equations/RosenbluthPutvinskiBoltzmann.hpp"
#include "DREAM/MollerKernelHandler.hpp"
#include "DREAM/Solver/SolverAvalanche.hpp"
#include "KineticFactor.hpp"

using namespace DREAM;

namespace {
    struct Transpose {
        Mat mat = nullptr;
        ~Transpose() { MatDestroy(&mat); }
    };

    struct View {
        Vec vec = nullptr;
        View(PetscInt n, real_t *x) {
            KineticFactor::Check(VecCreateSeqWithArray(PETSC_COMM_SELF, 1, n, x, &vec));
        }
        ~View() { VecDestroy(&vec); }
    };
}

/**
 * For R = (D-K)x = 0, D includes the mass shift Gamma M and K is the
 * knock-on gain. Solve with D^T and apply K^T directly from the CDF tables,
 * including both branches of the external RP source when present.
 */
void SolverAvalanche::SolveAdjoint(const Vector& x) {
    auto *grid = eqsys->GetHotTailGrid();
    const auto *kh = eqsys->GetMollerKernelHandler();
    const auto *density = unknowns->GetUnknownData(OptionConstants::UQTY_N_TOT);
    const auto *pole = kh->GetRP()->GetSource(RosenbluthPutvinskiBoltzmann::HOTTAIL, true);
    const real_t escape = density[0]*kh->GetRP()->GetProduction(RosenbluthPutvinskiBoltzmann::RUNAWAY_DENSITY);
    MollerBoltzmannOperator gain(grid, grid, unknowns, idF, kh->EnergyHotHot(), kh->AngleHotHot());
    auto applyTranspose = [&](const Vector& z, Vector& b) {
        gain.ApplyTranspose(z.data(), density, b.data());
        b[n] = external ? escape*z[n] + density[0]*std::inner_product(
            z.begin(), z.begin()+n, pole, real_t(0)) : 0;
    };

    Vector z(weight), m(x), b(n+1), y(n+1), column(n+1);
    const real_t total = std::inner_product(weight.begin(), weight.end(), x.begin(), real_t(0));
    if (!external)
        z[n] = 0;
    for (len_t i = 0; i <= n; i++)
        m[i] *= mass[i];
    FieldColumn(x, column);  // Restores x and E before assembly.
    AssembleShifted(gamma);
    // On fine kinetic grids, factoring the explicit transpose with
    // PARDISO can give a large residual in the left mode. Use the
    // forward matrix ordering for the loss boundary. Keep the existing
    // factorization for the reservoir and its optional Schur block.
    const bool solveTranspose = !external && (
        linearSolver == OptionConstants::LINEAR_SOLVER_MKL ||
        linearSolver == OptionConstants::LINEAR_SOLVER_MKL_SCHUR
    );
    Transpose dt;
    if (!solveTranspose)
        KineticFactor::Check(MatTranspose(jacobian.mat(), MAT_INITIAL_MATRIX, &dt.mat));
    KineticFactor factor;
    factor.Factor(solveTranspose ? jacobian.mat() : dt.mat, linearSolver,
        external ? static_cast<PetscInt>(n) : -1);

    // Keep z^T M x equal to the inventory. Algebraic multipliers are
    // needed in the solve but have no per-particle interpretation.
    real_t change = 1, rho = 0;
    for (len_t k = 0; k < 80 && change >= 1e-9; k++) {
        applyTranspose(z, b);
        factor.Solve(b, y, solveTranspose);
        rho = std::inner_product(y.begin(), y.end(), m.begin(), real_t(0))/total;
        if (!(rho > 0) || !std::isfinite(rho))
            throw SolverException("Avalanche left mode lost its normalization.");
        real_t peak = 0;
        change = 0;
        for (len_t i = 0; i <= n; i++) {
            y[i] /= rho;
            if (weight[i]) {
                peak = std::max(peak, std::abs(y[i])/weight[i]);
                change = std::max(change, std::abs(y[i]-z[i])/weight[i]);
            }
        }
        change /= peak;
        z.swap(y);
    }

    // Test the unscaled equation, independently of the iteration change.
    applyTranspose(z, b);
    View in(matrix_size, z.data()), out(matrix_size, y.data());
    KineticFactor::Check(MatMultTranspose(jacobian.mat(), in.vec, out.vec));
    real_t defect = 0, source = 0;
    for (len_t i = 0; i < matrix_size; i++) {
        defect += std::abs((y[i]-b[i])*x[i]);
        source += std::abs(b[i]*x[i]);
    }
    leftResidual = defect/source;
    slope = -std::inner_product(z.begin(), z.end(), column.begin(), real_t(0))/total;
    if (!(change < 1e-9 && std::abs(rho-1) < 1e-5 && leftResidual < 1e-5 && std::isfinite(slope)))
        throw SolverException("Unreliable avalanche left mode (change %g, scale %g, residual %g).",
            change, rho, leftResidual);

    value.resize(n+1);
    for (len_t i = 0; i <= n; i++)
        value[i] = weight[i] ? z[i]/weight[i] : 0;
}
