/**
 * Probability of reaching an upper momentum face before a lower face.
 * Single-particle transport excludes all seed and multiplication terms.
 */
#include <algorithm>
#include <cmath>
#include <map>
#include <memory>
#include <queue>
#include "DREAM/EquationSystem.hpp"
#include "DREAM/Settings/SimulationGenerator.hpp"
#include "DREAM/Solver/RunawayProbability.hpp"
#include "FVM/Equation/BoundaryConditions/PXiExternalLoss.hpp"
#include "KineticFactor.hpp"

using namespace DREAM;

namespace {
    using Vector = std::vector<real_t>;
    using Row = std::map<len_t, real_t>;

    // Eliminate algebraic copies before taking the transpose. W converts
    // cell values to particle inventories. DREAM assembles minus the
    // forward generator, so this gives -Q = (W S W^-1)^T.
    std::vector<Row> BackwardRows(Mat S, const Vector& W) {
        const len_t n = W.size();
        std::vector<Row> expansion(n), rows(n);
        for (len_t i = 0; i < n; i++) {
            if (W[i]) {
                expansion[i][i] = 1;
                continue;
            }
            PetscInt count;
            const PetscInt *js;
            const real_t *a;
            KineticFactor::Check(MatGetRow(S, i, &count, &js, &a));
            for (PetscInt k = 0; k < count; k++)
                if (a[k])
                    expansion[i][js[k]] = a[k];
            KineticFactor::Check(MatRestoreRow(S, i, &count, &js, &a));
            const real_t diag = expansion[i][i];
            expansion[i].erase(i);
            if (!diag || expansion[i].empty())
                throw SolverException("Missing trapped-pitch mirror constraint.");
            for (auto& entry : expansion[i]) {
                if (!W[entry.first])
                    throw SolverException("Coupled inactive constraints in the first-passage problem.");
                entry.second /= -diag;
            }
        }
        for (len_t i = 0; i < n; i++) {
            if (!W[i])
                continue;
            PetscInt count;
            const PetscInt *js;
            const real_t *a;
            KineticFactor::Check(MatGetRow(S, i, &count, &js, &a));
            for (PetscInt k = 0; k < count; k++) {
                if (!a[k])
                    continue;
                for (const auto& entry : expansion[js[k]]) {
                    const len_t j = entry.first;
                    rows[j][i] += a[k]*entry.second*W[i]/W[j];
                }
            }
            KineticFactor::Check(MatRestoreRow(S, i, &count, &js, &a));
        }
        return rows;
    }

    // Reject a closed communicating class before attempting the LU solve.
    void CheckReachability(const std::vector<std::vector<len_t>>& incoming, std::queue<len_t>& ends) {
        std::vector<bool> reached(incoming.size());
        while (!ends.empty()) {
            const len_t i = ends.front();
            ends.pop();
            if (reached[i])
                continue;
            reached[i] = true;
            for (len_t j : incoming[i])
                if (!reached[j])
                    ends.push(j);
        }
        if (std::find(reached.begin(), reached.end(), false) != reached.end())
            throw SolverException("A first-passage state cannot reach either absorbing face.");
    }
}

RunawayProbability::RunawayProbability(EquationSystem *eq, real_t lo, real_t hi, bool timeMoment)
    : eqsys(eq) {
    auto *grid = eq->GetHotTailGrid();
    auto *s = eq->GetSettings();
    if (!grid || grid->GetNr() != 1 || eq->HasRunawayGrid() ||
        eq->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI ||
        grid->GetMomentumGrid(0)->GetNp2() < 2 ||
        s->GetInteger("eqsys/f_hot/mode") != OptionConstants::UQTY_DISTRIBUTION_MODE_NUMERICAL ||
        s->GetInteger("collisions/collfreq_mode") != OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_SUPERTHERMAL ||
        s->GetInteger("eqsys/f_hot/transport/type") != OptionConstants::EQTERM_TRANSPORT_NONE ||
        s->GetInteger("eqsys/f_hot/timevaryingbmode") != OptionConstants::EQTERM_TIMEVARYINGB_MODE_NEGLECT ||
        s->GetInteger("eqsys/f_hot/ripplemode") != OptionConstants::EQTERM_RIPPLE_MODE_NEGLECT ||
        s->GetInteger("eqsys/f_hot/boundarycondition") != FVM::BC::PXiExternalLoss::BC_F_0)
        throw SettingsException("Runaway probability requires a single superthermal p-xi surface with BC_F_0, fixed geometry, no ripple and no radial transport.");

    const auto *mg = grid->GetMomentumGrid(0);
    const len_t np = mg->GetNp1();
    if (!(mg->GetP1_f(0) < lo && lo < hi && hi <= mg->GetP1_f(np)))
        throw SettingsException("Require pmin < pLower < pUpper <= pmax for runaway probability.");
    lower = upper = 0;
    while (lower < np && mg->GetP1(lower) < lo) lower++;
    while (upper < np && mg->GetP1(upper) < hi) upper++;
    if (!lower || lower >= upper)
        throw SettingsException("Choose two distinct momentum faces, with at least one cell below pLower.");
    pLower = mg->GetP1_f(lower);
    pUpper = mg->GetP1_f(upper);
    probability.resize(mg->GetNCells());
    if (timeMoment)
        moment.resize(mg->GetNCells());
}

void RunawayProbability::Rebuild(const real_t t) {
    auto *u = eqsys->GetUnknownHandler();
    auto *s = eqsys->GetSettings();
    auto *grid = eqsys->GetHotTailGrid();
    const auto *mg = grid->GetMomentumGrid(0);
    const len_t n = mg->GetNCells(), np = mg->GetNp1();

    // On the supported fixed grid these are all time-dependent inputs.
    // In particular, changing the test distribution does not invalidate q.
    Vector state;
    for (const auto *name : {OptionConstants::UQTY_E_FIELD, OptionConstants::UQTY_N_COLD,
        OptionConstants::UQTY_T_COLD, OptionConstants::UQTY_ION_SPECIES}) {
        const auto id = u->GetUnknownID(name);
        const real_t *data = u->GetUnknownData(id);
        state.insert(state.end(), data, data+u->GetUnknown(id)->NumberOfElements());
    }
    if (state == background)
        return;

    // Evaluate coefficients from the saved state. Do not disturb live
    // collision caches, interpolation, Jacobians or time histories.
    auto *ions = eqsys->GetIonHandler();
    auto names = ions->GetNameList(), tritium = ions->GetTritiumNameList();
    std::vector<std::string> hydrogen;
    for (len_t j = 0; j < ions->GetNZ(); j++)
        if (ions->IsHydrogen(j))
            hydrogen.push_back(names[j]);
    auto *charges = new len_t[ions->GetNZ()];  // ownership passes to IonHandler
    std::copy_n(ions->GetZs(), ions->GetNZ(), charges);
    IonHandler local(grid->GetRadialGrid(), u, charges, ions->GetNZ(), names, tritium, hydrogen);
    local.Rebuild();
    const auto type = eqsys->GetHotTailGridType();
    std::unique_ptr<CollisionQuantityHandler> collisions(
        SimulationGenerator::ConstructCollisionQuantityHandler(type, grid, u, &local, s));
    const auto f = u->GetUnknownID(OptionConstants::UQTY_F_HOT);
    RipplePitchScattering *ripple = nullptr;
    SynchrotronTerm *synchrotron = nullptr;
    TimeVaryingBTerm *varying = nullptr;
    std::unique_ptr<FVM::Operator> op(SimulationGenerator::ConstructEquation_f_general(
        s, "eqsys/f_hot", eqsys, f, grid, type, collisions.get(), true, true,
        nullptr, nullptr, nullptr, &ripple, &synchrotron, &varying, false, false
    ));
    const auto upwind = FVM::AdvectionInterpolationCoefficient::AD_INTERP_UPWIND;
    op->GetInterpolationCoeff1()->SetInterpolationMethod(upwind);
    op->GetInterpolationCoeff2()->SetInterpolationMethod(upwind);
    collisions->Rebuild();
    op->RebuildTerms(t, 0, u);

    FVM::Matrix S(n, n, std::min<len_t>(n, 32));
    op->SetJacobianBlock(f, f, &S, u->GetUnknownData(f));
    S.PartialAssemble();
    op->SetJacobianBlockBC(f, f, &S, u->GetUnknownData(f));
    S.Assemble();

    Vector W(n);
    std::vector<PetscInt> id(n, -1);
    PetscInt count = 0;
    for (len_t i = 0; i < n; i++) {
        W[i] = grid->GetVp(0,i%np,i/np)*mg->GetDp1(i%np)*mg->GetDp2(i/np)/grid->GetVpVol(0);
        if (W[i] && i%np >= lower && i%np < upper)
            id[i] = count++;
        probability[i] = W[i] && i%np >= upper ? 1 : 0;
    }
    const auto rows = BackwardRows(S.mat(), W);
    FVM::Matrix A(count, count, std::min<PetscInt>(count, 32));
    Vector rhs(count), q(count), diagonal(count);
    std::queue<len_t> ends;
    std::vector<std::vector<len_t>> incoming(count);
    for (len_t j = 0; j < n; j++) {
        const PetscInt k = id[j];
        if (k < 0)
            continue;
        const auto diag = rows[j].find(j);
        if (diag == rows[j].end() || !(diag->second > 0))
            throw SolverException("Invalid outgoing rate in first-passage solve.");
        const real_t d = diagonal[k] = diag->second;
        real_t sum = 0;
        for (const auto& entry : rows[j]) {
            const len_t i = entry.first;
            const real_t a = entry.second/d;
            if (!std::isfinite(a) || (i != j && a > 1e-12))
                throw SolverException("Non-monotone first-passage operator.");
            sum += a;
            if (id[i] >= 0) {
                A.SetElement(k, id[i], a);
                if (a < 0)
                    incoming[id[i]].push_back(k);
            } else if (a < 0) {
                ends.push(k);
                rhs[k] -= a*probability[i];
            }
        }
        // Only the last momentum column can lose particles through pmax.
        if (sum < -1e-9 || (sum > 1e-9 && j%np != np-1))
            throw SolverException("First-passage transport violates particle balance.");
        if (j%np == np-1 && sum > 0) {
            rhs[k] += sum;
            ends.push(k);
        }
    }
    CheckReachability(incoming, ends);
    A.Assemble();
    KineticFactor factor;
    // The diagnostic has no dense external row. Use portable PETSc LU
    // unless the simulation explicitly requested PARDISO.
    const auto ls = s->GetInteger("solver/linsolv");
    const bool mkl = ls == OptionConstants::LINEAR_SOLVER_MKL || ls == OptionConstants::LINEAR_SOLVER_MKL_SCHUR;
    factor.Factor(A.mat(), mkl ? OptionConstants::LINEAR_SOLVER_MKL : OptionConstants::LINEAR_SOLVER_LU);
    factor.Solve(rhs, q);
    for (len_t j = 0; j < n; j++) {
        if (id[j] < 0)
            continue;
        const real_t v = probability[j] = q[id[j]];
        if (!std::isfinite(v) || v < -1e-8 || v > 1+1e-8)
            throw SolverException("First-passage result outside the probability interval.");
    }

    // -Q_TT m = q. Row scaling by 1/diagonal must also be applied to q.
    if (!moment.empty()) {
        for (PetscInt k = 0; k < count; k++)
            rhs[k] = q[k]/diagonal[k];
        factor.Solve(rhs, q);
        for (len_t j = 0; j < n; j++) {
            moment[j] = id[j] < 0 ? 0 : q[id[j]];
            if (!std::isfinite(moment[j]) || moment[j] < -1e-10)
                throw SolverException("Invalid first-passage time moment.");
        }
    }
    background.swap(state);
}
