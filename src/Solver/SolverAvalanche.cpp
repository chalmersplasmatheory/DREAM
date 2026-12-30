/**
 * Solve the homogeneous kinetic equations on one prescribed flux surface.
 * The dense knock-on gain is evaluated at every iterate. Its derivative
 * is omitted from the sparse correction, never from the residual.
 */
#include <algorithm>
#include <cmath>
#include <numeric>
#include "DREAM/EquationSystem.hpp"
#include "DREAM/Equations/Kinetic/MollerEnergyKernel.hpp"
#include "DREAM/Equations/RosenbluthPutvinskiBoltzmann.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/MollerKernelHandler.hpp"
#include "DREAM/Settings/Settings.hpp"
#include "DREAM/Solver/SolverAvalanche.hpp"
#include "KineticFactor.hpp"

using namespace DREAM;

namespace {
    // Scale used internally for the birth functional. Physical output is
    // normalized separately to one electron per cubic metre.
    constexpr real_t target = 1e6;

    real_t Dot(const std::vector<real_t>& a, const std::vector<real_t>& b) {
        return std::inner_product(a.begin(), a.end(), b.begin(), real_t(0));
    }
}

void SolverAvalanche::ValidateSettings(EquationSystem *eq, Settings *s) {
    const auto mode = s->GetInteger("solver/avalanche/mode");
    const auto closure = s->GetInteger("solver/avalanche/reservoir");
    if (mode != OptionConstants::AVALANCHE_FIXED_FIELD && mode != OptionConstants::AVALANCHE_MARGINAL)
        throw SettingsException("Specify FIXED_FIELD or MARGINAL for the avalanche solver.");
    if (closure != OptionConstants::AVALANCHE_LOSS && closure != OptionConstants::AVALANCHE_EXTERNAL_RP)
        throw SettingsException("Specify the avalanche reservoir explicitly (LOSS or EXTERNAL_RP).");
    if (mode == OptionConstants::AVALANCHE_MARGINAL && closure != OptionConstants::AVALANCHE_LOSS)
        throw SettingsException("Marginality requires LOSS. An accumulating reservoir cannot describe decay.");

    const auto ls = s->GetInteger("solver/linsolv");
    if (ls != OptionConstants::LINEAR_SOLVER_LU && ls != OptionConstants::LINEAR_SOLVER_MKL &&
        ls != OptionConstants::LINEAR_SOLVER_MKL_SCHUR)
        throw SettingsException("Avalanche modes require LU, MKL or MKL_SCHUR.");
#ifndef PETSC_HAVE_MKL_PARDISO
    if (ls != OptionConstants::LINEAR_SOLVER_LU)
        throw SettingsException("MKL PARDISO is unavailable. Use LU.");
#endif
    const real_t tol = s->GetReal("solver/tolerance/reltol");
    if (!(tol > 0 && tol < 1) || s->GetInteger("solver/maxiter") < 2)
        throw SettingsException("Invalid avalanche tolerance or iteration limit.");

    if (!eq->GetHotTailGrid() || eq->GetHotTailGrid()->GetNr() != 1 || eq->GetRunawayGrid() ||
        eq->GetHotTailGridType() != OptionConstants::MOMENTUMGRID_TYPE_PXI ||
        eq->GetHotTailGrid()->GetMomentumGrid(0)->GetNp2() < 2 ||
        s->GetInteger("eqsys/f_hot/mode") != OptionConstants::UQTY_DISTRIBUTION_MODE_NUMERICAL ||
        s->GetInteger("collisions/collfreq_mode") != OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_SUPERTHERMAL)
        throw SettingsException("Avalanche modes require one superthermal p-xi hot grid on one surface.");
    if (s->GetInteger("eqsys/E_field/type") != OptionConstants::UQTY_E_FIELD_EQN_PRESCRIBED ||
        s->GetInteger("eqsys/T_cold/type") != OptionConstants::UQTY_T_COLD_EQN_PRESCRIBED)
        throw SettingsException("Prescribe the background temperature and the field (initial guess at marginality).");
    len_t ni;
    const auto *types = s->GetIntegerArray("eqsys/n_i/types", 1, &ni);
    for (len_t i = 0; i < ni; i++)
        if (types[i] != OptionConstants::ION_DATA_PRESCRIBED)
            throw SettingsException("Prescribe all ion charge states for an avalanche mode.");

    const auto model = s->GetInteger("eqsys/n_re/boltzmann/model");
    if (s->GetInteger("eqsys/n_re/avalanche") != OptionConstants::EQTERM_AVALANCHE_MODE_BOLTZMANN ||
        (model != OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER && model != OptionConstants::BOLTZMANN_MODEL_CHIU_HARVEY))
        throw SettingsException("Choose the Full or Chiu-Harvey Boltzmann model.");
    if (s->GetBool("eqsys/n_re/negative_re") ||
        s->GetInteger("eqsys/f_hot/timevaryingbmode") != OptionConstants::EQTERM_TIMEVARYINGB_MODE_NEGLECT ||
        s->GetInteger("eqsys/n_re/dreicer") != OptionConstants::EQTERM_DREICER_MODE_NONE ||
        s->GetInteger("eqsys/n_re/compton/mode") != OptionConstants::EQTERM_COMPTON_MODE_NEGLECT ||
        s->GetInteger("eqsys/n_re/tritium") != OptionConstants::EQTERM_TRITIUM_MODE_NEGLECT ||
        s->GetInteger("eqsys/n_re/hottail") != OptionConstants::EQTERM_HOTTAIL_MODE_DISABLED ||
        s->GetInteger("eqsys/n_re/lcfs_loss") != OptionConstants::EQTERM_LCFS_LOSS_MODE_DISABLED ||
        s->GetInteger("eqsys/f_hot/transport/type") != OptionConstants::EQTERM_TRANSPORT_NONE ||
        s->GetInteger("eqsys/n_re/transport/type") != OptionConstants::EQTERM_TRANSPORT_NONE)
        throw SettingsException("Disable negative runaways, time-dependent B, primary sources and radial transport for avalanche modes.");

    for (const auto& q : s->GetStringList("other/include"))
        if (q != "hottail/C_boltz" && q != "hottail/C_boltz_external" &&
            q != "hottail/runawayProbability" && q != "hottail/runawayTimeMoment" &&
            q != "hottail/avalancheValue")
            throw SettingsException("Other quantity '%s' unavailable for a stationary snapshot.", q.c_str());
}

SolverAvalanche::SolverAvalanche(EquationSystem *eq, Settings *s)
    : Solver(eq->GetUnknownHandler(), eq->GetEquations(), eq, s->GetBool("solver/verbose"),
        static_cast<OptionConstants::linear_solver>(s->GetInteger("solver/linsolv"))),
      marginal(s->GetInteger("solver/avalanche/mode") == OptionConstants::AVALANCHE_MARGINAL),
      external(s->GetInteger("solver/avalanche/reservoir") == OptionConstants::AVALANCHE_EXTERNAL_RP),
      maxiter(s->GetInteger("solver/maxiter")), tolerance(s->GetReal("solver/tolerance/reltol")) {
    idF = unknowns->GetUnknownID(OptionConstants::UQTY_F_HOT);
    idE = unknowns->GetUnknownID(OptionConstants::UQTY_E_FIELD);
    idR = unknowns->GetUnknownID(OptionConstants::UQTY_N_RE);
    n = unknowns->GetUnknown(idF)->NumberOfElements();
}

std::vector<len_t> SolverAvalanche::ActiveUnknowns() const {
    std::vector<len_t> ids = {idF};
    if (external)
        ids.push_back(idR);
    return ids;
}

void SolverAvalanche::initialize_internal(len_t, std::vector<len_t>&) {
    ConstructJacobian(&jacobian);
    BuildWeights();
}

/**
 * Use the total birth functional to fix the arbitrary scale during the
 * iteration. The last slot can seed a cold predictor even with LOSS.
 * Mirror equations are constraints with no mass or independent inventory.
 */
void SolverAvalanche::BuildWeights() {
    const auto *kh = eqsys->GetMollerKernelHandler();
    if (!kh || !kh->HasHotHot() || !kh->GetRP())
        throw SolverException("Missing Boltzmann kernels.");
    const real_t sigma = kh->GetRP()->GetProduction(RosenbluthPutvinskiBoltzmann::ALL);
    if (!(sigma > 0) || !std::isfinite(sigma))
        throw SolverException("Invalid external cross section.");
    auto *grid = eqsys->GetHotTailGrid();
    const auto *mg = grid->GetMomentumGrid(0);
    weight.assign(n+1, 1);
    normalization.assign(n+1, 1);
    mass.assign(n+1, 1);
    for (len_t j = 0; j < mg->GetNp2(); j++) {
        const bool mirrorCell = grid->IsNegativePitchTrappedIgnorableCell(0, j);
        for (len_t i = 0; i < mg->GetNp1(); i++) {
            const len_t k = j*mg->GetNp1()+i;
            weight[k] = grid->GetVp(0,i,j)*mg->GetDp1(i)*mg->GetDp2(j)/grid->GetVpVol(0);
            normalization[k] = weight[k]*kh->EnergyHotHot()->TotalCS(i)/sigma;
            mass[k] = mirrorCell ? 0 : 1;
        }
    }
}

real_t SolverAvalanche::Normalize(Vector& x) const {
    const real_t scale = Dot(normalization, x)/target;
    if (!(scale > 0) || !std::isfinite(scale))
        throw SolverException("Non-positive or non-finite avalanche birth functional.");
    for (auto& v : x)
        v /= scale;
    return scale;
}

void SolverAvalanche::Evaluate(const Vector& x, Vector& result) {
    unknowns->Store(nontrivial_unknowns, x.data());
    if (!external)
        unknowns->Store(idR, &x[n]);
    for (len_t id : nontrivial_unknowns)
        unknown_equations->at(id)->RebuildEquations(t0, 0, unknowns);
    BuildVector(t0, 0, result.data(), &jacobian);
    if (!external)
        result[n] = 0;
}

// Differentiate at fixed shape, leaving the collision background frozen.
// Restore both the accepted field and the limiter coefficients afterwards.
void SolverAvalanche::FieldColumn(const Vector& x, Vector& column) {
    const real_t d = 1e-5*std::max(field, real_t(1e-6));
    Vector tmp(n+1);
    real_t at = field+d;
    unknowns->Store(idE, &at);
    Evaluate(x, column);
    at = field-d;
    unknowns->Store(idE, &at);
    Evaluate(x, tmp);
    for (len_t i = 0; i <= n; i++)
        column[i] = (column[i]-tmp[i])/(2*d);
    unknowns->Store(idE, &field);
    Evaluate(x, tmp);
}

/**
 * A cold start uses the unit external response for the first correction.
 * Remove that auxiliary source immediately for an absorbing upper boundary.
 * Subsequent corrections solve for the shape and one scalar simultaneously.
 */
void SolverAvalanche::Solve(real_t t, real_t) {
    if (converged)
        throw SolverException("An avalanche mode was already accepted.");
    t0 = t;
    // In the trace limit a change of seed amplitude must not change
    // n_cold or the background collision frequencies.
    if (eqsys->GetSettings()->GetInteger("eqsys/n_cold/type") == OptionConstants::UQTY_N_COLD_EQN_SELFCONSISTENT) {
        ionHandler->Rebuild();
        unknowns->Store(unknowns->GetUnknownID(OptionConstants::UQTY_N_COLD),
            ionHandler->GetFreeElectronDensityFromQuasiNeutrality());
    }
    RebuildTerms(t0, 0);
    field = unknowns->GetUnknownData(idE)[0];
    if (!(field > 0) || !std::isfinite(field))
        throw SolverException("Expected a finite positive field or marginal field guess.");

    Vector x(n+1);
    std::vector<len_t> initial = {idF, idR};
    unknowns->GetLongVector(initial, x.data());
    if (!external)
        x[n] = 0;
    if (x[n] < 0)
        throw SolverException("Negative external seed density.");
    if (Dot(normalization, x) == 0) {
        std::fill(x.begin(), x.end(), 0);
        x[n] = 1;
    }
    Normalize(x);
    if (!external)
        normalization[n] = mass[n] = 0;

    // A non-zero frequency scale is needed even at Gamma = 0. The fluid
    // estimate can be negative on either side of the kinetic threshold.
    const real_t estimate = REFluid->GetAvalancheGrowthRate(0);
    const real_t scale = marginal ? 1 : std::max(real_t(1), estimate);
    gamma = marginal ? 0 : scale;
    Iterate(x, scale);
    const auto requested = eqsys->GetSettings()->GetStringList("other/include");
    if (std::find(requested.begin(), requested.end(), "hottail/avalancheValue") != requested.end())
        SolveAdjoint(x);
    Accept(x);
}

void SolverAvalanche::AssembleShifted(real_t shift) {
    BuildJacobian(t0, 0, &jacobian);
    // Use the physical matrix size. The temporary seed slot has no
    // equation with the LOSS boundary.
    Vector diagonal(matrix_size);
    for (len_t i = 0; i < matrix_size; i++)
        diagonal[i] = shift*mass[i];
    Vec d;
    KineticFactor::Check(VecCreateSeqWithArray(PETSC_COMM_SELF, 1, matrix_size, diagonal.data(), &d));
    const auto err = MatDiagonalSet(jacobian.mat(), d, ADD_VALUES);
    VecDestroy(&d);
    KineticFactor::Check(err);
}

/**
 * For an approximate Jacobian B, take u=B^-1 R, w=B^-1 dR/ds,
 * ds=-(b.u)/(b.w), dx=-u-w ds, where b fixes the birth functional.
 * B includes a decreasing pseudo-time shift on differential rows only.
 * Always test the original, unshifted nonlinear residual.
 */
void SolverAvalanche::Iterate(Vector& x, real_t scale) {
    Vector R(n+1), column(n+1), u(n+1), w(n+1), previous(n+1);
    auto *op = unknown_equations->at(idF)->GetOperatorUnsafe(idF);
    // FieldColumn probes E +/- dE at fixed shape. Each trial needs its own
    // unrelaxed stencil. Relax the bordered correction below instead.
    op->GetAdvectionDiffusion()->DisableFluxLimiterDamping();
    auto *p = op->GetInterpolationCoeff1(), *xi = op->GetInterpolationCoeff2();
    const auto pMethod = p->GetInterpolationMethod(), xiMethod = xi->GetInterpolationMethod();
    using Interp = FVM::AdvectionInterpolationCoefficient;
    const auto piecewiseLinear = [](Interp::adv_interpolation method) {
        return method == Interp::AD_INTERP_SMART || method == Interp::AD_INTERP_MUSCL;
    };
    // Relax the bordered correction when the limiter changes branches.
    // Leave the upwind predictor and the physical residual unchanged.
    const real_t relaxation = (piecewiseLinear(pMethod) || piecewiseLinear(xiMethod)) ? 0.5 : 1;
    // Marginality requires LOSS. Solve() has already removed the auxiliary
    // slot from the birth functional. Only a supplied shape has a positive
    // resolved contribution. Keep its limiter and update E immediately.
    const bool warmMarginal = marginal && Dot(normalization, x) > 0;
    const bool slow = !external && !marginal && scale == 1;
    real_t shift = scale*(slow ? 16 : 4);
    scalarChange = shapeChange = 1;

    for (iterations = 0; iterations <= maxiter; iterations++) {
        const bool predictor = iterations == 0 && !warmMarginal;
        if (predictor) {
            // A flux limiter cannot infer a slope from an empty distribution.
            p->SetInterpolationMethod(FVM::AdvectionInterpolationCoefficient::AD_INTERP_UPWIND);
            xi->SetInterpolationMethod(FVM::AdvectionInterpolationCoefficient::AD_INTERP_UPWIND);
        }

        Evaluate(x, R);
        real_t peak = 0, negative = 0;
        residual = mirror = 0;
        for (len_t i = 0; i <= n; i++) {
            column[i] = mass[i]*x[i];
            R[i] += gamma*column[i];
            if (!std::isfinite(R[i]) || !std::isfinite(x[i]))
                throw SolverException("Non-finite avalanche state or residual.");
            if (mass[i])
                residual += weight[i]*std::abs(R[i]);
            else if (i < n)
                mirror = std::max(mirror, std::abs(R[i]));
            if (i < n)
                peak = std::max(peak, std::abs(x[i]));
            negative += weight[i]*std::max(-x[i], real_t(0));
        }

        const real_t unit = external ? gamma : std::max(scale, std::abs(gamma));
        const real_t inventory = Dot(weight, x);
        if (!(inventory > 0) || !std::isfinite(inventory))
            throw SolverException("Non-positive or non-finite avalanche inventory.");
        residual /= unit*target;
        mirror /= std::max(peak, real_t(1e-100));
        negativeFraction = negative/inventory;
        balance = external ? std::abs(R[n])/(unit*target) : 0;
        if (verbose)
            IO::PrintInfo("Avalanche %d: Gamma=%g, E=%g, residual=%g, shape change=%g",
                (int)iterations, gamma, field, residual, shapeChange);

        const real_t error = std::max({residual, mirror, scalarChange, shapeChange,
            std::abs(Dot(normalization, x)/target-1)});
        if (iterations > 0 && error < tolerance) {
            if (x[n] < 0 || negativeFraction > 1e-3)
                throw SolverException("Unphysical avalanche branch (negative fraction %.4g, reservoir %.4g).",
                    negativeFraction, x[n]/inventory);
            return;
        }
        if (iterations == maxiter)
            break;

        if (marginal && !predictor)
            FieldColumn(x, column);

        AssembleShifted(gamma+shift);
        if (predictor) {
            p->SetInterpolationMethod(pMethod);
            xi->SetInterpolationMethod(xiMethod);
        }

        KineticFactor factor;
        factor.Factor(jacobian.mat(), linearSolver, external ? static_cast<PetscInt>(n) : -1);
        factor.Solve(R, u);
        const real_t old = marginal ? field : gamma;
        previous = x;

        if (predictor) {
            for (len_t i = 0; i < matrix_size; i++)
                x[i] -= u[i];
            if (!external)
                x[n] = 0;
        } else {
            factor.Solve(column, w);
            const real_t response = Dot(normalization, w);
            const real_t borderScale = marginal ? field : std::max(std::abs(gamma+shift), real_t(1e-30));
            if (!std::isfinite(response) || std::abs(response) < 1e-14*target/borderScale)
                throw SolverException("Singular avalanche normalization border.");

            const real_t delta = -Dot(normalization, u)/response;
            real_t a = relaxation;
            // With LOSS an unconstrained first Newton step can cross
            // several decay branches before the shape has equilibrated.
            if (!external && !marginal && std::abs(delta) > scale)
                a = std::min(a, scale/std::abs(delta));
            if (external && delta < -0.75*gamma)
                a = std::min(a, -0.75*gamma/delta);
            if (marginal && std::abs(delta) > 0.2*field)
                a = std::min(a, 0.2*field/std::abs(delta));
            if (external && x[n] > 0 && u[n]+delta*w[n] > 0)
                a = std::min(a, 0.9*x[n]/(u[n]+delta*w[n]));

            // If the reservoir constraint almost stalls an increasing
            // growth rate, take the normalized transport response instead.
            if (external && a < 0.25 && delta > 0 && Dot(normalization,u) < target && x[n] > u[n]) {
                for (len_t i = 0; i <= n; i++)
                    x[i] -= u[i];
                gamma += std::min(delta, gamma);
            } else {
                for (len_t i = 0; i < matrix_size; i++)
                    x[i] -= a*(u[i]+delta*w[i]);
                if (marginal) {
                    field += a*delta;
                    unknowns->Store(idE, &field);
                } else
                    gamma += a*delta;
            }
        }

        Normalize(x);
        if ((external && !(gamma > 0)) || !std::isfinite(gamma) || !std::isfinite(field))
            throw SolverException("Lost the physical avalanche branch.");
        scalarChange = marginal ? std::abs(field/old-1) :
            std::abs(gamma-old)/std::max(scale,std::abs(old));
        shapeChange = 0;
        for (len_t i = 0; i <= n; i++)
            shapeChange += weight[i]*std::abs(x[i]-previous[i]);
        shapeChange /= inventory;
        shift *= slow ? 0.6 : 0.25;
    }
    throw SolverException("Avalanche iteration limit reached (residual %.4g, mirror %.4g, shape %.4g, reservoir %.4g).",
        residual, mirror, shapeChange, x[n]/target);
}

void SolverAvalanche::Accept(Vector& x) {
    const real_t inventory = Dot(weight, x);
    for (auto& v : x)
        v /= inventory;
    // Refresh the source terms at output normalization, including RP.
    Vector tmp(n+1);
    Evaluate(x, tmp);
    converged = true;
    IO::PrintInfo("Avalanche mode converged in %d iterations: Gamma=%.12g s^-1, E=%.12g V/m.",
        (int)iterations, gamma, field);
}

void SolverAvalanche::PrintTimings() {
    solver_timeKeeper->PrintTimings();
}

void SolverAvalanche::SaveTimings(SFile *sf, const std::string& path) {
    solver_timeKeeper->SaveTimings(sf, path);
}

void SolverAvalanche::WriteDataSFile(SFile *sf, const std::string& name) {
    sf->CreateStruct(name);
    const int32_t type = OptionConstants::SOLVER_TYPE_AVALANCHE;
    sf->WriteList(name+"/type", &type, 1);
    const std::string path = name + "/avalanche";
    sf->CreateStruct(path);
    sf->WriteScalar(path+"/converged", converged ? 1 : 0);
    sf->WriteScalar(path+"/isNormalized", 1);
    sf->WriteScalar(path+"/iterations", iterations);
    sf->WriteScalar(path+"/residual", residual);
    sf->WriteScalar(path+"/mirrorResidual", mirror);
    sf->WriteScalar(path+"/negativeFraction", negativeFraction);
    sf->WriteScalar(path+"/reservoirResidual", balance);
    sf->WriteScalar(path+"/shapeChange", shapeChange);
    sf->WriteScalar(path+"/scalarChange", scalarChange);
    if (!converged)
        return;

    sf->WriteScalar(path+"/normalizationDensity", 1.0);
    sf->WriteScalar(path+"/growthRate", gamma);
    if (marginal)
        sf->WriteScalar(path+"/criticalField", field);
    if (!value.empty()) {
        sf->WriteScalar(path+"/growthRateDerivative", slope);
        sf->WriteScalar(path+"/leftResidual", leftResidual);
    }
}
