/**
 * Exchange particles at the outer momentum face with two directional
 * density reservoirs. Both equations use the same limited face flux.
 */
#include <algorithm>
#include <array>
#include <cmath>
#include <gsl/gsl_sf_lambert.h>
#include "FVM/Grid/FluxSurfaceAverager.hpp"
#include "DREAM/Equations/Kinetic/ExternalKineticBoundary.hpp"

using namespace DREAM;

/**
 * Solve q exp(q) = exp(logArgument) for q >= 0. For a narrow tail,
 * solve q + log(q) = logArgument directly to avoid overflow.
 */
static real_t LambertWFromLog(real_t logArgument) {
    if (logArgument < 50)
        return gsl_sf_lambert_W0(std::exp(logArgument));

    // The large-argument asymptotic expansion initializes Newton's method.
    real_t q = logArgument - std::log(logArgument);
    for (len_t i = 0; i < 4; ++i)
        q -= (q + std::log(q) - logArgument)/(1 + 1/q);
    return q;
}

ExternalKineticBoundary::ExternalKineticBoundary(
    FVM::Grid *g, FVM::Grid *distributionGrid, const FVM::Operator *op,
    len_t idF, std::array<len_t, 2> idExternal,
    FVM::UnknownQuantityHandler *unknowns, Model model, Side side
) : PXiAdvectionDiffusionBoundaryCondition(g, op), distributionGrid(distributionGrid),
    idF(idF), idExternal(idExternal), unknowns(unknowns), model(model), side(side) {
    if (model != FLUX_EXTRAPOLATION && model != EXPONENTIAL_CELL_CENTER)
        throw FVM::OperatorException("Invalid external kinetic boundary model.");
    SetName("ExternalKineticBoundary");
    GridRebuilt();
}

bool ExternalKineticBoundary::GridRebuilt() {
    pitchOffset.resize(distributionGrid->GetNr());
    for (len_t ir = 0, offset = 0; ir < distributionGrid->GetNr(); ++ir) {
        const auto *mg = distributionGrid->GetMomentumGrid(ir);
        const len_t np = mg->GetNp1();
        if (np < 2)
            throw FVM::OperatorException("The external kinetic boundary requires at least two momentum cells.");
        if (model == EXPONENTIAL_CELL_CENTER
            && !(mg->GetP1(np-1) > 0 && mg->GetP1_f(np) > mg->GetP1(np-1)))
            throw FVM::OperatorException("The exponential external boundary requires 0 < p_center < p_max.");
        pitchOffset[ir] = offset;
        offset += distributionGrid->GetNp2(ir);
    }
    // Split each face by its pitch orbit measure. Share the trapped
    // contribution evenly between both poles.
    BuildPoleFractions();
    return PXiAdvectionDiffusionBoundaryCondition::GridRebuilt();
}

/** Integrate each pitch cell's share of the positive-direction inventory. */
void ExternalKineticBoundary::BuildPoleFractions() {
    auto *grid = distributionGrid;
    auto *rg = grid->GetRadialGrid();
    positiveFraction.clear();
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
                    throw FVM::OperatorException("External boundary pitch cell has invalid orbit measure for the pole split.");
                fraction = (coPassing + 0.5 * trapped) / total;
            }
            positiveFraction.push_back(fraction);
        }
    }
}

/** Capture the accepted boundary cells for the full attempted time step. */
bool ExternalKineticBoundary::Rebuild(real_t t, FVM::UnknownQuantityHandler *u) {
    unknowns = u;
    // BoundaryCondition::Rebuild has no dt argument. The previous accepted
    // time gives the actual step also after a rejected/adaptive step.
    dt = std::max(real_t(0), t - u->GetUnknownDataPreviousTime(idF));
    // SaveStep advances DREAM's accepted buffers before other quantities are
    // written. Keep this step's incoming trace for those flux diagnostics too.
    const auto *accepted = u->GetUnknownDataPrevious(idF);
    acceptedBoundaryValues.resize(distributionGrid->GetNr());
    for (len_t ir=0, offset=0; ir<distributionGrid->GetNr(); ++ir) {
        const len_t np = distributionGrid->GetNp1(ir), nxi = distributionGrid->GetNp2(ir);
        auto &values = acceptedBoundaryValues[ir];
        values.resize(2*nxi);
        for (len_t j=0; j<nxi; ++j) {
            const len_t cell = offset+j*np+np-1;
            values[2*j] = accepted[cell-1];
            values[2*j+1] = accepted[cell];
        }
        offset += np*nxi;
    }
    return false;
}

len_t ExternalKineticBoundary::GetNumberOfNonZerosPerRow() const {
    len_t maximum = 0;
    for (len_t ir = 0; ir < distributionGrid->GetNr(); ++ir)
        maximum = std::max(maximum, 2*distributionGrid->GetNp2(ir));
    return side == KINETIC ? std::min(len_t(6), maximum) : maximum;
}

len_t ExternalKineticBoundary::GetNumberOfNonZerosPerRow_jac() const {
    const auto *ad = oprtr->GetAdvectionDiffusion();
    return GetNumberOfNonZerosPerRow() + idExternal.size()
        + ad->GetNumberOfNonZerosPerRow_jac() - ad->GetNumberOfNonZerosPerRow();
}

/**
 * Reconstruct the diffusion trace at the face. Clip the slope so the
 * trace stays non-increasing and nonnegative, and return derivatives of
 * the selected limiter branch.
 */
ExternalKineticBoundary::Trace ExternalKineticBoundary::Reconstruct(
    real_t previous, real_t last, real_t distance, real_t halfWidth
) const {
    const real_t value = std::max(real_t(0), last);
    const real_t dLast = last > 0 ? 1 : 0;
    Trace trace{value, 0, {0, dLast}, {0, 0}};
    const real_t slope = (value - std::max(real_t(0), previous)) / distance;
    if (slope >= 0)
        return trace;
    if (slope <= -value/halfWidth) {
        trace.value = 0;
        trace.slope = -value/halfWidth;
        trace.dValue = {0, 0};
        trace.dSlope = {0, -dLast/halfWidth};
    } else {
        trace.slope = slope;
        trace.dSlope = {previous > 0 ? -1/distance : 0, dLast/distance};
        trace.value += halfWidth*slope;
        trace.dValue = {halfWidth*trace.dSlope[0], dLast + halfWidth*trace.dSlope[1]};
    }
    return trace;
}

/** Build physical face fluxes A*f - Dpp*df/dp - Dpx*df/dxi. */
std::vector<ExternalKineticBoundary::Face> ExternalKineticBoundary::EvaluateRawFaces(
    len_t ir, len_t offset, const real_t *f, bool accepted
) const {
    const auto *mg = distributionGrid->GetMomentumGrid(ir);
    const len_t np = mg->GetNp1(), nxi = mg->GetNp2();
    const real_t distance = mg->GetP1(np-1) - mg->GetP1(np-2);
    const real_t halfWidth = mg->GetP1_f(np) - mg->GetP1(np-1);
    const auto *A = oprtr->GetAdvectionCoeff1(ir);
    const auto *D = oprtr->GetDiffusionCoeff11(ir);
    const auto *Dx = oprtr->GetDiffusionCoeff12(ir);
    std::vector<Trace> traces(nxi);
    for (len_t j = 0; j < nxi; ++j) {
        const len_t cell = offset + j*np + np-1;
        const real_t previous = accepted ? acceptedBoundaryValues.at(ir)[2*j] : f[cell-1];
        const real_t last = accepted ? acceptedBoundaryValues.at(ir)[2*j+1] : f[cell];
        traces[j] = Reconstruct(previous, last, distance, halfWidth);
    }

    std::vector<Face> faces(nxi);
    for (len_t j = 0; j < nxi; ++j) {
        // The trapped-particle mirror accounts for these rows.
        if (distributionGrid->IsNegativePitchTrappedIgnorableCell(ir, j))
            continue;
        const len_t cell = j*np + np-1, face = j*(np+1) + np;
        const real_t volume = distributionGrid->GetVp(ir)[cell];
        if (volume <= 0)
            continue;
        auto &result = faces[j];
        const auto &trace = traces[j];
        const real_t a = A ? A[face] : 0;
        const real_t d = D ? D[face] : 0;
        const real_t dx = Dx ? Dx[face] : 0;
        const real_t faceVolume = distributionGrid->GetVp_f1(ir)[face];
        result.weight = faceVolume * mg->GetDp2(j) / distributionGrid->GetVpVol(ir);
        result.kineticScale = faceVolume / (volume*mg->GetDp1(np-1));
        const real_t positive = positiveFraction[pitchOffset[ir] + j];
        result.fraction = {positive, 1-positive};
        // Use the adjacent cell for advection and the reconstruction for diffusion.
        result.trace.value = std::max(real_t(0), accepted
            ? acceptedBoundaryValues.at(ir)[2*j+1] : f[offset+cell]);
        result.trace.pSlope = trace.slope;
        if (!accepted) {
            const real_t dAdvectionValue = result.trace.value > 0 ? a : 0;
            result.derivative.emplace_back(2*j, -d*trace.dSlope[0]);
            result.derivative.emplace_back(2*j+1, dAdvectionValue - d*trace.dSlope[1]);
        }
        if (j > 0 && j+1 < nxi) {
            const real_t width = mg->GetP2(j+1) - mg->GetP2(j-1);
            result.trace.xiSlope = (traces[j+1].value - traces[j-1].value) / width;
            if (!accepted) {
                for (len_t k = 0; k < 2; ++k) {
                    result.derivative.emplace_back(2*(j+1)+k, -dx*traces[j+1].dValue[k]/width);
                    result.derivative.emplace_back(2*(j-1)+k, +dx*traces[j-1].dValue[k]/width);
                }
            }
        }
        result.flux = result.trace.Flux(a, d, dx);
    }
    return faces;
}

/**
 * Evaluate the outgoing flux from the current iterate and the inward
 * flux from the selected closure, before applying the inventory limiter.
 */
std::vector<ExternalKineticBoundary::Face> ExternalKineticBoundary::EvaluateFaces(
    len_t ir, len_t offset, const real_t *f
) const {
    auto faces = EvaluateRawFaces(ir, offset, f);
    if (model == EXPONENTIAL_CELL_CENTER) {
        EvaluateExponentialInflow(ir, faces);
        return faces;
    }

    const auto accepted = EvaluateRawFaces(ir, offset, f, true);
    for (len_t j = 0; j < faces.size(); ++j)
        if (accepted[j].flux < 0)
            faces[j].inflow.fill({accepted[j].trace, accepted[j].flux, 0});
    return faces;
}

/**
 * Match each directional tail to the accepted last momentum cell.
 * Integrate from pMax to obtain n = Bc p0 exp(-h/p0), where Bc is the
 * directional density spectrum at the cell center and h = pMax - pCenter.
 */
void ExternalKineticBoundary::EvaluateExponentialInflow(len_t ir, std::vector<Face>& faces) const {
    const auto *mg = distributionGrid->GetMomentumGrid(ir);
    const len_t np = mg->GetNp1();
    const real_t pMax = mg->GetP1_f(np);
    const real_t pCenter = mg->GetP1(np-1);
    const real_t h = pMax - pCenter;
    const real_t logCenterMetric = 2*std::log(pCenter/pMax);
    const real_t logExteriorMetric = -2*std::log1p(h/pMax);
    const auto &accepted = acceptedBoundaryValues[ir];
    std::vector<real_t> centerValues(faces.size());
    for (len_t j = 0; j < faces.size(); ++j)
        centerValues[j] = std::max(real_t(0), accepted[2*j+1]);

    struct Tail {
        real_t anchor=0, spectrum=0, relativeSlope=0, dSpectrum=0, dSlope=0;
    };
    std::array<Tail, 2> tails{};
    for (len_t pole = 0; pole < idExternal.size(); ++pole) {
        const real_t density = unknowns->GetUnknownData(idExternal[pole])[ir];
        if (density <= 0)
            continue;

        auto &tail = tails[pole];
        for (len_t j = 0; j < faces.size(); ++j)
            tail.anchor += faces[j].weight*faces[j].fraction[pole]*centerValues[j];
        if (tail.anchor == 0)
            continue;

        // The weights contain the face metric. Convert the spectrum to pCenter.
        const real_t logBc = std::log(tail.anchor) + logCenterMetric;
        // With q = h/p0, the inventory equation is q exp(q) = h*Bc/n.
        const real_t q = LambertWFromLog(std::log(h) + logBc - std::log(density));
        tail.spectrum = std::exp(logBc - q);
        // Use the exterior value at pMax+h for the one-sided diffusion slope.
        const real_t decrement = std::expm1(logExteriorMetric - q);
        tail.relativeSlope = decrement/h;
        // At fixed anchor, the face spectrum is n*q/h and dq/dn = -q/(n*(1+q)).
        tail.dSpectrum = (q/(1+q))*(q/h);
        tail.dSlope = tail.dSpectrum*(1+2*decrement)/h;
    }

    const auto *advection = oprtr->GetAdvectionCoeff1(ir);
    const auto *diffusion = oprtr->GetDiffusionCoeff11(ir);
    const auto *crossDiffusion = oprtr->GetDiffusionCoeff12(ir);
    for (len_t j = 0; j < faces.size(); ++j) {
        auto &face = faces[j];
        const real_t centerValue = centerValues[j];
        if (face.weight == 0 || centerValue == 0)
            continue;

        real_t pitchSlope = 0;
        if (j > 0 && j+1 < faces.size()) {
            // Minmod bounds the pitch slope where the accepted trace is depleted.
            const real_t left = (centerValue-centerValues[j-1])/(mg->GetP2(j)-mg->GetP2(j-1));
            const real_t right = (centerValues[j+1]-centerValue)/(mg->GetP2(j+1)-mg->GetP2(j));
            if (left > 0 && right > 0)
                pitchSlope = std::min(left, right);
            else if (left < 0 && right < 0)
                pitchSlope = std::max(left, right);
        }

        const len_t index = j*(np+1)+np;
        const real_t a = advection ? advection[index] : 0;
        const real_t dpp = diffusion ? diffusion[index] : 0;
        const real_t dpx = crossDiffusion ? crossDiffusion[index] : 0;
        for (len_t pole = 0; pole < tails.size(); ++pole) {
            const auto &tail = tails[pole];
            if (face.fraction[pole] == 0 || tail.spectrum == 0)
                continue;

            const real_t shape = centerValue/tail.anchor;
            const real_t shapeSlope = pitchSlope/tail.anchor;
            const real_t value = shape*tail.spectrum;
            const FluxTrace trace{value, value*tail.relativeSlope, shapeSlope*tail.spectrum};
            const real_t flux = trace.Flux(a, dpp, dpx);
            if (flux < 0) {
                const FluxTrace derivative{
                    shape*tail.dSpectrum, shape*tail.dSlope, shapeSlope*tail.dSpectrum
                };
                face.inflow[pole] = {trace, flux, derivative.Flux(a, dpp, dpx)};
            }
        }
    }
}

/** Integrate each pole's inward rate and its derivative with respect to inventory. */
ExternalKineticBoundary::InflowRates ExternalKineticBoundary::RequestedInflow(
    const std::vector<Face>& faces
) {
    InflowRates rates{};
    for (const auto &face : faces)
        for (len_t pole = 0; pole < rates.size(); ++pole) {
            const real_t weight = face.weight*face.fraction[pole];
            rates[pole].value -= weight*face.inflow[pole].flux;
            rates[pole].dDensity -= weight*face.inflow[pole].dDensity;
        }
    return rates;
}

/**
 * Limit the inward rate of each pole independently at each radius.
 * With I the requested rate from that pole and n its current inventory,
 *     lambda = n / (n + dt*I),  I_actual = lambda*I <= n/dt.
 * Return the scale and its partial derivatives at fixed I and fixed n.
 */
ExternalKineticBoundary::Reservoir ExternalKineticBoundary::LimitInflow(
    real_t rawDensity, real_t rate
) const {
    const real_t density = std::max(real_t(0), rawDensity);
    if (dt == 0)
        return {density > 0 ? real_t(1) : real_t(0), 0, 0};
    const real_t requestedDensity = dt*rate;
    const real_t denominator = density + requestedDensity;
    if (denominator == 0)
        return {0, 0, 0};
    const real_t scale = density / denominator;
    // At fixed positive request, use the right derivative at zero inventory.
    const real_t dDensity = rawDensity >= 0 ? (requestedDensity/denominator)/denominator : 0;
    return {scale, dDensity, -scale*(dt/denominator)};
}

ExternalKineticBoundary::Reservoirs ExternalKineticBoundary::LimitInflow(
    len_t ir, const InflowRates& rates
) const {
    Reservoirs reservoirs;
    for (len_t pole = 0; pole < reservoirs.size(); ++pole)
        reservoirs[pole] = LimitInflow(unknowns->GetUnknownData(idExternal[pole])[ir], rates[pole].value);
    return reservoirs;
}

real_t ExternalKineticBoundary::AppliedFlux(const Face& face, const Reservoirs& reservoirs) const {
    const real_t outward = std::max(real_t(0), face.flux);
    real_t flux = 0;
    for (len_t pole = 0; pole < reservoirs.size(); ++pole)
        if (IncludesPole(pole))
            flux += face.fraction[pole]*(outward + reservoirs[pole].scale*face.inflow[pole].flux);
    return flux;
}

len_t ExternalKineticBoundary::Row(len_t ir, len_t offset, len_t j) const {
    const len_t np = distributionGrid->GetNp1(ir);
    return side == KINETIC ? offset+j*np+np-1 : ir;
}

real_t ExternalKineticBoundary::Scale(const Face& face) const {
    return side == KINETIC ? face.kineticScale : -face.weight;
}

/** Add the same transfer to the kinetic and inventory residuals with opposite signs. */
void ExternalKineticBoundary::AddToVectorElements(real_t *vec, const real_t *f) {
    for (len_t ir = 0, offset = 0; ir < grid->GetNr(); ++ir) {
        const auto faces = EvaluateFaces(ir, offset, f);
        const auto reservoirs = LimitInflow(ir, RequestedInflow(faces));
        for (len_t j = 0; j < faces.size(); ++j)
            vec[Row(ir, offset, j)] += Scale(faces[j])*AppliedFlux(faces[j], reservoirs);
        offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
    }
}

/**
 * At fixed coefficients and inventory, only the outgoing part depends on
 * the current distribution. Retain explicit zeros in the boundary pattern.
 */
void ExternalKineticBoundary::AddDistributionJacobian(
    len_t ir, len_t offset, const std::vector<Face>& faces, FVM::Matrix *jac
) const {
    const len_t np = distributionGrid->GetNp1(ir), nxi = faces.size();
    if (side != KINETIC) {
        std::vector<PetscInt> columns(2*nxi);
        std::vector<real_t> values(2*nxi);
        for (len_t j = 0; j < nxi; ++j) {
            columns[2*j] = offset+j*np+np-2;
            columns[2*j+1] = columns[2*j]+1;
        }
        for (const auto &face : faces) {
            const real_t fraction =
                (IncludesPole(POSITIVE) ? face.fraction[POSITIVE] : 0)
                + (IncludesPole(NEGATIVE) ? face.fraction[NEGATIVE] : 0);
            const real_t factor = face.flux > 0 ? -face.weight*fraction : 0;
            for (const auto &[column, derivative] : face.derivative)
                values[column] += factor*derivative;
        }
        jac->SetRow(ir, columns.size(), columns.data(), values.data());
        return;
    }

    for (len_t j = 0; j < nxi; ++j) {
        const auto &face = faces[j];
        const len_t count = face.derivative.size();
        if (count == 0)
            continue;

        const real_t factor = face.flux > 0 ? face.kineticScale : 0;
        std::array<PetscInt, 6> columns;
        std::array<real_t, 6> values;
        for (len_t k = 0; k < count; ++k) {
            const auto &[column, derivative] = face.derivative[k];
            columns[k] = offset+(column/2)*np+np-2+(column%2);
            values[k] = factor*derivative;
        }
        // Keep the local stencil allocated even when the flux is inward.
        jac->SetRow(Row(ir, offset, j), count, columns.data(), values.data());
    }
}

/**
 * Differentiate the limited inward flux with respect to its own reservoir.
 * The inventory sets both the requested exponential flux and the limiter.
 */
void ExternalKineticBoundary::AddInventoryJacobian(
    len_t ir, len_t offset, len_t pole, const std::vector<Face>& faces, FVM::Matrix *jac
) const {
    const auto rate = RequestedInflow(faces)[pole];
    const auto reservoir = LimitInflow(unknowns->GetUnknownData(idExternal[pole])[ir], rate.value);
    PetscInt column = ir;
    if (side != KINETIC) {
        // d(lambda I)/dI = lambda^2 at fixed inventory.
        const real_t value = rate.value*reservoir.dDensity
            + reservoir.scale*reservoir.scale*rate.dDensity;
        jac->SetRow(ir, 1, &column, &value);
        return;
    }

    const real_t dScale = reservoir.dDensity + reservoir.dRate*rate.dDensity;
    for (len_t j = 0; j < faces.size(); ++j) {
        const auto &face = faces[j];
        if (face.derivative.empty())
            continue;
        const auto &inflow = face.inflow[pole];
        const real_t value = face.kineticScale*face.fraction[pole]
            * (reservoir.scale*inflow.dDensity + inflow.flux*dScale);
        jac->SetRow(Row(ir, offset, j), 1, &column, &value);
    }
}

/** Assemble derivatives with respect to the distribution, inventory and coefficients. */
bool ExternalKineticBoundary::AddToJacobianBlock(
    len_t qtyId, len_t derivId, FVM::Matrix *jac, const real_t *f
) {
    const auto external = std::find(idExternal.begin(), idExternal.end(), derivId);
    if (derivId == idF || external != idExternal.end()) {
        const len_t pole = std::distance(idExternal.begin(), external);
        if (derivId != idF && !IncludesPole(pole))
            return false;
        for (len_t ir = 0, offset = 0; ir < grid->GetNr(); ++ir) {
            const auto faces = EvaluateFaces(ir, offset, f);
            if (derivId == idF)
                AddDistributionJacobian(ir, offset, faces, jac);
            else
                AddInventoryJacobian(ir, offset, pole, faces, jac);
            offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
        }
        return true;
    }
    // The base helper inserts only nonzero coefficient derivatives. Reserve
    // their boundary entries as well, since fluxes can change sign during a run.
    const auto *ad = oprtr->GetAdvectionDiffusion();
    len_t multiples = 0, count;
    for (auto *term : ad->GetAdvectionTerms())
        if (term->HasJacobianContribution(derivId, &count))
            multiples = std::max(multiples, count);
    for (auto *term : ad->GetDiffusionTerms())
        if (term->HasJacobianContribution(derivId, &count))
            multiples = std::max(multiples, count);
    const len_t nr = distributionGrid->GetNr();
    const real_t zero = 0;
    for (len_t ir = 0, offset = 0; ir < nr; ++ir) {
        for (len_t multiple = 0; multiple < multiples; ++multiple) {
            PetscInt column = multiple*nr + ir;
            if (side != KINETIC)
                jac->SetRow(ir, 1, &column, &zero);
            else
                for (len_t j = 0; j < distributionGrid->GetNp2(ir); ++j)
                    if (!distributionGrid->IsNegativePitchTrappedIgnorableCell(ir, j))
                        jac->SetRow(Row(ir, offset, j), 1, &column, &zero);
        }
        offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
    }
    return AddPartialJacobianContributions(qtyId, derivId, jac, f, false);
}

/**
 * At fixed reservoir densities, coefficient changes affect both the local
 * inward flux and the integrated request of each pole.
 */
void ExternalKineticBoundary::AddToVectorElements_c(
    real_t *vec, const real_t *f, const real_t *const*, const real_t *const* dA,
    const real_t *const*, const real_t *const*, const real_t *const* dD,
    const real_t *const* dDx, const real_t *const*, const real_t *const*,
    jacobian_interp_mode
) {
    for (len_t ir = 0, offset = 0; ir < grid->GetNr(); ++ir) {
        const auto faces = EvaluateFaces(ir, offset, f);
        const auto reservoirs = LimitInflow(ir, RequestedInflow(faces));
        const len_t np = distributionGrid->GetNp1(ir);
        std::vector<real_t> outwardDerivative(faces.size());
        std::vector<PoleValues> inwardDerivative(faces.size());
        PoleValues dRequested{};
        for (len_t j = 0; j < faces.size(); ++j) {
            const auto &face = faces[j];
            if (face.derivative.empty())
                continue;
            const len_t index = j*(np+1)+np;
            const real_t da = dA ? dA[ir][index] : 0;
            const real_t dd = dD ? dD[ir][index] : 0;
            const real_t ddx = dDx ? dDx[ir][index] : 0;
            if (face.flux > 0)
                outwardDerivative[j] = face.trace.Flux(da, dd, ddx);
            for (len_t pole = 0; pole < dRequested.size(); ++pole) {
                const auto &inflow = face.inflow[pole];
                if (inflow.flux < 0) {
                    inwardDerivative[j][pole] = inflow.trace.Flux(da, dd, ddx);
                    dRequested[pole] -= face.weight*face.fraction[pole]*inwardDerivative[j][pole];
                }
            }
        }
        for (len_t j = 0; j < faces.size(); ++j) {
            const auto &face = faces[j];
            real_t value = 0;
            for (len_t pole = 0; pole < reservoirs.size(); ++pole) {
                if (!IncludesPole(pole))
                    continue;
                const auto &reservoir = reservoirs[pole];
                const real_t dInflow = inwardDerivative[j][pole];
                // The density row sums the inward flux, lambda*I, over pitch.
                const real_t inward = side == KINETIC
                    ? reservoir.scale*dInflow + face.inflow[pole].flux*reservoir.dRate*dRequested[pole]
                    : reservoir.scale*reservoir.scale*dInflow;
                value += face.fraction[pole]*(outwardDerivative[j] + inward);
            }
            vec[Row(ir, offset, j)] += Scale(face)*value;
        }
        offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
    }
}

void ExternalKineticBoundary::AddToMatrixElements(FVM::Matrix *, real_t *) {
    throw FVM::OperatorException("The two-way external boundary requires the nonlinear solver.");
}

/** Report the net and gross rates used by the residual. */
void ExternalKineticBoundary::GetFlux(real_t *net, real_t *outward, real_t *inward, Pole selected) const {
    const auto *f = unknowns->GetUnknownData(idF);
    for (len_t ir = 0, offset = 0; ir < grid->GetNr(); ++ir) {
        const auto faces = EvaluateFaces(ir, offset, f);
        const auto rates = RequestedInflow(faces);
        const auto reservoirs = LimitInflow(ir, rates);
        real_t in = 0;
        for (len_t pole = 0; pole < reservoirs.size(); ++pole)
            if (selected == BOTH || selected == pole)
                in += rates[pole].value*reservoirs[pole].scale;
        real_t out = 0;
        for (const auto &face : faces)
            out += face.weight*std::max(real_t(0), face.flux)
                * (selected == BOTH ? 1 : face.fraction[selected]);
        if (net) net[ir] = out-in;
        if (outward) outward[ir] = out;
        if (inward) inward[ir] = in;
        offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
    }
}

/** Requested rate before inventory limiting, for output diagnostics. */
void ExternalKineticBoundary::GetRequestedInflow(real_t *rate, Pole selected) const {
    const auto *f = unknowns->GetUnknownData(idF);
    for (len_t ir = 0, offset = 0; ir < grid->GetNr(); ++ir) {
        const auto rates = RequestedInflow(EvaluateFaces(ir, offset, f));
        rate[ir] = selected == BOTH ? rates[POSITIVE].value+rates[NEGATIVE].value : rates[selected].value;
        offset += distributionGrid->GetMomentumGrid(ir)->GetNCells();
    }
}
