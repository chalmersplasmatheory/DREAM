#include "DREAM/Equations/Kinetic/MollerBoltzmannOperator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "DREAM/DREAMException.hpp"
#include "DREAM/Settings/OptionConstants.hpp"

using namespace DREAM;

MollerBoltzmannOperator::MollerBoltzmannOperator(
    FVM::Grid *gridKnockon, const FVM::Grid *grid_primary, FVM::UnknownQuantityHandler *unknowns,
    len_t id_f_primary, const MollerEnergyKernel *energyKernel,
    const MollerDeltaAngleKernel *angleKernel, real_t scaleFactor
)
    : FVM::EquationTerm(gridKnockon),
      gridPrimary(grid_primary),
      unknowns(unknowns),
      id_f_primary(id_f_primary),
      scaleFactor(scaleFactor),
      energyKernel(energyKernel),
      angleKernel(angleKernel) {
    SetName("MollerBoltzmannOperator");

    ValidateInputParameters();
    GridRebuilt();

    const len_t id_ntot = unknowns->GetUnknownID(OptionConstants::UQTY_N_TOT);
    AddUnknownForJacobian(unknowns, id_ntot);
}

void MollerBoltzmannOperator::ValidateInputParameters() const {
    if (energyKernel == nullptr || angleKernel == nullptr)
        throw DREAMException("MollerBoltzmannOperator: missing energy or angular kernel.");
    if (unknowns == nullptr) {
        throw DREAMException("MollerBoltzmannOperator: 'unknowns' must not be null.");
    }
}

void MollerBoltzmannOperator::ValidateGridAssumptions() const {
    if (grid == nullptr || gridPrimary == nullptr) {
        throw DREAMException("MollerBoltzmannOperator: grid pointers must not be null.");
    }
    if (grid->GetNr() != gridPrimary->GetNr()) {
        throw DREAMException("MollerBoltzmannOperator: grid and grid_primary must have same Nr.");
    }
    for (len_t ir = 1; ir < grid->GetNr(); ++ir) {
        if (grid->GetMomentumGrid(ir) != grid->GetMomentumGrid(0)) {
            throw DREAMException(
                "MollerBoltzmannOperator: requires shared knock-on MomentumGrid across radii."
            );
        }
        if (gridPrimary->GetMomentumGrid(ir) != gridPrimary->GetMomentumGrid(0)) {
            throw DREAMException(
                "MollerBoltzmannOperator: requires shared primary MomentumGrid across radii."
            );
        }
    }
}

/**
 * Collect the stored primary inventory W_kl = dp_k dxi_l Vp_kl f_kl
 * once per radius. In CH mode collapse each momentum slice to two signed
 * weights. Their sum is the same primary inventory as in full Møller.
 */
void MollerBoltzmannOperator::BuildPrimaryWeights(
    len_t ir, const real_t *f_primary_ir, real_t *W_k_l
) const {
    const auto *mgP = gridPrimary->GetMomentumGrid(ir);

    const len_t Np1P = mgP->GetNp1();
    const len_t NxiP = mgP->GetNp2();

    const real_t *dp1 = mgP->GetDp1();
    const real_t *dxi1 = mgP->GetDp2();
    const real_t *VpP = gridPrimary->GetVp(ir);

    if (angleKernel->UsesChiuHarvey()) {
        std::fill(W_k_l, W_k_l + 2 * Np1P, 0);
        for (len_t l = 0; l < NxiP; ++l) {
            if (gridPrimary->GetVpOverP2AtZero(ir)[l] == 0)
                continue;
            const real_t positiveWidth = dxi1[l] * positivePoleFraction[ir * NxiP + l];
            const real_t negativeWidth = dxi1[l] - positiveWidth;
            const len_t base = l * Np1P;
            for (len_t k = 0; k < Np1P; ++k) {
                const real_t density = VpP[base + k] * f_primary_ir[base + k];
                W_k_l[2*k] += positiveWidth * density;
                W_k_l[2*k+1] += negativeWidth * density;
            }
        }
        for (len_t k = 0; k < Np1P; ++k) {
            W_k_l[2*k] *= dp1[k];
            W_k_l[2*k+1] *= dp1[k];
        }
        return;
    }

    for (len_t l = 0; l < NxiP; ++l) {
        const real_t dxi = dxi1[l];
        const len_t base_lk = l * Np1P;
        for (len_t k = 0; k < Np1P; ++k) {
            const len_t idx_lk = base_lk + k;
            W_k_l[k * NxiP + l] = dp1[k] * dxi * VpP[idx_lk] * f_primary_ir[idx_lk];
        }
    }
}

/**
 * Assemble the explicit-time Boltzmann source on the knock-on grid from f_primary.
 *
 * Precompute W_{k l} = dp1_k dxi_l Vp_{k l} f_{k l} for each radius,
 * or their two signed pitch sums for Chiu–Harvey. Group the resulting
 * weights by angular slice before the contraction for each outgoing cell.
 */
void MollerBoltzmannOperator::SetSourceVector(const real_t *f_primary) {
    len_t offK = 0;
    len_t offP = 0;

    const len_t Nr = grid->GetNr();

    for (len_t ir = 0; ir < Nr; ++ir) {
        const auto *mgK = grid->GetMomentumGrid(ir);
        const auto *mgP = gridPrimary->GetMomentumGrid(ir);

        const real_t *VpK = grid->GetVp(ir);
        real_t *source = sourceVector.data() + offK;
        BuildPrimaryWeights(ir, f_primary + offP, primaryWeights.data());
        angleKernel->SetSource(
            ir, primaryWeights.data(), energyKernel->DifferentialCS(), pitchWeights.data(), source
        );

        for (len_t q = 0; q < mgK->GetNCells(); ++q)
            source[q] = VpK[q] != 0 ? source[q] * (scaleFactor / VpK[q]) : 0;

        offK += mgK->GetNCells();
        offP += mgP->GetNCells();
    }
}

void MollerBoltzmannOperator::Rebuild(real_t /*t*/, real_t /*dt*/, FVM::UnknownQuantityHandler *uqh) {
    if (uqh != nullptr) {
        if (uqh != this->unknowns)
            t_source_rebuilt = -std::numeric_limits<real_t>::infinity();
        this->unknowns = uqh;
    }
    // A sequence of stationary iterates has no distinct history times.
    if (trialPrimary) {
        SetSourceVector(unknowns->GetUnknownData(id_f_primary));
        return;
    }

    // Adaptive half-step and full-step trials may have the same endpoint t,
    // but different previous solutions. Cache against the time of the data
    // actually used, which is unchanged during Newton iterations.
    const real_t t_previous = unknowns->GetUnknownDataPreviousTime(id_f_primary);
    if (t_previous != t_source_rebuilt) {
        const real_t *f_primary = unknowns->GetUnknownDataPrevious(id_f_primary);
        SetSourceVector(f_primary);
        t_source_rebuilt = t_previous;
    }
}

void MollerBoltzmannOperator::SetVectorElements(real_t *vec, const real_t *x) {
    len_t offset = 0;
    for (len_t ir = 0; ir < grid->GetNr(); ++ir) {
        const auto *mg = grid->GetMomentumGrid(ir);
        const len_t Np = mg->GetNp1();
        const len_t Nxi = mg->GetNp2();

        for (len_t j = 0; j < Nxi; ++j) {
            const len_t base = offset + Np * j;
            for (len_t i = 0; i < Np; ++i) {
                const len_t ind = base + i;
                vec[ind] += x[ir] * sourceVector[ind];
            }
        }
        offset += mg->GetNCells();
    }
}

bool MollerBoltzmannOperator::SetJacobianBlock(
    const len_t uqtyId, const len_t derivId, FVM::Matrix *jac, const real_t * /*x*/
) {
    if (derivId != uqtyId) {
        return false;
    }
    SetMatrixElements(jac, nullptr);
    return true;
}

void MollerBoltzmannOperator::SetMatrixElements(FVM::Matrix *mat, real_t * /*rhs*/) {
    len_t offset = 0;
    for (len_t ir = 0; ir < grid->GetNr(); ++ir) {
        const auto *mg = grid->GetMomentumGrid(ir);
        const len_t Np = mg->GetNp1();
        const len_t Nxi = mg->GetNp2();

        for (len_t j = 0; j < Nxi; ++j) {
            const len_t base = offset + Np * j;
            for (len_t i = 0; i < Np; ++i) {
                const len_t ind = base + i;
                mat->SetElement(ind, ir, sourceVector[ind]);
            }
        }
        offset += mg->GetNCells();
    }
}

bool MollerBoltzmannOperator::GridRebuilt() {
    ValidateGridAssumptions();
    t_source_rebuilt = -std::numeric_limits<real_t>::infinity();
    sourceVector.resize(grid->GetNCells());
    primaryWeights.resize(gridPrimary->GetNp1(0) * angleKernel->GetPrimaryPitchColumns(0));
    pitchWeights.resize(angleKernel->GetPitchScratchSize());
    if (angleKernel->UsesChiuHarvey())
        KnockOnUtilities::BuildPrimaryPoleFractions(gridPrimary, positivePoleFraction);

    return true;
}

/**
 * Euclidean transpose of the primary gain. The dual of a per-particle
 * functional already includes the volume weights. Ignore empty rows
 * when undoing the outgoing-cell volume division.
 */
void MollerBoltzmannOperator::ApplyTranspose(
    const real_t *z, const real_t *nTot, real_t *out
) const {
    for (len_t ir = 0, q = 0, p = 0; ir < grid->GetNr(); ++ir) {
        const auto *mg = gridPrimary->GetMomentumGrid(ir);
        const len_t np = mg->GetNp1(), nx = mg->GetNp2();
        const len_t nq = grid->GetMomentumGrid(ir)->GetNCells();
        const auto *V = grid->GetVp(ir);
        std::vector<real_t> a(nq), b(np*angleKernel->GetPrimaryPitchColumns(ir));
        for (len_t i = 0; i < nq; ++i)
            a[i] = V[i] ? z[q+i]*nTot[ir]*scaleFactor/V[i] : 0;
        angleKernel->SetSourceTranspose(ir, a.data(), energyKernel->DifferentialCS(), b.data());
        for (len_t l = 0; l < nx; ++l) {
            const bool ch = angleKernel->UsesChiuHarvey();
            const real_t pos = ch ? positivePoleFraction[ir*nx+l] : 0;
            for (len_t k = 0; k < np; ++k) {
                const real_t v = ch ? pos*b[2*k] + (1-pos)*b[2*k+1] : b[k*nx+l];
                out[p+l*np+k] = v * mg->GetDp1(k)*mg->GetDp2(l)*gridPrimary->GetVp(ir,k,l);
            }
        }
        q += nq;
        p += np*nx;
    }
}
