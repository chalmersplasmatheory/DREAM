#ifndef _DREAM_EQUATIONS_MOLLER_DELTA_ANGLE_KERNEL_HPP
#define _DREAM_EQUATIONS_MOLLER_DELTA_ANGLE_KERNEL_HPP

#include <vector>
#include "DREAM/Equations/Kinetic/MollerPitchReconstruction.hpp"

#include "DREAM/Equations/Kinetic/MollerScatteringGrid.hpp"
#include "DREAM/Equations/KnockOnUtilities.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/Grid/Grid.hpp"

namespace DREAM {

/**
 * Cell-integrated pitch redistribution for the Møller gain. Chiu-Harvey
 * restricts the primary pitch to two poles. Rosenbluth-Putvinski also
 * replaces the primary momentum grid by a single point at infinity.
 */
class MollerDeltaAngleKernel {
   private:
    // Nonzero span of a column D_mjl on the compact receiving pitch grid.
    struct PitchColumn {
        len_t first, count, offset;
    };
    struct RowGroup {
        len_t row, group;
    };
    struct Surface {
        MollerScatteringGrid::Weights momentum;
        MollerPitchReconstruction reconstruction;
        std::vector<len_t> incidentPitch, receivingPitch;
        std::vector<PitchColumn> columns;
        // One contiguous array of pitch columns per angular sample.
        std::vector<std::vector<real_t>> values;
        // For each angular sample, index the outgoing rows using it.
        std::vector<std::vector<RowGroup>> byAngle;
    };

    const FVM::Grid *gridK;
    const FVM::Grid *gridP;
    real_t pCutoff;
    len_t nXiStars, poloidalOrder, pitchOrder, scatteringResolution;
    OptionConstants::boltzmann_model model;
    len_t fieldNodes, scratchSize;
    MollerPitchReconstruction::Scheme scheme;
    bool printTiming;
    std::vector<Surface> surfaces;

    void ValidateGridAssumptions() const;
    void BuildPitchTable(
        len_t ir, const MollerScatteringGrid &mesh, const KnockOnUtilities::FieldDistribution &field
    );
    const real_t *PackPrimaryWeights(len_t ir, const real_t *W, real_t *&work) const;
    static void AccumulateByAngle(
        const Surface &, len_t npK, len_t npP, const real_t *packed, const real_t *sigma,
        real_t *work, real_t *out
    );
    static void AccumulateRow(
        const Surface &, len_t i, const real_t *packed, const real_t *sigma, real_t *work,
        real_t *out, len_t stride
    );

   public:
    MollerDeltaAngleKernel(
        const FVM::Grid *gridK, const FVM::Grid *gridP, real_t pCutoff, len_t nXiStars,
        len_t poloidalOrder, len_t pitchOrder = 8,
        OptionConstants::boltzmann_model model = OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER,
        len_t fieldNodes = 257,
        len_t scatteringResolution = MollerScatteringGrid::DEFAULT_RESOLUTION,
        MollerPitchReconstruction::Scheme scheme = MollerPitchReconstruction::CONSTANT,
        bool printTiming = false
    );
    void GridRebuilt();

    bool UsesChiuHarvey() const { return model == OptionConstants::BOLTZMANN_MODEL_CHIU_HARVEY; }
    len_t GetPrimaryPitchColumns(len_t ir) const {
        return model == OptionConstants::BOLTZMANN_MODEL_FULL_MOLLER ? gridP->GetNp2(ir) : 2;
    }
    // No incident distribution can populate an outgoing momentum cell
    // with an empty list of scattering groups.
    bool HasMomentumSupport(len_t ir, len_t i) const {
        const auto &offsets = surfaces[ir].momentum.rowOffsets;
        return offsets[i] != offsets[i + 1];
    }
    len_t GetPitchScratchSize() const { return scratchSize; }

    // The following two methods add to a single outgoing momentum row.
    void AccumulatePitch(
        len_t ir, len_t i, len_t k, const real_t *W_l, real_t Sik, real_t *outPitch_j
    ) const;
    void AccumulatePitchAllPrimaries(
        len_t ir, len_t i, const real_t *W_kl, const real_t *S_ik, real_t *scratch,
        real_t *outPitch_j
    ) const;

    // Overwrite a complete surface in DREAM's native [j][i] order.
    // The caller supplies GetPitchScratchSize() elements of workspace.
    void SetSource(
        len_t ir, const real_t *W_kl, const real_t *S_ik, real_t *scratch, real_t *out_ji
    ) const;
};

} // namespace DREAM
#endif
