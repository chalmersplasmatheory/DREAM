/**
 * Prescribed radial heat velocity, acting on the reconstructed T_cold.
 * The advection coefficient includes the face heat capacity in J/(m^3 eV).
 */
#include "DREAM/Constants.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "DREAM/Equations/Fluid/HeatTransportAdvection.hpp"
#include "FVM/UnknownQuantityHandler.hpp"

using namespace DREAM;

HeatTransportAdvection::HeatTransportAdvection(
    FVM::Grid *grid, FVM::Interpolator1D *velocity, FVM::UnknownQuantityHandler *unknowns
) : FVM::AdvectionTerm(grid), velocity(velocity),
    id_ncold(unknowns->GetUnknownID(OptionConstants::UQTY_N_COLD)) {
    SetName("HeatTransportAdvection");
    AddUnknownForJacobian(unknowns, id_ncold);
}

void HeatTransportAdvection::Rebuild(
    real_t t, real_t, FVM::UnknownQuantityHandler *unknowns
) {
    this->time = t;
    const real_t *speed = velocity->Eval(t);
    const real_t *density = unknowns->GetUnknownData(id_ncold);
    const len_t nr = grid->GetNr();
    for (len_t ir = 0; ir <= nr; ir++) {
        const real_t w = deltaRadialFlux[ir];
        real_t faceDensity = 0;
        if (ir > 0)
            faceDensity += (1-w)*density[ir-1];
        if (ir < nr)
            faceDensity += w*density[ir];

        Fr(ir, 0, 0) += 1.5*Constants::ec*speed[ir]*faceDensity;
    }
}

void HeatTransportAdvection::SetPartialAdvectionTerm(len_t derivId, len_t) {
    if (derivId != id_ncold)
        return;

    ResetDifferentiationCoefficients();
    const real_t *speed = velocity->Eval(time);
    for (len_t ir = 0; ir <= grid->GetNr(); ir++)
        dFr(ir, 0, 0, 0) = 1.5*Constants::ec*speed[ir];
}
