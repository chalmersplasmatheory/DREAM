/**
 * This equation term implements turbulent electron radial diffusion as
 * described by Rechester & Rosenbluth (PRL 40 1978):
 *
 *   Drr = pi*q*R0*(dB/B)^2 * v_||
 *
 * where q = q(r) denotes the tokamak safety factor, R0 is the tokamak major
 * radius, v_|| is the electron parallel speed, and dB is the magnitude by which
 * the magnetic field strength oscillates. The product q*R0 is given by the
 * user, or else taken as the major radius of the radial grid (q = 1), or 1 m
 * in cylindrical geometry.
 */


#include "DREAM/Constants.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransport.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransmission.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/UnknownQuantityHandler.hpp"


using namespace DREAM;


/**
 * Constructor.
 *
 * grid: Computational grid on which the equation term is defined.
 * dB_B: Object representing the time evolution of the magntiude of
 *       the magnetic field oscillation (dB/B).
 * qR0:  Safety factor times major radius (m) in the diffusion
 *       coefficient. If zero, the major radius of the radial grid is
 *       used, or 1 m in cylindrical geometry (where R0 = inf).
 */
RechesterRosenbluthTransport::RechesterRosenbluthTransport(
    FVM::Grid *grid, enum OptionConstants::momentumgrid_type mgtype, FVM::Interpolator1D *dB_B,
    const real_t qR0, RechesterRosenbluthTransmission *transmission
) : DiffusionTerm(grid), mgtype(mgtype), deltaBOverB(dB_B), qR0(qR0), transmission(transmission) {
    SetName("RechesterRosenbluthTransport");
}

/**
 * Destructor.
 */
RechesterRosenbluthTransport::~RechesterRosenbluthTransport() {
    delete this->deltaBOverB;
}


/**
 * Rebuild this equation term.
 */
void RechesterRosenbluthTransport::Rebuild(
    const real_t t, const real_t, FVM::UnknownQuantityHandler*
) {
    const real_t *dB_B = this->deltaBOverB->Eval(t);

    // XXX Here we assume that all momentum grids are the same
    // at all radii...
    const len_t nr = this->grid->GetNr();
    auto mg = this->grid->GetMomentumGrid(0);

    const real_t
        *p1 = mg->GetP1(),
        *p2 = mg->GetP2();
    const len_t
        np1 = mg->GetNp1(),
        np2 = mg->GetNp2();

    // q*R0, if not given: the major radius, which is 'inf' in
    // cylindrical geometry. If so, we instead set it to 1 and
    // effectively remove it from the diffusion expression,
    // allowing the user to fully control the diffusion magnitude
    // using the dB/B parameter.
    real_t qR0 = this->qR0;
    if (qR0 <= 0) {
        qR0 = this->grid->GetRadialGrid()->GetR0();
        if (isinf(qR0))
            qR0 = 1.0;
    }

    for (len_t ir = 0; ir < nr+1; ir++) {
        const real_t *BA_xi = grid->GetBA_xi_fr(ir);
        for (len_t i = 0; i < np1; i++) {
            if(np2==1 && (mgtype == OptionConstants::MOMENTUMGRID_TYPE_PXI)){
                // ISOTROPIC mode: set pitch-angle averaged diffusion coefficient
                real_t v = Constants::c * p1[i] / sqrt(1+p1[i]*p1[i]);
                real_t xiT = grid->GetRadialGrid()->GetXi0TrappedBoundary_fr(ir);
                real_t geometricFactor = 0.5 * grid->GetRadialGrid()->GetFSA_B_f(ir) * (1 - xiT*xiT);
                real_t D = M_PI * qR0 * dB_B[ir]*dB_B[ir] * v * geometricFactor;
                Drr(ir,i,0) += D;
            } else {
                for (len_t j = 0; j < np2; j++) {
                    // Only replace the link between a passing and a trapped
                    // centre. Ordinary passing links and both external faces
                    // retain their original conductance.
                    if (transmission && ir > 0 && ir < nr &&
                        grid->IsTrapped(ir-1,i,j) != grid->IsTrapped(ir,i,j))
                        continue;
                    real_t vpar=1;
                    if (mgtype == OptionConstants::MOMENTUMGRID_TYPE_PXI)
                        vpar = Constants::c * p1[i]*p2[j] / sqrt(1+p1[i]*p1[i]);
                    else if (mgtype == OptionConstants::MOMENTUMGRID_TYPE_PPARPPERP)
                        vpar = Constants::c * p1[i] / sqrt(1 + p1[i]*p1[i] + p2[j]*p2[j]);

                    // Set diffusion coefficient...
                    real_t D = M_PI * qR0 * dB_B[ir]*dB_B[ir] * fabs(vpar) * BA_xi[j*np1+i];
                    Drr(ir, i, j) += D;
                }
            }
		}
	}

    if (transmission)
        transmission->AddCoefficients(*this,dB_B,qR0);
}
