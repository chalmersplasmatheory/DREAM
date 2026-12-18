/**
 * Radial diffusion at fixed xi0 on a grid aligned with both the radial
 * centres and faces. See doc/notes/trappedbc.tex for the local closure.
 */
#include <cmath>
#include "DREAM/Constants.hpp"
#include "DREAM/Equations/Kinetic/RechesterRosenbluthTransmission.hpp"
#include "DREAM/Equations/PitchScatterFrequency.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/FVMException.hpp"

using namespace DREAM;


RechesterRosenbluthTransmission::RechesterRosenbluthTransmission(
    FVM::Grid *g, PitchScatterFrequency *nuD, FVM::UnknownQuantityHandler *u, bool ionJacobian
) : BoundaryCondition(g), nuD(nuD) {
    SetName("RechesterRosenbluthTransmission");
    id_ncold = u->GetUnknownID(OptionConstants::UQTY_N_COLD);
    id_Tcold = u->GetUnknownID(OptionConstants::UQTY_T_COLD);
    id_ions = u->GetUnknownID(OptionConstants::UQTY_ION_SPECIES);
    nIons = ionJacobian ? u->GetUnknown(id_ions)->NumberOfMultiples() : 0;
    GridRebuilt();
}

/**
 * Locate the end of each passing interval in either radial direction.
 * Interpolate (Bmax-Bmin)/(Bmax+Bmin) on each half cell. This is r/R0
 * for concentric circles. A pitch line may end before the radial face
 * (no transmitted flux), or beyond it, towards a trapped centre.
 */
bool RechesterRosenbluthTransmission::GridRebuilt() {
    crossings.clear();
    const auto *rg = grid->GetRadialGrid();
    const auto *mg = grid->GetMomentumGrid(0);
    const len_t nr = grid->GetNr(), np = mg->GetNp1();
    auto epsilon = [](real_t T) { return T*T/(2-T*T); };

    // beta = <|xi|/T> / <B/Bmin> on the limiting passing orbit.
    std::vector<real_t> beta(nr);
    for (len_t ir = 0; ir < nr; ir++) {
        const len_t j = grid->GetPassingFacePlus(ir);
        if (j)
            beta[ir] = grid->PitchFluxMoment(ir,0,j,FVM::Grid::PITCH_XI2_OVER_B)
                     / grid->PitchFluxMoment(ir,0,j,FVM::Grid::PITCH_XI);
    }

    for (len_t ir = 0; ir < nr; ir++) {
        const real_t T = rg->GetXi0TrappedBoundary(ir);
        for (len_t face : {ir, ir+1}) {
            if (face == 0)
                continue;
            const real_t Tf = rg->GetXi0TrappedBoundary_fr(face);
            const len_t it = face == nr ? ir : (face == ir ? ir-1 : ir+1);
            const real_t Tt = rg->GetXi0TrappedBoundary(it);
            for (len_t j = 0; j < mg->GetNp2(); j++) {
                const real_t w = mg->GetP2(j);
                if (w <= T || (w > Tf && w > Tt))
                    continue;

                const bool open = w > Tf;
                const len_t jm = grid->GetMirroredPitchIndex(ir,j);
                if (std::abs(w+mg->GetP2(jm)) > 1e-12 ||
                    std::abs(mg->GetDp2(j)-mg->GetDp2(jm)) > 1e-12)
                    throw FVM::FVMException("RR transmission requires mirrored pitch cells near trapping.");

                const real_t r = rg->GetR(ir), rf = rg->GetR_f(face);
                const real_t r0 = open ? rf : r, r1 = open ? rg->GetR(it) : rf;
                const real_t e0 = epsilon(open ? Tf : T), e1 = epsilon(open ? Tt : Tf);
                const real_t slope = (e1-e0)/(r1-r0);
                const real_t d = std::abs((r0-r)+(epsilon(w)-e0)/slope);
                const real_t h = open ? std::abs(rg->GetR(it)-r) : 0;
                if (!(d > 0) || (open && !(d < h)))
                    throw FVM::FVMException("Invalid distance to RR trapped-passing boundary at r=%g, xi0=%g.",r,w);

                real_t resistance = 0;
                if (open) {
                    const real_t b = T ? beta[ir]+(beta[it]-beta[ir])*d/h : beta[it];
                    if (!(b > 0) || !std::isfinite(b))
                        throw FVM::FVMException("Invalid pitch moment at RR crossing near r=%g, xi0=%g.",r,w);
                    const real_t Tp = (2-w*w)*(2-w*w)*slope / (4*w);
                    // omega = resistance * pi q R0 (dB/B)^2 v w.
                    resistance = 2*Tp*Tp*(1-d/h) / ((1-w*w)*b);
                }
                crossings.push_back({ir,face,j,jm,d,h,resistance,
                    std::vector<real_t>(np),std::vector<real_t>(np)});
            }
        }
    }
    return true;
}

/**
 * Put the transmitted conductance g into the ordinary radial stencil.
 * Keep the exchange (C/d-g)/2 and the derivative dg/d(nu_D) for this BC.
 * C is the integrated passing weight continued to the face, including
 * on a closed face where the ordinary Drr would be zero.
 */
void RechesterRosenbluthTransmission::AddCoefficients(
    FVM::DiffusionTerm& rr, const real_t *dB_B, real_t R0
) {
    const auto *rg = grid->GetRadialGrid();
    const auto *mg = grid->GetMomentumGrid(0);
    for (auto& s : crossings) {
        const len_t f = s.face;
        const real_t scale = M_PI*R0*dB_B[f]*dB_B[f]*mg->GetP2(s.plus);
        const real_t metric = 2*M_PI*rg->GetVpVol_f(f)*rg->GetFSA_B_f(f)*mg->GetDp2(s.plus);
        for (len_t i = 0; i < mg->GetNp1(); i++) {
            s.exchange[i] = s.dg[i] = 0;
            const real_t p = mg->GetP1(i);
            const real_t A = scale*Constants::c*p/std::sqrt(1+p*p);
            if (A == 0)
                continue;
            const real_t C = metric*p*p*A;
            real_t g = 0;
            if (s.spacing) {
                const real_t nu = nuD->GetValue_f2(s.ir,i,grid->GetPassingFacePlus(s.ir));
                const real_t omega = s.resistance*A;
                if (!(nu >= 0) || !std::isfinite(nu+omega) || !(nu+omega > 0))
                    throw FVM::FVMException("Invalid RR transmission rates at r=%g, p=%g.",rg->GetR(s.ir),p);
                const real_t G = C/s.spacing;
                g = G * (nu/(nu+omega));
                s.dg[i] = G * (omega/(nu+omega)) / (nu+omega);
                for (len_t j : {s.plus,s.minus})
                    rr.Drr(f,i,j) += g*s.spacing/(mg->GetDp2(j)*grid->GetVp_fr(f,i,j));
            }
            s.exchange[i] = (C/s.distance-g)/2;
        }
    }
}

real_t RechesterRosenbluthTransmission::Inventory(len_t ir, len_t j, len_t i) const {
    return grid->GetVp(ir)[j*grid->GetNp1(ir)+i]
        * grid->GetMomentumGrid(ir)->GetDp2(j) * grid->GetRadialGrid()->GetDr(ir);
}

void RechesterRosenbluthTransmission::AddExchange(
    const std::function<void(len_t,len_t,real_t)>& add
) const {
    const len_t np = grid->GetNp1(0), stride = np*grid->GetNp2(0);
    for (const auto& s : crossings) {
        for (len_t i = 0; i < np; i++) {
            if (!s.exchange[i])
                continue;
            const len_t p = stride*s.ir+s.plus*np+i, m = stride*s.ir+s.minus*np+i;
            const real_t a = s.exchange[i]/Inventory(s.ir,s.plus,i);
            const real_t b = s.exchange[i]/Inventory(s.ir,s.minus,i);
            add(p,p,a);  add(p,m,-a);
            add(m,m,b);  add(m,p,-b);
        }
    }
}

void RechesterRosenbluthTransmission::AddToMatrixElements(FVM::Matrix *mat, real_t*) {
    AddExchange([&](len_t i, len_t j, real_t v) { mat->SetElement(i,j,v); });
}

void RechesterRosenbluthTransmission::AddToVectorElements(real_t *vec, const real_t *x) {
    AddExchange([&](len_t i, len_t j, real_t v) { vec[i] += v*x[j]; });
}

/**
 * Only g depends on the background. The signed columns at the trapped
 * centre are distinct until its mirror constraint is applied. The
 * derivative of the exchange is -dg/2 on each leg.
 */
bool RechesterRosenbluthTransmission::AddToJacobianBlock(
    len_t uqtyId, len_t derivId, FVM::Matrix *jac, const real_t *x
) {
    if (uqtyId == derivId) {
        AddToMatrixElements(jac,nullptr);
        return true;
    }
    const len_t multiples = derivId==id_ions ? nIons : (derivId==id_ncold || derivId==id_Tcold);
    if (!multiples)
        return false;

    const real_t *dnu = nuD->GetUnknownPartialContribution(derivId,FVM::FLUXGRIDTYPE_P2);
    const len_t np = grid->GetNp1(0), stride = np*grid->GetNp2(0);
    for (const auto& s : crossings) {
        if (!s.spacing)
            continue;
        const len_t it = s.face==s.ir ? s.ir-1 : s.ir+1;
        for (len_t i = 0; i < np; i++) {
            if (!s.dg[i])
                continue;
            const len_t p = s.ir*stride+s.plus*np+i, m = s.ir*stride+s.minus*np+i;
            const len_t t = it*stride+s.plus*np+i, tm = it*stride+s.minus*np+i;
            const real_t avg = (x[p]+x[m])/2;
            for (len_t n = 0; n < multiples; n++) {
                const len_t col = n*grid->GetNr()+s.ir;
                const real_t dg = s.dg[i]*dnu[col*(stride+np)+grid->GetPassingFacePlus(s.ir)*np+i];
                const real_t plus = dg*(avg-x[t]), minus = dg*(avg-x[tm]);
                jac->SetElement(p,col,plus/Inventory(s.ir,s.plus,i));
                jac->SetElement(m,col,minus/Inventory(s.ir,s.minus,i));
                jac->SetElement(t,col,-(plus+minus)/Inventory(it,s.plus,i));
            }
        }
    }
    return true;
}
