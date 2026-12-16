/**
 * Implementation of an overarching 'Grid' object.
 */

#include <algorithm>
#include <functional>
#include <vector>
#include "FVM/Grid/Grid.hpp"
#include "FVM/FVMException.hpp"


using namespace std;
using namespace DREAM::FVM;

/**
 * Index of the pitch cell containing the reflection of the centre of j.
 * Use the same cell for the mirror constraint and the radial flux balance.
 */
len_t Grid::GetMirroredPitchIndex(len_t ir, len_t j) const {
    const auto *mg = momentumGrids[ir];
    const len_t nxi = mg->GetNp2();
    const real_t *faces = mg->GetP2_f();
    const real_t xi = -mg->GetP2(j);

    // Search the interior faces so the result is in [0,nxi).
    if (mg->GetDp2(0) > 0)
        return upper_bound(faces+1, faces+nxi, xi) - (faces+1);
    else
        return upper_bound(faces+1, faces+nxi, xi, greater<real_t>()) - (faces+1);
}

/**
 * Constructor.
 */
Grid::Grid(RadialGrid *rg, MomentumGrid *mg, const real_t /*t0*/, FluxSurfaceAverager::quadrature_method qm_trapped, len_t ntheta_interp_trapped) {
    this->rgrid = rg;
    this->momentumGrids = new MomentumGrid*[rgrid->GetNr()];

    for (len_t i = 0; i < rgrid->GetNr(); i++)
        this->momentumGrids[i] = mg;


    FluxSurfaceAverager *FSA = rg->GetFluxSurfaceAverager();

    // if default ntheta, take same as in the flux surface averager 
    if(ntheta_interp_trapped==0)
        ntheta_interp_trapped = FSA->GetNTheta();

    bounceAverager = new BounceAverager(this, FSA,ntheta_interp_trapped,qm_trapped);
}

/**
 * Destructor.
 */
Grid::~Grid() {
    const len_t nr = this->GetNr();

    delete this->bounceAverager;

    // Destroy momentum grids
    //   Since several, or even all, radii may share
    //   a single momentum grid, we should be careful
    //   not to try to double-free any momentum grid.
    vector<MomentumGrid*> deletedPtrs(nr);
    for (len_t i = 0; i < nr; i++) {
        MomentumGrid *p = this->momentumGrids[i];

        // Has the MomentumGrid been deleted already?
        if (find(deletedPtrs.begin(), deletedPtrs.end(), p) != deletedPtrs.end())
            continue;

        deletedPtrs.push_back(p);
        delete p;
    }
    delete [] this->momentumGrids;
    
    DeallocateVprime();
    DeallocateBAvg();
    DeallocateBounceParameters();

    if(avalancheDeltaHat != nullptr){
        for(len_t ir=0; ir<nr; ir++){
            delete [] avalancheDeltaHat[ir];
            delete [] avalancheDeltaHatNegativePitch[ir];
        }
        delete [] avalancheDeltaHat;
        delete [] avalancheDeltaHatNegativePitch;
    }
}

/*****************************
 * PUBLIC METHODS            *
 *****************************/
/**
 * Get the total number of cells on this grid,
 * including on the momentum grids at each radius.
 */
const len_t Grid::GetNCells() const {
    const len_t Nr = this->GetNr();
    len_t N = 0;

    for (len_t i = 0; i < Nr; i++)
        N += this->momentumGrids[i]->GetNCells();

    return N;
}

/**
 * Get the total number of cells on the radial flux grid,
 * including on the momentum grids at each radius.
 */
const len_t Grid::GetNCells_fr() const {
    const len_t Nr = this->GetNr();
    len_t N = 0;

    for (len_t i = 0; i < Nr; i++)
        N += this->momentumGrids[i]->GetNCells();

    // XXX here we assume that all momentum grids are the same
    // double count last momentum grid (since nr+1)
    N += this->momentumGrids[Nr-1]->GetNCells();

    return N;
}

/**
 * Get the total number of cells on the p1 flux grid.
 */
const len_t Grid::GetNCells_f1() const {
    const len_t Nr = this->GetNr();
    len_t N = 0;

    for (len_t i = 0; i < Nr; i++)
        N += this->momentumGrids[i]->GetNCells_f1();

    return N;
}

/**
 * Get the total number of cells on the p2 flux grid.
 */
const len_t Grid::GetNCells_f2() const {
    const len_t Nr = this->GetNr();
    len_t N = 0;

    for (len_t i = 0; i < Nr; i++)
        N += this->momentumGrids[i]->GetNCells_f2();

    return N;
}

/**
 * Integrate the given vector numerically over the entire
 * phase space (radius+momentum).
 *
 * vec: Vector to integrate numerically.
 */
real_t Grid::Integral(const real_t *vec) const {
    real_t I = 0;

    for (len_t ir = 0, offset=0; ir < this->GetNr(); ir++) {
        real_t VpVol = this->GetVpVol(ir);
        real_t dr    = this->GetRadialGrid()->GetDr(ir);
        I += this->IntegralMomentumAtRadius(ir, vec+offset) * VpVol * dr;

        offset += this->GetMomentumGrid(ir)->GetNCells();
    }

    return I;
}

/**
 * Integrate the given vector numerically over the momentum
 * grids at all radii. The result is stored in the vector
 * 'I', which must be of size 'nr'. The vector 'I' is
 * subsequently returned. If 'I' is a nullptr, a new vector
 * of size 'nr' is allocated and returned.
 *
 * vec: Vector to integrate numerically.
 * I:   Contains integral on return. Must be of size 'nr'. If
 *      'nullptr', this method allocates a new vector of size
 *      'nr', stores the result in it and returns it.
 */
real_t *Grid::IntegralMomentum(const real_t *vec, real_t *I) const {
    if (I == nullptr)
        I = new real_t[this->GetNr()];

    for (len_t ir = 0, offset=0; ir < this->GetNr(); ir++) {
        I[ir] = this->IntegralMomentumAtRadius(ir, vec+offset);
        offset += this->GetMomentumGrid(ir)->GetNCells();
    }

    return I;
}

/**
 * Integrate the given vector numerically over the momentum
 * grid corresponding to the specified radius.
 *
 * ir:  Index of radius to integrate over.
 * vec: Vector to integrate of size np1*np2.
 */
real_t Grid::IntegralMomentumAtRadius(const len_t ir, const real_t *vec) const {
    MomentumGrid *mg = this->GetMomentumGrid(ir);
    const len_t   np1 = mg->GetNp1(),  np2 = mg->GetNp2();
    const real_t *dp1 = mg->GetDp1(), *dp2 = mg->GetDp2();
    const real_t *Vp = this->GetVp(ir);
    const real_t VpVol = this->GetVpVol(ir);

    real_t I = 0;
    for (len_t j = 0; j < np2; j++) 
        for (len_t i = 0; i < np1; i++) {
            len_t idx = j*np1 + i;
            I += vec[idx]*Vp[idx] * dp1[i]*dp2[j];
        }
    
    return I/VpVol;
}

/**
 * Rebuilds any non-static (i.e. time dependent) grids
 * used. This can be used if, for example, a dynamically
 * evolving magnetic equilibrium is used, or if some
 * grids are adaptive.
 *
 * t: Time to which re-build the grids for.
 */
bool Grid::Rebuild(const real_t t) {
    bool rgridUpdated = false, updated = false;

    // Re-build radial grid
    if (this->rgrid->NeedsRebuild(t))
        rgridUpdated = this->rgrid->Rebuild(t);

    updated = rgridUpdated;
    // The aligned pitch generator needs the extrema before building
    // the momentum grid, also when constructing a stand-alone FVM grid.
    if (rgridUpdated && exactTP)
        this->rgrid->RebuildJacobians();

    // Re-build momentum grids
    const len_t Nr = GetNr();
    for (len_t i = 0; i < Nr; i++) {
        if (this->momentumGrids[i]->NeedsRebuild(t, rgridUpdated))
            updated |= this->momentumGrids[i]->Rebuild(t, i, this->rgrid);
    }

    // Re-build jacobians
    if (updated) {
        if (rgridUpdated && exactTP)
            RebuildMomentumJacobians();
        else
            RebuildJacobians();
    }

    return updated;
}

/**
 * Rebuilds magnetic-field data and initializes 
 * flux surface and bounce average calculations.
 */
void Grid::RebuildJacobians(){ 
    this->rgrid->RebuildJacobians();
    RebuildMomentumJacobians();
}

void Grid::RebuildMomentumJacobians() {
    if (exactTP)
        RebuildTrappedPassingFaces();
    this->bounceAverager->Rebuild();
    RebuildBounceAveragedQuantities();
}

/**
 * At |xi0|=T the bounce time diverges. Cancel the factor u=|xi/xi0|
 * against the metric b/u before quadrature, where b=B/Bmin. Only the
 * indices at this radius are special on the common pitch grid.
 */
void Grid::RebuildTrappedPassingFaces() {
    // The aligned grid is shared by all radii. Only the part which
    // can be trapped needs mirrored intervals, even on a custom grid.
    if (radialTP) {
        const auto *mg = momentumGrids[0];
        const real_t *T = rgrid->GetXi0TrappedBoundary_fr();
        const real_t maxT = *max_element(T,T+GetNr()+1);
        positivePitch.resize(mg->GetNp2());
        for (len_t j=0; j<mg->GetNp2(); j++) {
            positivePitch[j] = j;
            const real_t xi = mg->GetP2(j);
            if (std::abs(xi) >= maxT)
                continue;
            const len_t m = GetMirroredPitchIndex(0,j);
            if (std::abs(xi+mg->GetP2(m)) > 1e-12 ||
                std::abs(mg->GetDp2(j)-mg->GetDp2(m)) > 1e-12 || m==j)
                throw FVMException("Radial trapped-passing faces require mirrored pitch intervals near xi0=%g.",xi);
            if (xi < 0)
                positivePitch[j] = m;
        }
    }

    tp.assign(GetNr(), {});
    for (len_t ir=0; ir<GetNr(); ir++) {
        const real_t T = rgrid->GetXi0TrappedBoundary(ir);
        if (!T)
            continue;

        auto &face = tp[ir];
        const real_t *x = momentumGrids[ir]->GetP2_f();
        const len_t n = GetNp2(ir);
        face.minus = lower_bound(x,x+n,-T)-x;
        face.plus = lower_bound(x,x+n,T)-x;
        if (!face.minus || face.plus>=n || x[face.minus]!=-T || x[face.plus]!=T)
            throw FVMException("Grid: Missing trapped-passing face at |xi0|=%.16e.",T);

        struct Params { real_t T, ratio; bool synch; };
        Params params = {T, rgrid->GetBmin(ir)/rgrid->GetBmax(ir), false};
        auto integrand = [](real_t b, real_t, real_t, void *par) {
            const auto *p = static_cast<Params*>(par);
            const real_t u = sqrt(max(real_t(0),1-b*p->ratio))/p->T;
            return p->synch ? b*b*b*u : u;
        };
        const real_t K = 2*M_PI*GetVpVol(ir);
        face.xi = K*rgrid->GetFSA_B(ir);
        face.xi2OverB = K*rgrid->CalculateFluxSurfaceAverage(ir, FLUXGRIDTYPE_DISTRIBUTION, integrand, &params);
        params.synch = true;
        face.xi2B2 = K*rgrid->CalculateFluxSurfaceAverage(ir, FLUXGRIDTYPE_DISTRIBUTION, integrand, &params);
    }
}

/**
 * The kinetic terms and their coefficient derivatives use the same moment.
 * On regular faces the product with V' is well defined.
 */
real_t Grid::PitchFluxMoment(len_t ir, len_t i, len_t j, pitch_moment moment) const {
    if (IsTrappedPassingFace(ir,j)) {
        const auto &face = tp[ir];
        const real_t p = momentumGrids[ir]->GetP1(i);
        return p*p*(moment==PITCH_XI ? face.xi :
            (moment==PITCH_XI2_OVER_B ? face.xi2OverB : face.xi2B2));
    }
    const len_t k = j*GetNp1(ir)+i;
    const real_t avg = moment==PITCH_XI ? BA_xi_f2[ir][k] :
        (moment==PITCH_XI2_OVER_B ? BA_xi2OverB_f2[ir][k] : BA_xi2B2_f2[ir][k]);
    return exactTP ? Vp_f2[ir][k]*avg : avg;
}

/**
 * Calculates and stores bounce averaged quantities.
 */
void Grid::RebuildBounceAveragedQuantities(){
 real_t 
    **BA_xi_fr,
    **BA_xi_f1,
    **BA_xi_f2, 
    **BA_xi2OverB_f1, 
    **BA_xi2OverB_f2,
    **BA_B3_f1,
    **BA_B3_f2,
    **BA_xi2B2_f1,
    **BA_xi2B2_f2;
    
    bool isPXiGrid = true;
    if(isPXiGrid){
        SetBounceAveragePXi(BA_xi_fr,       FLUXGRIDTYPE_RADIAL, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAveragePXi(BA_xi_f1,       FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAveragePXi(BA_xi_f2,       FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAveragePXi(BA_xi2OverB_f1, FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI_SQUARED_OVER_B, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_OVER_B);
        SetBounceAveragePXi(BA_xi2OverB_f2, FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI_SQUARED_OVER_B, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_OVER_B);
        SetBounceAveragePXi(BA_B3_f1,       FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_B_CUBED, nullptr, RadialGrid::BA_PARAM_B_CUBED);
        SetBounceAveragePXi(BA_B3_f2,       FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_B_CUBED, nullptr, RadialGrid::BA_PARAM_B_CUBED);
        SetBounceAveragePXi(BA_xi2B2_f1,    FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI_SQUARED_B_SQUARED, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_B_SQUARED);
        SetBounceAveragePXi(BA_xi2B2_f2,    FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI_SQUARED_B_SQUARED, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_B_SQUARED);
    } else {
        SetBounceAverage(BA_xi_fr,       FLUXGRIDTYPE_RADIAL, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAverage(BA_xi_f1,       FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAverage(BA_xi_f2,       FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI, nullptr, RadialGrid::BA_PARAM_XI);
        SetBounceAverage(BA_xi2OverB_f1, FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI_SQUARED_OVER_B, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_OVER_B);
        SetBounceAverage(BA_xi2OverB_f2, FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI_SQUARED_OVER_B, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_OVER_B);
        SetBounceAverage(BA_B3_f1,       FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_B_CUBED, nullptr, RadialGrid::BA_PARAM_B_CUBED);
        SetBounceAverage(BA_B3_f2,       FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_B_CUBED, nullptr, RadialGrid::BA_PARAM_B_CUBED);
        SetBounceAverage(BA_xi2B2_f1,    FLUXGRIDTYPE_P1, RadialGrid::BA_FUNC_XI_SQUARED_B_SQUARED, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_B_SQUARED);
        SetBounceAverage(BA_xi2B2_f2,    FLUXGRIDTYPE_P2, RadialGrid::BA_FUNC_XI_SQUARED_B_SQUARED, nullptr, RadialGrid::BA_PARAM_XI_SQUARED_B_SQUARED);
    }
    InitializeBAvg(BA_xi_fr,BA_xi_f1,BA_xi_f2,BA_xi2OverB_f1, BA_xi2OverB_f2,BA_B3_f1,BA_B3_f2,
        BA_xi2B2_f1,BA_xi2B2_f2);

    CalculateAvalancheDeltaHat();

}

/**
 * Calculate bounce average
 */
real_t Grid::CalculateBounceAverage(len_t ir, len_t i, len_t j, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *Flist){
    return bounceAverager->CalculateBounceAverage(ir,i,j,fluxGridType,F,par,Flist);
}


/**
 * Calculate flux surface average
 */
real_t Grid::CalculateFluxSurfaceAverage(len_t ir, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,void*), void *par, const int_t *Flist){
    return rgrid->CalculateFluxSurfaceAverage(ir,fluxGridType,F,par,Flist);
}

/**
 * Helper method to set one bounce averaged coefficient on the entire grid
 */
void Grid::SetBounceAverage(real_t **&BA_quantity, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *Flist){
    len_t nr = GetNr() + (fluxGridType==FLUXGRIDTYPE_RADIAL);
    len_t np1, np2;
    BA_quantity = new real_t*[nr];
    for(len_t ir=0; ir<nr; ir++){
        MomentumGrid *mg = momentumGrids[ir];
        np1 = mg->GetNp1() + (fluxGridType==FLUXGRIDTYPE_P1);
        np2 = mg->GetNp2() + (fluxGridType==FLUXGRIDTYPE_P2);
        bool pIsZero; // set to 1 if p(0,0)=0 since metric is singular
        if(fluxGridType==FLUXGRIDTYPE_P1)
            pIsZero = (mg->GetP_f1(0,0)==0);
        else if(fluxGridType==FLUXGRIDTYPE_P2)
            pIsZero = (mg->GetP_f2(0,0)==0);
        else 
            pIsZero = (mg->GetP(0,0)==0);

        BA_quantity[ir] = new real_t[np1*np2];
        for(len_t j=0;j<np2;j++){
            if(pIsZero){
                real_t xi0;
                if(fluxGridType==FLUXGRIDTYPE_P1)
                    xi0 = mg->GetXi0_f1(0,j);
                else if(fluxGridType==FLUXGRIDTYPE_P2)
                    xi0 = mg->GetXi0_f2(0,j);
                else 
                    xi0 = mg->GetXi0(0,j);
                BA_quantity[ir][j*np1] = this->rgrid->CalculatePXiBounceAverageAtP(ir,xi0,fluxGridType,F,par,Flist);
            } 
            for(len_t i=pIsZero;i<np1;i++)
                BA_quantity[ir][j*np1+i] = CalculateBounceAverage(ir,i,j,fluxGridType,F,par,Flist);
        }
    }    
}
/**
 * Optimized helper method to set one bounce averaged coefficient on the entire grid,
 * assuming that the grid uses p-xi coordinates and the bounce average is independent
 * of p
 */
void Grid::SetBounceAveragePXi(real_t **&BA_quantity, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *Flist){
    len_t nr = GetNr() + (fluxGridType==FLUXGRIDTYPE_RADIAL);
    len_t np1, np2;
    // XXX: assumes same momentumgrid at all radii
    MomentumGrid *mg = momentumGrids[0];
    np1 = mg->GetNp1() + (fluxGridType==FLUXGRIDTYPE_P1);
    np2 = mg->GetNp2() + (fluxGridType==FLUXGRIDTYPE_P2);
    BA_quantity = new real_t*[nr];
    for(len_t ir=0; ir<nr; ir++){
//        bool pIsZero = false; // set to 1 if p(0)=0 since metric is singular
//        if(fluxGridType==FLUXGRIDTYPE_P1)
//            pIsZero = (mg->GetP1_f(0)==0);

        BA_quantity[ir] = new real_t[np1*np2];
        for(len_t j=0;j<np2;j++){
            /*
            if(pIsZero){
                real_t xi0;
                if(fluxGridType==FLUXGRIDTYPE_P2)
                    xi0 = mg->GetP2_f(j);
                else 
                    xi0 = mg->GetP2(j);
                BA_quantity[ir][j*np1] = this->rgrid->CalculatePXiBounceAverageAtP(ir,xi0,fluxGridType,F,Flist);
            } 
            */
            real_t BA = CalculateBounceAverage(ir,0,j,fluxGridType,F,par,Flist);
            for(len_t i=0;i<np1;i++)
                BA_quantity[ir][j*np1+i] = BA;
        }
    }    
}

/**
 * Evaluates and stores the bounce- and cell averaged delta function 
 * that appears in the Rosenbluth-Putvinski avalanche source.
 * See documentation in doc/notes/theory for more details.
 */
void Grid::CalculateAvalancheDeltaHat(){
    if(avalancheDeltaHat != nullptr){
        for(len_t ir=0; ir<GetNr(); ir++){
            delete [] avalancheDeltaHat[ir];
            delete [] avalancheDeltaHatNegativePitch[ir];
        }
        delete [] avalancheDeltaHat;
        delete [] avalancheDeltaHatNegativePitch;
    }

    avalancheDeltaHat = new real_t*[GetNr()];
    avalancheDeltaHatNegativePitch = new real_t*[GetNr()];

    for(len_t ir=0; ir<GetNr(); ir++){
        MomentumGrid *mg = momentumGrids[ir];
        real_t VpVol = GetVpVol(ir);
        len_t np1 = GetNp1(ir);
        len_t np2 = GetNp2(ir);
        avalancheDeltaHat[ir] = new real_t[np1*np2];        
        avalancheDeltaHatNegativePitch[ir] = new real_t[np1*np2]; 
        for(len_t i=0; i<np1*np2; i++){
            avalancheDeltaHat[ir][i] = 0;
            avalancheDeltaHatNegativePitch[ir][i] = 0;
        }  
        for(len_t i=0; i<np1; i++)
            for(len_t j=0; j<np2; j++){
                real_t p = mg->GetP1(i);
                real_t xi_l = mg->GetP2_f(j);
                real_t xi_u = mg->GetP2_f(j+1);

                len_t j_tmp=j;
                // if negative-pitch trapped boundary, find index containing 
                // mirrored (-xi) cell to which we instead add the contribution
                if(IsNegativePitchTrappedIgnorableCell(ir,j))
                    while(mg->GetP2_f(j_tmp+1)<=-mg->GetP2(j) && j_tmp<np2)
                        j_tmp++;    

                // normalize contribution with dxi in new cell
                real_t fac = mg->GetDp2(j)/mg->GetDp2(j_tmp);
                real_t Vp = this->Vp[ir][j_tmp*np1+i];
                avalancheDeltaHat[ir][j_tmp*np1+i] += fac*rgrid->GetFluxSurfaceAverager()->EvaluateAvalancheDeltaHat(ir,p,xi_l,xi_u,Vp, VpVol);
                avalancheDeltaHatNegativePitch[ir][j_tmp*np1+i] += fac*rgrid->GetFluxSurfaceAverager()->EvaluateAvalancheDeltaHat(ir,p,xi_l,xi_u,Vp, VpVol,-1);
            }        
    }

}

/**
 * Set bounce averages
 */
void Grid::InitializeBAvg(
            real_t **xiAvg_fr, real_t **xiAvg_f1, real_t **xiAvg_f2,
            real_t **xi2B2Avg_f1, real_t **xi2B2Avg_f2,
            real_t **B3_f1, real_t **B3_f2,
            real_t **xi2B2_f1, real_t **xi2B2_f2)
{
    DeallocateBAvg();
    this->BA_xi_fr        = xiAvg_fr;
    this->BA_xi_f1        = xiAvg_f1;
    this->BA_xi_f2        = xiAvg_f2;
    this->BA_xi2OverB_f1  = xi2B2Avg_f1;
    this->BA_xi2OverB_f2  = xi2B2Avg_f2;
    this->BA_B3_f1        = B3_f1;
    this->BA_B3_f2        = B3_f2;
    this->BA_xi2B2_f1     = xi2B2_f1;
    this->BA_xi2B2_f2     = xi2B2_f2;
}

/**
 * Deallocate bounce averages
 */
void Grid::DeallocateBAvg(){
    if (this->BA_xi_f1 == nullptr)
        return;
    
    for (len_t i = 0; i < GetNr(); i++) {
        delete [] this->BA_xi_f1[i];
        delete [] this->BA_xi_f2[i];
        delete [] this->BA_xi2OverB_f1[i];
        delete [] this->BA_xi2OverB_f2[i];
        delete [] this->BA_B3_f1[i];
        delete [] this->BA_B3_f2[i];
        delete [] this->BA_xi2B2_f1[i];
        delete [] this->BA_xi2B2_f2[i];
    }
    for(len_t i=0; i < GetNr()+1; i++)
        delete [] this->BA_xi_fr[i];
        
    delete [] this->BA_xi_fr;
    delete [] this->BA_xi_f1;
    delete [] this->BA_xi_f2;
	delete [] this->BA_xi2OverB_f1;
	delete [] this->BA_xi2OverB_f2;
    delete [] this->BA_BOverBOverXi_f1;
    delete [] this->BA_BOverBOverXi_f2;
    delete [] this->BA_B3_f1;
    delete [] this->BA_B3_f2;
    delete [] this->BA_xi2B2_f1;
    delete [] this->BA_xi2B2_f2;
}


/**
 * Set data for isTrapped and poloidal-angle bounce points 
 */
void Grid::SetBounceParameters(bool **isTrapped, bool **isTrapped_fr, 
            bool **isTrapped_f1, bool **isTrapped_f2, 
            real_t **theta_b1, real_t **theta_b1_fr, real_t **theta_b1_f1, real_t **theta_b1_f2, 
            real_t **theta_b2, real_t **theta_b2_fr, real_t **theta_b2_f1, real_t **theta_b2_f2 )
{
    DeallocateBounceParameters();
    this->isTrapped    = isTrapped;
    this->isTrapped_fr = isTrapped_fr;
    this->isTrapped_f1 = isTrapped_f1;
    this->isTrapped_f2 = isTrapped_f2;

    this->theta_b1    = theta_b1;
    this->theta_b1_fr = theta_b1_fr;
    this->theta_b1_f1 = theta_b1_f1;
    this->theta_b1_f2 = theta_b1_f2;

    this->theta_b2    = theta_b2;
    this->theta_b2_fr = theta_b2_fr;
    this->theta_b2_f1 = theta_b2_f1;
    this->theta_b2_f2 = theta_b2_f2;
}
/**
 * Deallocator
 */
void Grid::DeallocateBounceParameters(){
    if(isTrapped==nullptr)
        return;
    for(len_t ir=0; ir<GetNr(); ir++){
        delete [] isTrapped[ir];
        delete [] isTrapped_f1[ir];
        delete [] isTrapped_f2[ir];
        delete [] theta_b1[ir];
        delete [] theta_b1_f1[ir];
        delete [] theta_b1_f2[ir];
        delete [] theta_b2[ir];
        delete [] theta_b2_f1[ir];
        delete [] theta_b2_f2[ir];
    }
    for(len_t ir=0; ir<GetNr()+1; ir++){
        delete [] isTrapped_fr[ir];
        delete [] theta_b1_fr[ir];
        delete [] theta_b2_fr[ir];
    }
    delete [] isTrapped;
    delete [] isTrapped_fr;
    delete [] isTrapped_f1;
    delete [] isTrapped_f2;
    delete [] theta_b1;
    delete [] theta_b1_fr;
    delete [] theta_b1_f1;
    delete [] theta_b1_f2;
    delete [] theta_b2;
    delete [] theta_b2_fr;
    delete [] theta_b2_f1;
    delete [] theta_b2_f2;
    
    
}

/**
 * Set bounce-averaged metric Vprime
 */
void Grid::SetVp(real_t **Vp, real_t **Vp_fr, real_t **Vp_f1, real_t **Vp_f2, real_t **VpOverP2AtZero){
    DeallocateVprime();
    this->Vp = Vp;
    this->Vp_fr = Vp_fr;
    this->Vp_f1 = Vp_f1;
    this->Vp_f2 = Vp_f2;
    this->VpOverP2AtZero = VpOverP2AtZero;
}

/**
 * Deallocator
 */
void Grid::DeallocateVprime() {
    if (this->Vp == nullptr)
        return;

    for (len_t i = 0; i < GetNr(); i++) {
        delete [] this->Vp_f2[i];
        delete [] this->Vp_f1[i];
        delete [] this->Vp[i];
        delete [] this->VpOverP2AtZero[i];
    }
    for (len_t i = 0; i < this->GetNr()+1; i++)
        delete [] this->Vp_fr[i];

    delete [] this->Vp_f2;
    delete [] this->Vp_f1;
    delete [] this->Vp_fr;
    delete [] this->Vp;
    
    delete [] this->VpOverP2AtZero;
}
