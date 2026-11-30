/**
 * Implementation of a general moment function
 * (such as the moment of a distribution function).
 */

#include "FVM/Equation/MomentQuantity.hpp"
#include "DREAM/Constants.hpp"
#include "DREAM/Settings/OptionConstants.hpp"

#include <algorithm>

using namespace DREAM::FVM;


/**
 * Constructor.
 */
MomentQuantity::MomentQuantity(
    Grid *momentGrid, Grid *fGrid, len_t momentId, len_t fId,
    UnknownQuantityHandler *u, real_t pThreshold, pThresholdMode pMode,
    xiIntegralMode xiMode
) : EquationTerm(momentGrid), fGrid(fGrid), momentId(momentId), 
    fId(fId), unknowns(u), pThreshold(pThreshold), pMode(pMode),
    xiMode(xiMode) {

    this->hasThreshold = (pThreshold!=0);
    id_Tcold = u->GetUnknownID(OptionConstants::UQTY_T_COLD);
    if(this->hasThreshold)
        AddUnknownForJacobian(u, id_Tcold);
    this->GridRebuilt();    
}

/**
 * Destructor.
 */
MomentQuantity::~MomentQuantity() {
    delete [] this->integrand;
    delete [] this->diffIntegrand;
}

/**
 * Rebuild allocates memory for the integrand and diffIntegrand
 * arrays whenever the grid has changed size.
 */
bool MomentQuantity::GridRebuilt() {
    bool rebuilt = this->EquationTerm::GridRebuilt();
    const len_t N = this->fGrid->GetNCells();
    if (this->nIntegrand != N) {
        this->nIntegrand = N;
        if(integrand != nullptr)
            delete [] integrand;
        this->integrand = new real_t[N];

        if(GetMaxNumberOfMultiplesJacobian())
            AllocateDiffIntegrand();

        return true;
    } else
        return rebuilt;   
}

void MomentQuantity::AllocateDiffIntegrand(){
    len_t nMultiples = GetMaxNumberOfMultiplesJacobian();
    if(nMultiples){
        if(diffIntegrand != nullptr)
            delete [] diffIntegrand;    
        const len_t N = this->fGrid->GetNCells();
        this->diffIntegrand = new real_t[nMultiples*N];
    }
}



namespace {
    // Vary the smooth gate width continuously between adjacent cell centres.
    // Extend the first and last widths as constants off-grid.
    real_t FindThresholdStep(real_t p0, MomentumGrid *mg, real_t *slope = nullptr) {
        const len_t np = mg->GetNp1();
        const real_t *p = mg->GetP1();
        const real_t *dp = mg->GetDp1();
        if (slope)
            *slope = 0;
        if (p0 <= p[0])
            return dp[0];
        if (p0 >= p[np-1])
            return dp[np-1];

        const len_t i = std::upper_bound(p, p+np, p0) - p - 1;
        const real_t spacing = p[i+1] - p[i];
        const real_t t = (p0 - p[i]) / spacing;
        const real_t widthChange = dp[i+1] - dp[i];
        if (slope)
            *slope = 6*t*(1-t)*widthChange / spacing;
        return dp[i] + t*t*(3-2*t)*widthChange;
    }
}

real_t MomentQuantity::ThresholdEnvelope(len_t ir, len_t i){
    if(!hasThreshold)
        return 1;
    else 
        return ThresholdEnvelope(i, pThreshold, pMode, fGrid->GetMomentumGrid(ir), unknowns->GetUnknownData(id_Tcold)[ir]);
}

/**
 * An envelope added to the integrand, which can be used to set thresholds
 * and integration limits, or more general modifications.
 * Modes:
 *  MC: assumes pThreshold was given in units of m*c
 *  THERMAL: assumes pThreshold was given in thermal electron momenta
 *  MIN: assumes pThreshold is a lower limit
 *  MAX: assumes pThreshold is an upper limit
 *  SMOOTH: changes the limit to a smooth tanh step, with a width of 
 *          smoothEnvelopeStepWidth grid points in each direction around pThreshold
 * 
 * XXX: Assumes p-xi grid
 */
real_t MomentQuantity::ThresholdEnvelope(len_t i, real_t pThreshold, pThresholdMode pMode, MomentumGrid *mg, real_t Tcold){
    const real_t 
        p   = mg->GetP1(i),
        p_u = mg->GetP1_f(i+1),
        p_l = mg->GetP1_f(i);
    
    // fracCellInRegion is 0 outside the region, 1 inside the 
    // region and the fraction of overlap dpOverlap/dp when
    // the cell straddles the region boundary. 
    switch(pMode){
        case P_THRESHOLD_MODE_MIN_MC:{
            real_t fracCellInRegion = 0;
            if(p_l>=pThreshold)
                fracCellInRegion=1;
            else if(p_u>=pThreshold)
                fracCellInRegion = (p_u-pThreshold)/(p_u-p_l);
            return fracCellInRegion;
        }
        case P_THRESHOLD_MODE_MIN_THERMAL:{
            const real_t p0 = pThreshold * sqrt(2*Tcold/Constants::mc2inEV);
            return std::clamp((p_u-p0)/(p_u-p_l), real_t(0), real_t(1));
        }
        case P_THRESHOLD_MODE_MIN_THERMAL_SMOOTH:{
            real_t p0 = pThreshold * sqrt(2*Tcold/Constants::mc2inEV);
            real_t dp = FindThresholdStep(p0, mg);
            real_t x = (p-p0)/(smoothEnvelopeStepWidth*dp);
            real_t thx = std::tanh(x);
            return .5*( 1 + thx );
        }
        case P_THRESHOLD_MODE_MAX_MC:{
            real_t fracCellInRegion = 0;
            if(p_u<=pThreshold)
                fracCellInRegion=1;
            else if(p_l<pThreshold)
                fracCellInRegion = (pThreshold-p_l)/(p_u-p_l);
            return fracCellInRegion;
        }
        case P_THRESHOLD_MODE_MAX_THERMAL:{
            const real_t p0 = pThreshold * sqrt(2*Tcold/Constants::mc2inEV);
            return 1-std::clamp((p_u-p0)/(p_u-p_l), real_t(0), real_t(1));
        }
        case P_THRESHOLD_MODE_MAX_THERMAL_SMOOTH:{
            real_t p0 = pThreshold * sqrt(2*Tcold/Constants::mc2inEV);
            real_t dp = FindThresholdStep(p0, mg);
            real_t x = (p-p0)/(smoothEnvelopeStepWidth*dp);
            real_t thx = std::tanh(-x);
            return .5*( 1 + thx );
        }
        default:
            throw FVM::FVMException("MomentQuantity: Unrecognized p threshold mode.");
            return 0;
    }
}

/**
 * Differentiate the thermal momentum gate with respect to local Tcold.
 * At a sharp face use the one-sided slope approached from lower momentum.
 */
real_t MomentQuantity::DiffThresholdEnvelope(len_t ir, len_t i) {
    if (!hasThreshold || !HasMovingThreshold())
        return 0;

    MomentumGrid *mg = fGrid->GetMomentumGrid(ir);
    const real_t Tcold = unknowns->GetUnknownData(id_Tcold)[ir];
    if (Tcold <= 0)
        return 0;
    const real_t p0 = pThreshold * sqrt(2*Tcold/Constants::mc2inEV);
    const real_t dp0dT = p0/(2*Tcold);
    const real_t sign = (pMode == P_THRESHOLD_MODE_MAX_THERMAL
        || pMode == P_THRESHOLD_MODE_MAX_THERMAL_SMOOTH) ? 1 : -1;

    if (pMode == P_THRESHOLD_MODE_MIN_THERMAL || pMode == P_THRESHOLD_MODE_MAX_THERMAL) {
        const real_t lower = mg->GetP1_f(i), upper = mg->GetP1_f(i+1);
        return (lower < p0 && p0 <= upper) ? sign*dp0dT/(upper-lower) : 0;
    }

    real_t widthSlope;
    const real_t dp = FindThresholdStep(p0, mg, &widthSlope);
    const real_t x = (mg->GetP1(i)-p0)/(smoothEnvelopeStepWidth*dp);
    const real_t tanhX = std::tanh(x);
    return sign*dp0dT*(1-tanhX*tanhX)*(1+smoothEnvelopeStepWidth*x*widthSlope)
        / (2*smoothEnvelopeStepWidth*dp);
}

bool MomentQuantity::HasMovingThreshold() const {
    return hasThreshold && pMode != P_THRESHOLD_MODE_MIN_MC && pMode != P_THRESHOLD_MODE_MAX_MC;
}

/**
 * Set the jacobian elements for this term.
 *
 * derivId: Unknown ID of derivative with respect to which differentiation
 *          should be done.
 * unknId:  ID of the unknown to differentiate.
 * jac:     Jacobian matrix to set elements of.
 * x:       Value of the unknown quantity.
 */
bool MomentQuantity::SetJacobianBlock(
    const len_t unknId, const len_t derivId, Matrix *jac, const real_t *f
) {
    bool contributes = (derivId == unknId);
    if (derivId == unknId)
        this->SetMatrixElements(jac,nullptr);

    len_t nMultiples;
    if(!HasJacobianContribution(derivId, &nMultiples))
        return contributes;

    // Add off-diagonal contributions from fluid quantities
    ResetDiffIntegrand();
    SetDiffIntegrand(derivId);
    const bool differentiateEnvelope = derivId == id_Tcold;
    
    len_t offset_n = 0;
    #define DIFF_ENVELOPE (differentiateEnvelope ? DiffThresholdEnvelope(ir,i) : 0)
    #define X(ID,V) \
        VAL += (V)*f[offset+(ID)]*(envelope*diffIntegrand[offset_n + offset + (ID)] \
            + diffEnvelope*integrand[offset+(ID)]);
    #define ApplyX(IR) \
        IND = (IR) + n*nr; \
        jac->SetRow((IR), 1, &IND, &VAL); \
        VAL = 0;
    PetscInt IND;
    PetscScalar VAL = 0;
    for(len_t n=0; n<nMultiples;n++){
        #include "MomentQuantity.setel.cpp"
        offset_n += offset; 
    }
    #undef ApplyX
    #undef X
    #undef DIFF_ENVELOPE

    return true;
}

/**
 * Set the elements of the linear operator matrix corresponding to
 * this operator.
 *
 * mat: Linear operator matrix to set elements of.
 * rhs: Equation right-hand-side.
 */
void MomentQuantity::SetMatrixElements(Matrix *mat, real_t*) {
    #define X(ID,V) \
        IND_ARR[N_IND] = offset + (ID); \
        VAL_ARR[N_IND]= (V) * envelope * integrand[offset + (ID)]; \
        N_IND++; 
    #define ApplyX(IR) \
        mat->SetRow((IR),N_IND,IND_ARR, VAL_ARR); \
        N_IND = 0;
    len_t N_IND = 0;
    const len_t SIZE = GetNumberOfNonZerosPerRow();
    PetscInt *IND_ARR = new PetscInt[SIZE];
    PetscScalar *VAL_ARR = new PetscScalar[SIZE];
    #   include "MomentQuantity.setel.cpp"
    delete [] IND_ARR;
    delete [] VAL_ARR;
    #undef ApplyX
    #undef X
}

/**
 * Set the elements of the function vector 'F' in the non-linear
 * solver.
 *
 * vec: Vector to set elements of.
 * f:   Current value of the unknown quantity for which to evaluate
 *      this operator.
 */
void MomentQuantity::SetVectorElements(real_t *vec, const real_t *f) {
    #define X(ID,V) vec[ir] += f[offset+(ID)] * integrand[offset+(ID)] * envelope * (V);
    #define ApplyX(IR) {}; // do nothing
    #   include "MomentQuantity.setel.cpp"
    #undef ApplyX
    #undef X
}

