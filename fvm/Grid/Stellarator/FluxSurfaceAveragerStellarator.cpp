/**
 * Implementation of the FluxSurfaceAveragerStellarator class which 
 * handles everything needed to carry out flux surface 
 * averages in DREAM. 
 * 
 * It is initialized (or refreshed) with Rebuild(), which should
 * be called after RadialGridGeneratorStellarator has called 
 * SetReferenceMagneticFieldData(...).
 */

#include "FVM/Grid/Stellarator/FluxSurfaceAveragerStellarator.hpp"
#include "gsl/gsl_errno.h"
#include <limits>
using namespace std;
using namespace DREAM::FVM;

namespace {
    // x^n for integer n
    real_t IntPow(real_t x, int_t n){
        real_t r = 1;
        for(int_t k=0; k<std::abs(n); k++)
            r *= x;
        return (n >= 0) ? r : 1/r;
    }

    // 8-point Gauss-Legendre rule on [-1,1], used for the bounce integrals
    const len_t GL_N = 8;
    const real_t GL_x[GL_N] = {
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
         0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
    };
    const real_t GL_w[GL_N] = {
         0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620,
         0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763
    };
}


/**
 * Constructor.
 */
FluxSurfaceAveragerStellarator::FluxSurfaceAveragerStellarator(
    RadialGridStellarator *g, RadialGridGeneratorStellarator *rgg, len_t nfp, len_t ntheta_interp, len_t nphi_interp, 
    interp_method i_method, quadrature_method q_method
) : FluxSurfaceAverager(g, rgg, false, ntheta_interp), 
    rGrid(g), gridGenerator(rgg), nfp(nfp), 
    nphi_interp(nphi_interp) {
    const gsl_interp_type *interpolationMethod;
    switch(i_method){
        case INTERP_LINEAR:
            interpolationMethod = gsl_interp_linear;
            break;
        case INTERP_STEFFEN:{
            if(ntheta_interp>2)
                interpolationMethod = gsl_interp_steffen;
            else
                interpolationMethod = gsl_interp_linear;
            break;
        }
        default:
            throw FVMException("Interpolation method '%d' not supported by FluxSurfaceAveragerStellarator.", i_method);
    }

    InitializeQuadrature(q_method);

    BOverBmin   = new FluxSurfaceQuantity(rGrid, [rgg,g](len_t ir, real_t theta, real_t phi){return rgg->BAtThetaPhi(ir,theta, phi)/g->GetBmin(ir);},            [rgg,g](len_t ir, real_t theta, real_t phi){return rgg->BAtThetaPhi_f(ir,theta, phi)/g->GetBmin_f(ir);}, interpolationMethod);
    Jacobian    = new FluxSurfaceQuantity(rGrid, [rgg](len_t ir, real_t theta, real_t phi){return rgg->JacobianAtThetaPhi(ir,theta, phi);},            [rgg](len_t ir, real_t theta, real_t phi){return rgg->JacobianAtThetaPhi_f(ir,theta, phi);}, interpolationMethod);
    BdotGradphi = new FluxSurfaceQuantity(rGrid, [rgg](len_t ir, real_t theta, real_t phi){return rgg->BdotGradphiAtThetaPhi(ir,theta, phi);},            [rgg](len_t ir, real_t theta, real_t phi){return rgg->BdotGradphiAtThetaPhi_f(ir,theta, phi);}, interpolationMethod);
    gttOverJ2   = new FluxSurfaceQuantity(rGrid, [rgg](len_t ir, real_t theta, real_t phi){return rgg->gttAtThetaPhi(ir,theta, phi);},            [rgg](len_t ir, real_t theta, real_t phi){return rgg->gttAtThetaPhi_f(ir,theta, phi);}, interpolationMethod);
    gtpOverJ2   = new FluxSurfaceQuantity(rGrid, [rgg](len_t ir, real_t theta, real_t phi){return rgg->gtpAtThetaPhi(ir,theta, phi);},            [rgg](len_t ir, real_t theta, real_t phi){return rgg->gtpAtThetaPhi_f(ir,theta, phi);}, interpolationMethod);
    ROverR0     = new FluxSurfaceQuantity(rGrid, [rgg](len_t, real_t){return 1.;},            [rgg](len_t, real_t){return 1.;}, interpolationMethod);
    NablaR2     = new FluxSurfaceQuantity(rGrid, [rgg](len_t, real_t){return 1.;},            [rgg](len_t, real_t){return 1.;}, interpolationMethod);

    // TODO, if we add bounce-averaging for stellarators
    // Use the Brent algorithm for root finding in determining the theta bounce points
    //const gsl_root_fsolver_type *GSL_rootsolver_type = gsl_root_fsolver_brent;
    //gsl_fsolver = gsl_root_fsolver_alloc (GSL_rootsolver_type);
    //qaws_table = gsl_integration_qaws_table_alloc(-0.5, -0.5, 0, 0);
}

/**
 * Destructor
 */
FluxSurfaceAveragerStellarator::~FluxSurfaceAveragerStellarator(){
    // TODO, if we add bounce-averaging for stellarators
    //gsl_root_fsolver_free(gsl_fsolver);

    DeallocateQuadrature();
    delete BdotGradphi;
    delete gttOverJ2;
    delete gtpOverJ2;
}


/**
 * (Re-)Initializes everyting required to perform flux surface averages.
 * Should be called after SetReferenceMagneticFieldData(...).
 */
void FluxSurfaceAveragerStellarator::Rebuild(){
    this->nr = rGrid->GetNr();

    bounceMeasure.clear();
    bounceMeasure_f.clear();

    // if using fixed quadrature, store all quantities on the theta grid
    if(!integrateAdaptive){
        BOverBmin->InterpolateMagneticDataToThetaPhi(theta, ntheta_interp, phi, nphi_interp);
        Jacobian->InterpolateMagneticDataToThetaPhi(theta, ntheta_interp, phi, nphi_interp);
        BdotGradphi->InterpolateMagneticDataToThetaPhi(theta, ntheta_interp, phi, nphi_interp);
        gttOverJ2->InterpolateMagneticDataToThetaPhi(theta, ntheta_interp, phi, nphi_interp);
        gtpOverJ2->InterpolateMagneticDataToThetaPhi(theta, ntheta_interp, phi, nphi_interp);
        ROverR0->InterpolateMagneticDataToTheta(theta, ntheta_interp);
        NablaR2->InterpolateMagneticDataToTheta(theta, ntheta_interp);
    }

    // Calculate flux-surface averaged Jacobian and hand over to RadialGridStellarator.
    real_t *VpVol   = new real_t[nr];
    real_t *VpVol_f = new real_t[nr+1];    
    for(len_t ir=0; ir<nr;  ir++) 
        VpVol[ir]   = EvaluateFluxSurfaceIntegral(ir, FLUXGRIDTYPE_DISTRIBUTION, RadialGridStellarator::FSA_FUNC_UNITY, nullptr, RadialGridStellarator::FSA_PARAM_UNITY);
    for(len_t ir=0; ir<=nr; ir++)
        VpVol_f[ir] = EvaluateFluxSurfaceIntegral(ir, FLUXGRIDTYPE_RADIAL, RadialGridStellarator::FSA_FUNC_UNITY, nullptr, RadialGridStellarator::FSA_PARAM_UNITY);
    
    rGrid->SetVpVol(VpVol,VpVol_f);
}

/**
 *  Evaluates the flux surface average <F> of a function F = F(B/Bmin, |B \cdot \nabla\varphi|, g_{\theta\theta}/J^2, g_{\theta\theta}/J^2) on radial grid point ir. 
 */
real_t FluxSurfaceAveragerStellarator::CalculateFluxSurfaceAverage(len_t ir, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    real_t VpVol = GetVpVol(ir,fluxGridType);

    // treat singular point r=0 separately where orbit parameters are constant 
    if(VpVol == 0) 
        return F(1,1,1,1,par); 

    // otherwise use regular method
    return EvaluateFluxSurfaceIntegral(ir,fluxGridType, F, par, F_list) / VpVol;
}

/**
 * The function returns the integrand of the flux surface integral at theta and phi,
 * and is used with the adaptive quadrature
 */
struct FluxSurfaceIntegralParamsThetaPhi {
    real_t(*Function)(real_t,real_t,real_t,real_t,void*); void *FSApar; const int_t *F_list; len_t ir; real_t Bmin; real_t phi;
    FluxSurfaceAveragerStellarator *FSA; fluxGridType fgType;
};
real_t FluxSurfaceAveragerStellarator::FluxSurfaceIntegralFunctionThetaPhi(real_t theta, void *p){
    struct FluxSurfaceIntegralParamsThetaPhi *params = (struct FluxSurfaceIntegralParamsThetaPhi *) p;
    len_t ir = params->ir;
    fluxGridType fluxGridType = params->fgType;
    real_t Bmin = params->Bmin;
    real_t phi = params->phi;

    real_t B,Jacobian,BdotGradphi,gttOverJ2,gtpOverJ2;
    params->FSA->GeometricQuantitiesAtThetaPhi(ir,theta,phi,B,Jacobian,BdotGradphi,gttOverJ2,gtpOverJ2,fluxGridType);
    real_t BOverBmin=1;
    if(Bmin != 0)
        BOverBmin = B/Bmin;
    const int_t *Flist = params->F_list;
    real_t Function = (Flist!=nullptr) ?
        AssembleFSAFunc(BOverBmin, BdotGradphi, gttOverJ2, gtpOverJ2, Flist) 
        : params->Function(BOverBmin, BdotGradphi, gttOverJ2, gtpOverJ2, params->FSApar);  
    return Jacobian*Function;
}

/**
 * The function returns the integrand of the flux surface integral at phi integrated over theta,
 * and is used with the adaptive quadrature
 */
struct FluxSurfaceIntegralParamsPhi {
    real_t(*Function)(real_t,real_t,real_t,real_t,void*); void *FSApar; const int_t *F_list; len_t ir; real_t Bmin;
    FluxSurfaceAveragerStellarator *FSA; fluxGridType fgType;
};
real_t FluxSurfaceAveragerStellarator::FluxSurfaceIntegralFunctionPhi(real_t phi, void *p){
    real_t fluxSurfaceIntegral;
    gsl_function GSL_func; 
    struct FluxSurfaceIntegralParamsPhi *params_phi = (struct FluxSurfaceIntegralParamsPhi *) p;
    FluxSurfaceIntegralParamsThetaPhi params = {params_phi->Function, params_phi->FSApar, params_phi->F_list, params_phi->ir, params_phi->Bmin, phi, params_phi->FSA, params_phi->fgType}; 

    GSL_func.function = &(FluxSurfaceIntegralFunctionThetaPhi);
    GSL_func.params = &params;
    real_t epsabs = 0, epsrel = 1e-4, lim = params_phi->FSA->gsl_adaptive_theta->limit, error;
    gsl_integration_qag(&GSL_func, 0, params_phi->FSA->theta_max,epsabs,epsrel,lim,params_phi->FSA->QAG_KEY,params_phi->FSA->gsl_adaptive_theta,&fluxSurfaceIntegral, &error);
    
    return fluxSurfaceIntegral;
}

real_t FluxSurfaceAveragerStellarator::EvaluateFluxSurfaceIntegral(len_t ir, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    real_t fluxSurfaceIntegral = 0;

    // Calculate using fixed quadrature:
    if(!integrateAdaptive){
        const real_t *BOverBmin = this->BOverBmin->GetData(ir, fluxGridType);
        const real_t *Jacobian  = this->Jacobian->GetData(ir,fluxGridType);
        const real_t *BdotGradphi = this->BdotGradphi->GetData(ir, fluxGridType);
        const real_t *gttOverJ2   = this->gttOverJ2->GetData(ir, fluxGridType);
        const real_t *gtpOverJ2   = this->gtpOverJ2->GetData(ir, fluxGridType);

        bool hasFlist = (F_list!=nullptr);    
        for (len_t it = 0; it<ntheta_interp; it++)
            for (len_t ip = 0; ip<nphi_interp; ip++)
                fluxSurfaceIntegral += weights_phi[ip] * weights_theta[it] * Jacobian[it*nphi_interp+ip] 
                    * (hasFlist ? AssembleFSAFunc(BOverBmin[it*nphi_interp+ip], BdotGradphi[it*nphi_interp+ip], gttOverJ2[it*nphi_interp+ip], gtpOverJ2[it*nphi_interp+ip], F_list) 
                        : F(BOverBmin[it*nphi_interp+ip], BdotGradphi[it*nphi_interp+ip], gttOverJ2[it*nphi_interp+ip], gtpOverJ2[it*nphi_interp+ip], par));
    // or by using adaptive quadrature:
    } else {
        gsl_function GSL_func; 
        FluxSurfaceIntegralParamsPhi params = {F, par, F_list, ir, GetBmin(ir,fluxGridType), this, fluxGridType}; 
        GSL_func.function = &(FluxSurfaceIntegralFunctionPhi);
        GSL_func.params = &params;
        real_t epsabs = 0, epsrel = 1e-4, lim = gsl_adaptive_phi->limit, error;
        gsl_integration_qag(&GSL_func, 0, phi_max,epsabs,epsrel,lim,QAG_KEY,gsl_adaptive_phi,&fluxSurfaceIntegral, &error);

        if(this->nfp > 0)
            fluxSurfaceIntegral *= this->nfp;
    }
    return fluxSurfaceIntegral;
}


/**
 * Adapters from the axisymmetric FSA signature F(B/Bmin, R/R0, |nabla r|^2, par)
 * to the stellarator signature F(B/Bmin, B.grad(phi), g_tt/J^2, g_tp/J^2, par).
 *
 * R/R0 and |nabla r|^2 are not defined for the stellarator geometry, so they
 * are passed as NaN: a function that only depends on B/Bmin (such as
 * RadialGrid::FSA_FUNC_XI) is evaluated correctly, and one that depends on
 * the axisymmetric metric produces NaN rather than a silently wrong value.
 */
namespace {
    struct AxisymmetricFSAParams {
        real_t(*F)(real_t,real_t,real_t,void*);
        void *par;
    };
    real_t AxisymmetricFSAFunction(real_t BOverBmin, real_t, real_t, real_t, void *p){
        struct AxisymmetricFSAParams *params = (struct AxisymmetricFSAParams*)p;
        const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
        return params->F(BOverBmin, nan, nan, params->par);
    }

    /**
     * Convert an axisymmetric parametric representation {B, R/R0, |nabla r|^2, const}
     * to the stellarator one {B, B.grad(phi), g_tt/J^2, g_tp/J^2, const}.
     */
    void ConvertAxisymmetricFlist(const int_t *Flist, int_t *Flist_stell){
        if(Flist[1] != 0 || Flist[2] != 0)
            throw FVMException(
                "FluxSurfaceAveragerStellarator: flux surface averages depending on R/R0 or "
                "|nabla r|^2 are not defined for stellarator geometry."
            );
        Flist_stell[0] = Flist[0];
        Flist_stell[1] = 0;
        Flist_stell[2] = 0;
        Flist_stell[3] = 0;
        Flist_stell[4] = Flist[3];
    }
}

real_t FluxSurfaceAveragerStellarator::EvaluateFluxSurfaceIntegral(len_t ir, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    if(F_list != nullptr){
        int_t Flist_stell[5];
        ConvertAxisymmetricFlist(F_list, Flist_stell);
        return EvaluateFluxSurfaceIntegral(ir, fluxGridType, RadialGridStellarator::FSA_FUNC_UNITY /*(not used)*/, nullptr, Flist_stell);
    }
    struct AxisymmetricFSAParams params = {F, par};
    return EvaluateFluxSurfaceIntegral(ir, fluxGridType, &AxisymmetricFSAFunction, &params, nullptr);
}

real_t FluxSurfaceAveragerStellarator::CalculateFluxSurfaceAverage(len_t ir, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    if(F_list != nullptr){
        int_t Flist_stell[5];
        ConvertAxisymmetricFlist(F_list, Flist_stell);
        return CalculateFluxSurfaceAverage(ir, fluxGridType, RadialGridStellarator::FSA_FUNC_UNITY /*(not used)*/, nullptr, Flist_stell);
    }
    struct AxisymmetricFSAParams params = {F, par};
    return CalculateFluxSurfaceAverage(ir, fluxGridType, &AxisymmetricFSAFunction, &params, nullptr);
}



/**
 * Deallocate quadrature.
 */
void FluxSurfaceAveragerStellarator::DeallocateQuadrature(){
    // TODO, if we add bounce-averaging for stellarators
    //gsl_integration_workspace_free(gsl_adaptive);
    //gsl_integration_workspace_free(gsl_adaptive_outer);
    //gsl_integration_qaws_table_free(qaws_table);
    gsl_integration_workspace_free(gsl_adaptive_theta);
    gsl_integration_workspace_free(gsl_adaptive_phi);
    if(gsl_w_theta != nullptr)
        gsl_integration_fixed_free(gsl_w_theta);
    if(gsl_w_phi != nullptr)
        gsl_integration_fixed_free(gsl_w_phi);
}

/*
 * Sets quantities related to the quadrature rule used for 
 * evaluating the flux surface integrals. We use a quadrature
 *      integral( w(x, xmin, xmax)*F(x), xmin, xmax )
 *          = sum_i w_i F(x_i)
 * where theta is x_i, weights is w_i and quadratureWeightFunction 
 * is w(x, xmin, xmax).  ntheta_interp is the number of points i 
 * in the sum. The same quadrature is used on all radii.
 * Refer to GSL integration documentation for possible quadrature rules 
 * and corresponding weight functions:
 *      https://www.gnu.org/software/gsl/doc/html/integration.html
 */
void FluxSurfaceAveragerStellarator::InitializeQuadrature(quadrature_method q_method){
    // TODO, if we add bounce-averaging for stellarators
    //gsl_adaptive = gsl_integration_workspace_alloc(1000);
    //gsl_adaptive_outer = gsl_integration_workspace_alloc(1000);
    gsl_adaptive_theta = gsl_integration_workspace_alloc(1000);
    gsl_adaptive_phi   = gsl_integration_workspace_alloc(1000);
    std::function<real_t(real_t,real_t,real_t)>  QuadWeightFunction;
    theta_max = 2 * M_PI; 
    if(this->nfp > 0)
        phi_max = 2*M_PI / this->nfp;
    else 
        phi_max = 2 * M_PI;
    
    const gsl_integration_fixed_type *quadratureRule = nullptr;
    switch(q_method){
        case QUAD_FIXED_LEGENDRE:
            // Legendre quadrature is often best for smooth finite functions on a finite interval
            quadratureRule = gsl_integration_fixed_legendre;
            QuadWeightFunction = [](real_t /*x*/, real_t /*x_min*/, real_t /*x_max*/)
                                    {return 1;};
            break;
        case QUAD_FIXED_CHEBYSHEV:
            // Chebyshev quadrature may be better for integration along trapped orbits
            // where the metric takes the form of this weight function.
            quadratureRule = gsl_integration_fixed_chebyshev;
            QuadWeightFunction = [](real_t x, real_t x_min, real_t x_max)
                                    {return 1/sqrt((x_max-x)*(x-x_min) );};
            break;
        case QUAD_ADAPTIVE:
            integrateAdaptive = true;
            return;
        default:
            throw FVMException("Quadrature rule '%d' not supported by FluxSurfaceAveragerStellarator.", q_method);            
    }

    
    gsl_w_theta = gsl_integration_fixed_alloc(quadratureRule,ntheta_interp,0,theta_max,0,0);
    this->theta = gsl_w_theta->x;
    this->weights_theta = gsl_w_theta->weights;

    gsl_w_phi = gsl_integration_fixed_alloc(quadratureRule,nphi_interp,0,phi_max,0,0);
    this->phi = gsl_w_phi->x;
    this->weights_phi = gsl_w_phi->weights;

    // We divide the weights by the QuadWeightFunction to cast the
    // equation on the form required by the quadrature rule.
    for(len_t it=0; it<ntheta_interp; it++)
        weights_theta[it]/= QuadWeightFunction(theta[it],0,theta_max);
    for(len_t ip=0; ip<nphi_interp; ip++)
        weights_phi[ip]/= QuadWeightFunction(phi[ip],0,phi_max);

    // With nfp field periods we integrate phi over one period,
    // [0, 2*pi/nfp], and multiply the result by nfp.
    if(this->nfp > 0)
        for(len_t ip=0; ip<nphi_interp; ip++)
            weights_phi[ip] *= this->nfp;
}

/**
 * Returns the measure dA/db of flux surface ir binned in b = B/Bmin, with
 *   dA = J * (B.grad(phi))^c * (g_tt/J^2)^d * (g_tp/J^2)^e dtheta dphi,
 * where {c, d, e} = metricExponents. The surface is sampled on a uniform
 * (theta, phi) grid that is BOUNCE_SAMPLING_REFINEMENT times finer than the
 * flux-surface quadrature grid.
 */
const FluxSurfaceAveragerStellarator::BounceMeasure &FluxSurfaceAveragerStellarator::GetBounceMeasure(len_t ir, fluxGridType fluxGridType, const std::array<int_t,3> &metricExponents){
    const bool isRadial = (fluxGridType == FLUXGRIDTYPE_RADIAL);
    std::vector<BounceMeasure> &measures = isRadial ? bounceMeasure_f[metricExponents] : bounceMeasure[metricExponents];
    if(measures.empty())
        measures.resize(isRadial ? nr+1 : nr);
    BounceMeasure &m = measures.at(ir);
    if(!m.p.empty())
        return m;

    const real_t Bmin = (fluxGridType == FLUXGRIDTYPE_RADIAL) ? rGrid->GetBmin_f(ir) : rGrid->GetBmin(ir);
    const len_t NT = BOUNCE_SAMPLING_REFINEMENT*ntheta_interp;
    const len_t NP = BOUNCE_SAMPLING_REFINEMENT*nphi_interp;
    const len_t NB = (len_t)ceil(sqrt((real_t)(NT*NP)));
    const real_t periods = (nfp > 0) ? nfp : 1;
    const real_t dA = (2*M_PI/NT) * (phi_max/NP) * periods;

    std::vector<real_t> b(NT*NP), w(NT*NP);
    real_t bmin = std::numeric_limits<real_t>::infinity(), bmax = -bmin;
    for(len_t it=0; it<NT; it++)
        for(len_t ip=0; ip<NP; ip++){
            real_t theta = 2*M_PI*(it+0.5)/NT, phi = phi_max*(ip+0.5)/NP;
            len_t k = it*NP + ip;
            b[k] = BAtThetaPhi(ir, theta, phi, fluxGridType) / Bmin;
            w[k] = JacobianAtThetaPhi(ir, theta, phi, fluxGridType) * dA;
            if(metricExponents[0] != 0)
                w[k] *= IntPow(BdotGradphiAtThetaPhi(ir, theta, phi, fluxGridType), metricExponents[0]);
            if(metricExponents[1] != 0)
                w[k] *= IntPow(gttOverJ2AtThetaPhi(ir, theta, phi, fluxGridType), metricExponents[1]);
            if(metricExponents[2] != 0)
                w[k] *= IntPow(gtpOverJ2AtThetaPhi(ir, theta, phi, fluxGridType), metricExponents[2]);
            bmin = std::min(bmin, b[k]);
            bmax = std::max(bmax, b[k]);
        }

    // A surface with (numerically) constant B is stored as a single bin of zero width
    if((bmax - bmin) < 1e3*std::numeric_limits<real_t>::epsilon()*bmax){
        m.b0 = bmin;
        m.span = 0;
        m.p.assign(1, 0.0);
        for(len_t k=0; k<NT*NP; k++)
            m.p[0] += w[k];
        return m;
    }

    // Within each sample cell, b is taken to vary linearly with theta and phi, so
    // that its values are spread over the cell with a trapezoidal distribution
    // (the sum of two uniform distributions with half-widths A and C). The cell's
    // weight is deposited over the bins accordingly, which gives a smooth dA/db.
    m.b0 = bmin;
    m.span = bmax - bmin;
    m.p.assign(NB, 0.0);
    auto trapezoidCDF = [](real_t x, real_t A, real_t C) -> real_t {
        // CDF at x of U1+U2, U1 ~ uniform[-A,A], U2 ~ uniform[-C,C], A >= C >= 0
        if(x <= -(A+C)) return 0;
        if(x >= A+C) return 1;
        if(C <= 0) return (x+A)/(2*A);
        real_t ax = fabs(x), F;
        if(ax <= A-C)
            F = 0.5 + ax/(2*A);
        else
            F = 1 - (A+C-ax)*(A+C-ax)/(8*A*C);
        return (x >= 0) ? F : 1-F;
    };
    for(len_t it=0; it<NT; it++)
        for(len_t ip=0; ip<NP; ip++){
            len_t k = it*NP + ip;
            // half the variation of b across the cell in each direction (periodic differences)
            real_t A = 0.25*fabs(b[((it+1)%NT)*NP + ip] - b[((it+NT-1)%NT)*NP + ip]);
            real_t C = 0.25*fabs(b[it*NP + (ip+1)%NP] - b[it*NP + (ip+NP-1)%NP]);
            if(A < C) std::swap(A, C);
            real_t lo = std::max(b[k]-A-C, bmin), hi = std::min(b[k]+A+C, bmax);
            if(A <= 0 || hi - lo <= 0){
                len_t ib = m.Bin(b[k]);
                m.p[ib] += w[k];
                continue;
            }
            // renormalize the part of the distribution that lies inside [bmin, bmax]
            real_t F_lo = trapezoidCDF(lo-b[k], A, C), F_hi = trapezoidCDF(hi-b[k], A, C);
            real_t norm = F_hi - F_lo;
            len_t ib_lo = m.Bin(lo);
            len_t ib_hi = m.Bin(hi);
            real_t F_prev = F_lo;
            for(len_t ib=ib_lo; ib<=ib_hi; ib++){
                real_t edge = std::min(hi, m.Edge(ib+1));
                real_t F_edge = (ib == ib_hi) ? F_hi : trapezoidCDF(edge-b[k], A, C);
                m.p[ib] += w[k]*(F_edge - F_prev)/norm;
                F_prev = F_edge;
            }
        }
    // convert the area in each bin to dA/db
    for(len_t ib=0; ib<NB; ib++)
        m.p[ib] /= (m.Edge(ib+1) - m.Edge(ib));
    return m;
}

/**
 * Adapters from the axisymmetric bounce-average signature F(xi/xi0, B/Bmin, R/R0, |nabla r|^2, par)
 * to the stellarator signature F(xi/xi0, B/Bmin, B.grad(phi), g_tt/J^2, g_tp/J^2, par).
 *
 * R/R0 and |nabla r|^2 are not defined for the stellarator geometry, so they
 * are passed as NaN to functions, and parametric representations depending on
 * them throw.
 */
namespace {
    struct AxisymmetricBAParams {
        real_t(*F)(real_t,real_t,real_t,real_t,void*);
        void *par;
    };
    real_t AxisymmetricBAFunction(real_t xiOverXi0, real_t BOverBmin, real_t, real_t, real_t, void *p){
        struct AxisymmetricBAParams *params = (struct AxisymmetricBAParams*)p;
        const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
        return params->F(xiOverXi0, BOverBmin, nan, nan, params->par);
    }

    /**
     * Convert an axisymmetric parametric representation {xi, B, R/R0, |nabla r|^2, const}
     * to the stellarator one {xi, B, B.grad(phi), g_tt/J^2, g_tp/J^2, const}.
     */
    void ConvertAxisymmetricBAFlist(const int_t *Flist, int_t *Flist_stell){
        if(Flist[2] != 0 || Flist[3] != 0)
            throw FVMException(
                "FluxSurfaceAveragerStellarator: bounce integrals depending on R/R0 or "
                "|nabla r|^2 are not defined for stellarator geometry."
            );
        Flist_stell[0] = Flist[0];
        Flist_stell[1] = Flist[1];
        Flist_stell[2] = 0;
        Flist_stell[3] = 0;
        Flist_stell[4] = 0;
        Flist_stell[5] = Flist[4];
    }

    real_t BA_FUNC_UNITY_STELLARATOR(real_t, real_t, real_t, real_t, real_t, void*){ return 1; }
    const int_t BA_PARAM_UNITY_STELLARATOR[6] = {0,0,0,0,0,1};
}

real_t FluxSurfaceAveragerStellarator::EvaluatePXiBounceIntegralAtP(len_t ir, real_t xi0, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    if(F_list != nullptr){
        int_t Flist_stell[6];
        ConvertAxisymmetricBAFlist(F_list, Flist_stell);
        return EvaluatePXiBounceIntegralAtP(ir, xi0, fluxGridType, &BA_FUNC_UNITY_STELLARATOR /*(not used)*/, nullptr, Flist_stell);
    }
    struct AxisymmetricBAParams params = {F, par};
    return EvaluatePXiBounceIntegralAtP(ir, xi0, fluxGridType, &AxisymmetricBAFunction, &params, nullptr);
}

/**
 * Evaluates the bounce average of F at radial grid point ir and pitch xi0.
 */
real_t FluxSurfaceAveragerStellarator::CalculatePXiBounceAverageAtP(len_t ir, real_t xi0, fluxGridType fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,real_t,void*), void *par, const int_t *F_list){
    real_t BI = EvaluatePXiBounceIntegralAtP(ir, xi0, fluxGridType, F, par, F_list);
    if(!BI)
        return 0;
    real_t Vp = EvaluatePXiBounceIntegralAtP(ir, xi0, fluxGridType, &BA_FUNC_UNITY_STELLARATOR, nullptr, BA_PARAM_UNITY_STELLARATOR);
    return BI / Vp;
}

/**
 * Evaluates the bounce integral normalized to p^2 of
 *   F = F_list[5] * (xi/xi0)^F_list[0] * (B/Bmin)^F_list[1]
 *     * (B.grad(phi))^F_list[2] * (g_tt/J^2)^F_list[3] * (g_tp/J^2)^F_list[4]
 * (or of a function F = F(xi/xi0, B/Bmin, B.grad(phi), g_tt/J^2, g_tp/J^2) if F_list is not given)
 * at radial grid point ir and pitch xi0, as the integral of J * 2*pi*(B/Bmin)/(xi/xi0) * F
 * over the part of the flux surface that is accessible to the particle (xi^2 > 0).
 *
 * The integral is carried out over b = B/Bmin, so the metric factors can only be
 * included through F_list. A function F may only depend on xi/xi0 and B/Bmin, and
 * is given NaN for B.grad(phi), g_tt/J^2 and g_tp/J^2.
 *
 * For passing particles this is exact. For trapped particles it assumes that
 * every field line on the surface samples the same distribution of B between
 * its bounce points, which holds in quasi-symmetric fields (and in tokamaks).
 * As in FluxSurfaceAverager, trapped particles are counted for xi0 > 0 only,
 * with the contributions from +xi and -xi added.
 *
 * The metric factors are included in the measure from GetBounceMeasure(), which
 * is constant within each bin of b = B/Bmin. The integral over b uses the
 * substitution u = sqrt(1-(1-xi0^2) b) that removes the 1/xi singularity at the
 * bounce points.
 */
real_t FluxSurfaceAveragerStellarator::EvaluatePXiBounceIntegralAtP(len_t ir, real_t xi0, fluxGridType fluxGridType, real_t(*F_ref)(real_t,real_t,real_t,real_t,real_t,void*), void *F_ref_par, const int_t *Flist){
    std::array<int_t,3> metricExponents = {0, 0, 0};
    if(Flist != nullptr)
        metricExponents = {Flist[2], Flist[3], Flist[4]};
    const BounceMeasure &m = GetBounceMeasure(ir, fluxGridType, metricExponents);

    const real_t Bmin = (fluxGridType == FLUXGRIDTYPE_RADIAL) ? rGrid->GetBmin_f(ir) : rGrid->GetBmin(ir);
    const real_t Bmax = (fluxGridType == FLUXGRIDTYPE_RADIAL) ? rGrid->GetBmax_f(ir) : rGrid->GetBmax(ir);
    const real_t c = 1 - xi0*xi0;
    const bool isTrapped = (Bmax > Bmin) && (c*Bmax/Bmin > 1);

    real_t prefactor = (Flist != nullptr) ? Flist[5] : 1;
    if(isTrapped){
        if(xi0 <= 0)
            return 0;
        if(Flist != nullptr){
            if(Flist[0]%2 != 0)
                return 0;
            prefactor *= 2;
        }
    }
    const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
    auto Function = [&](real_t xiOverXi0, real_t BOverBmin) -> real_t {
        if(Flist != nullptr)
            return prefactor * IntPow(xiOverXi0, Flist[0]) * IntPow(BOverBmin, Flist[1]);
        real_t f = F_ref(xiOverXi0, BOverBmin, nan, nan, nan, F_ref_par);
        if(isTrapped)
            f += F_ref(-xiOverXi0, BOverBmin, nan, nan, nan, F_ref_par);
        return f;
    };

    // xi/xi0 = 1 everywhere (xi0 = +-1), or a surface with constant B
    if(c < 100*std::numeric_limits<real_t>::epsilon() || m.span == 0){
        real_t I = 0;
        for(len_t k=0; k<m.p.size(); k++){
            if(m.p[k] == 0)
                continue;
            if(m.span == 0)    // B constant on the surface: xi = xi0
                I += m.p[k] * 2*M_PI*m.b0 * Function(1, m.b0);
            else
                for(len_t q=0; q<GL_N; q++){
                    real_t lo = m.Edge(k), hi = m.Edge(k+1);
                    real_t bq = lo + 0.5*(hi-lo)*(1+GL_x[q]);
                    I += m.p[k] * 0.5*(hi-lo)*GL_w[q] * 2*M_PI*bq * Function(1, bq);
                }
        }
        return I;
    }

    // With u = sqrt(1 - c b): b/(xi/xi0) db = (2 |xi0| b / c) du
    const real_t absXi0 = fabs(xi0);
    const real_t bBounce = 1/c;
    real_t I = 0;
    for(len_t k=0; k<m.p.size(); k++){
        real_t lo = m.Edge(k);
        real_t hi = std::min(m.Edge(k+1), bBounce);
        if(hi <= lo)
            break;
        if(m.p[k] == 0)
            continue;
        real_t u_lo = sqrt(std::max(0.0, 1-c*hi));
        real_t u_hi = sqrt(std::max(0.0, 1-c*lo));
        for(len_t q=0; q<GL_N; q++){
            real_t u = 0.5*(u_hi+u_lo) + 0.5*(u_hi-u_lo)*GL_x[q];
            real_t bq = (1-u*u)/c;
            I += m.p[k] * 0.5*(u_hi-u_lo)*GL_w[q] * 2*M_PI * (2*absXi0*bq/c) * Function(u/absXi0, bq);
        }
    }
    return I;
}


/**
 * Returns the function to be flux surface averaged, evaluated at poloidal angle theta.
 * If Flist is provided, returns the function
 *      FSA_Func = Flist[4] * BOverBmin^Flist[0] 
 *               * BdotGradphi^Flist[1] * gttOverJ2^Flist[2] * gttOverJ2^Flist[3],
 */
real_t FluxSurfaceAveragerStellarator::AssembleFSAFunc(real_t BOverBmin, real_t BdotGradphi, real_t gttOverJ2, real_t gtpOverJ2, const int_t *Flist){
    real_t FSA_Func = Flist[4];
    if(Flist[0]>0)
        for(int_t k=0; k<Flist[0]; k++)
            FSA_Func *= BOverBmin;
    else if(Flist[0]<0)
        for(int_t k=0; k<-Flist[0]; k++)
            FSA_Func /= BOverBmin;
    if(Flist[1]>0)
        for(int_t k=0; k<Flist[1]; k++)
            FSA_Func *= BdotGradphi;
    else if(Flist[1]<0)
        for(int_t k=0; k<-Flist[1]; k++)
            FSA_Func /= BdotGradphi;
    if(Flist[2]>0)
        for(int_t k=0; k<Flist[2]; k++)
            FSA_Func *= gttOverJ2;
    else if(Flist[2]<0)
        for(int_t k=0; k<-Flist[2]; k++)
            FSA_Func /= gttOverJ2;
    if(Flist[3]>0)
        for(int_t k=0; k<Flist[3]; k++)
            FSA_Func *= gtpOverJ2;
    else if(Flist[3]<0)
        for(int_t k=0; k<-Flist[3]; k++)
            FSA_Func /= gtpOverJ2;
    return FSA_Func;
}