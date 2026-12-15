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
 * Evaluates the bounce-integral integrand normalized to p^2*R0 at an arbitrary 
 * poloidal angle theta, in a form that can be used by gsl quadratures.
 */
real_t FluxSurfaceAveragerStellarator::BounceIntegralFunction(real_t, void *par){
    struct BounceIntegralParams *params = (struct BounceIntegralParams *) par;
    
    FluxSurfaceAverager *fluxAvg = params->fsAvg; 
    int_t *Flist_eval = params->Flist_eval;
    
    real_t BOverBmin = 1;
    real_t xiOverXi0 = 1;
    real_t Jacobian = 1;

    real_t Function = (Flist_eval != nullptr) ? 
        fluxAvg->AssembleBAFunc(xiOverXi0,BOverBmin, 0., 0.,Flist_eval)
        : params->F_eval(xiOverXi0,BOverBmin,0.,0.,params);
    
    real_t sqrtG = MomentumGrid::evaluatePXiMetricOverP2(xiOverXi0,BOverBmin);
    real_t S = 2*M_PI*Jacobian*sqrtG*Function;

    return S;
}

/**
 * Evaluates the bounce integral normalized to p^2 of the function F = F(xi/xi0, B/Bmin, ROverR0, NablaR2)  
 * at radial grid point ir and pitch xi0, using an adaptive quadrature.
 */
real_t FluxSurfaceAveragerStellarator::EvaluatePXiBounceIntegralAtP(len_t ir, real_t /*xi0*/, fluxGridType fluxGridType, real_t(*F_ref)(real_t,real_t,real_t,real_t,void*), void *F_ref_par, const int_t *Flist){
    int_t Flist_copy[5];
    int_t *Flist_eval = nullptr;
    if(Flist != nullptr){
        for(len_t k=0;k<5;k++)
            Flist_copy[k] = Flist[k];
        Flist_eval = Flist_copy;
    }

    real_t(*F_eval)(real_t,real_t,real_t,real_t,void*) = BA_FUNC_PASSING;
    real_t theta_b1 = 0;
    real_t theta_b2 = 2*M_PI;

    BounceIntegralParams params = {
        ir,1,theta_b1,theta_b2,fluxGridType,
        1,F_ref,F_eval,F_ref_par,Flist_eval,this,false
    };

    gsl_function GSL_func;
    GSL_func.function = &(BounceIntegralFunction);
    GSL_func.params = &params;
    real_t bounceIntegral, error; 

    real_t epsabs = 0, epsrel = 1e-3, lim = gsl_adaptive->limit; 
    gsl_integration_qag(&GSL_func,theta_b1,theta_b2,epsabs,epsrel,lim,QAG_KEY,gsl_adaptive,&bounceIntegral,&error);
    
    return bounceIntegral;
}

/** TODO, if we add bounce-averaging for stellarators, see original FluxSurfaceAverager */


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