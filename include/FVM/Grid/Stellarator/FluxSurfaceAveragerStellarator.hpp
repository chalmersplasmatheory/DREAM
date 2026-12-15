#include "FVM/Grid/Stellarator/RadialGridStellarator.hpp"

#ifndef _DREAM_FVM_FLUX_SURFACE_AVERAGER_STELLARATOR_HPP
#define _DREAM_FVM_FLUX_SURFACE_AVERAGER_STELLARATOR_HPP

namespace DREAM::FVM { class FluxSurfaceAveragerStellarator; }

#include "FVM/Grid/FluxSurfaceQuantity.hpp"
#include "FVM/Grid/FluxSurfaceAverager.hpp"
#include "gsl/gsl_integration.h"
#include "gsl/gsl_roots.h"
#include <array>
#include <map>
#include <vector>


namespace DREAM::FVM {
    class FluxSurfaceAveragerStellarator : public FluxSurfaceAverager {

    private:
        // Pointer to the RadialGrid which owns 
        // this FluxSurfaceAveragerStellarator, and its generator.
        RadialGridStellarator *rGrid;
        RadialGridGeneratorStellarator *gridGenerator;

        len_t nfp = 0;

        FluxSurfaceQuantity 
            *BdotGradphi = nullptr,
            *gttOverJ2 = nullptr,
            *gtpOverJ2 = nullptr;
        
        gsl_integration_fixed_workspace *gsl_w_theta = nullptr;
        gsl_integration_fixed_workspace *gsl_w_phi    = nullptr;
        gsl_integration_workspace *gsl_adaptive_theta;
        gsl_integration_workspace *gsl_adaptive_phi;
        // TODO, if we add bounce-averaging for stellarators
        //gsl_integration_workspace *gsl_adaptive;
        //gsl_integration_workspace *gsl_adaptive_outer;
        //gsl_root_fsolver *gsl_fsolver;
        //gsl_integration_qaws_table *qaws_table;
        int QAG_KEY = GSL_INTEG_GAUSS41;

    
        len_t nphi_interp; // number of poloidal and toroidal grid points
        real_t  
            *phi     = nullptr, // toroidal grid points
            *weights_theta = nullptr, // corresponding quadrature weights for theta
            *weights_phi   = nullptr, // corresponding quadrature weights for phi
            phi_max;

    
        void InitializeQuadrature(quadrature_method);
        void DeallocateQuadrature();

        // Flux-surface measure dA/db binned in b = B/Bmin, used for bounce integrals.
        struct BounceMeasure {
            real_t b0 = 0, span = 0;   // span = 0: constant B on the surface
            std::vector<real_t> p;     // dA/db in each bin (total area if span = 0)
            real_t Edge(len_t k) const { real_t x = (real_t)k/p.size(); return b0 + span*x*x; }
            len_t Bin(real_t b) const {
                real_t x = (b > b0) ? sqrt((b-b0)/span) : 0;
                return std::min(p.size()-1, (len_t)(p.size()*x));
            }
        };
        
        std::map<std::array<int_t,3>, std::vector<BounceMeasure>> bounceMeasure, bounceMeasure_f;
        static constexpr len_t BOUNCE_SAMPLING_REFINEMENT = 8;
        const BounceMeasure &GetBounceMeasure(len_t ir, fluxGridType, const std::array<int_t,3> &metricExponents);

        static real_t FluxSurfaceIntegralFunctionThetaPhi(real_t, void *p);
        static real_t FluxSurfaceIntegralFunctionPhi(real_t, void *p);

    public:
        FluxSurfaceAveragerStellarator(
            RadialGridStellarator*, RadialGridGeneratorStellarator*, len_t nfp = 0, len_t ntheta_interp = 64, len_t nphi_interp = 64, 
            interp_method im = INTERP_LINEAR, quadrature_method qm = QUAD_FIXED_LEGENDRE
        );
        ~FluxSurfaceAveragerStellarator();

        void Rebuild();

        real_t EvaluateFluxSurfaceIntegral(len_t ir, fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr);
        real_t CalculateFluxSurfaceAverage(len_t ir, fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr);

        // Overrides of the axisymmetric-signature interface F(B/Bmin, R/R0, |nabla r|^2)
        virtual real_t EvaluateFluxSurfaceIntegral(len_t ir, fluxGridType, real_t(*F)(real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr) override;
        virtual real_t CalculateFluxSurfaceAverage(len_t ir, fluxGridType, real_t(*F)(real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr) override;
        // Bounce integrals of F(xi/xi0, B/Bmin, B.grad(phi), g_tt/J^2, g_tp/J^2), with
        // F_list = {xi/xi0, B/Bmin, B.grad(phi), g_tt/J^2, g_tp/J^2, constant}
        real_t EvaluatePXiBounceIntegralAtP(len_t ir, real_t xi0, fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr);
        real_t CalculatePXiBounceAverageAtP(len_t ir, real_t xi0, fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr);

        // Override of the axisymmetric-signature interface F(xi/xi0, B/Bmin, R/R0, |nabla r|^2)
        virtual real_t EvaluatePXiBounceIntegralAtP(len_t ir, real_t xi0, fluxGridType, real_t(*F)(real_t,real_t,real_t,real_t,void*), void *par=nullptr, const int_t *F_list=nullptr) override;
        
        const len_t GetNPhi() const
            {return nphi_interp;}    
        const real_t *GetPhi() const
            {return phi;}
        const real_t *GetWeightsTheta() const
            {return weights_theta;}
        const real_t *GetWeightsPhi() const
            {return weights_phi;}
        const real_t GetPhiMax() const    
            {return phi_max;}

        virtual FluxSurfaceQuantity *GetBOverBmin() override {return BOverBmin;}
        virtual FluxSurfaceQuantity *GetJacobian() override {return Jacobian;}
        FluxSurfaceQuantity *GetBdotGradphi(){return BdotGradphi;}
        FluxSurfaceQuantity *GetgttOverJ2(){return gttOverJ2;}
        FluxSurfaceQuantity *GetgtpOverJ2(){return gtpOverJ2;}
        real_t BAtThetaPhi(len_t ir, real_t theta, real_t phi, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                return gridGenerator->BAtThetaPhi_f(ir,theta,phi);
            else
                return gridGenerator->BAtThetaPhi(ir,theta,phi);
        }
        real_t JacobianAtThetaPhi(len_t ir, real_t theta, real_t phi, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                return gridGenerator->JacobianAtThetaPhi_f(ir,theta,phi);
            else
                return gridGenerator->JacobianAtThetaPhi(ir,theta,phi);
        }
        real_t BdotGradphiAtThetaPhi(len_t ir, real_t theta, real_t phi, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                return gridGenerator->BdotGradphiAtThetaPhi_f(ir,theta,phi);
            else
                return gridGenerator->BdotGradphiAtThetaPhi(ir,theta,phi);
        }
        real_t gttOverJ2AtThetaPhi(len_t ir, real_t theta, real_t phi, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                return gridGenerator->gttAtThetaPhi_f(ir,theta,phi);
            else
                return gridGenerator->gttAtThetaPhi(ir,theta,phi);
        }
        real_t gtpOverJ2AtThetaPhi(len_t ir, real_t theta, real_t phi, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                return gridGenerator->gtpAtThetaPhi_f(ir,theta,phi);
            else
                return gridGenerator->gtpAtThetaPhi(ir,theta,phi);
        }
        void GeometricQuantitiesAtThetaPhi(const len_t ir, const real_t theta, const real_t phi, real_t &B, real_t &Jacobian, real_t &BdotGradphi, real_t &gttOverJ2, real_t &gtpOverJ2, fluxGridType fluxGridType){
            if(fluxGridType == FLUXGRIDTYPE_RADIAL)
                gridGenerator->EvaluateGeometricQuantities(ir, theta, phi, B, Jacobian, BdotGradphi, gttOverJ2, gtpOverJ2);
            else 
                gridGenerator->EvaluateGeometricQuantities_fr(ir, theta, phi, B, Jacobian, BdotGradphi, gttOverJ2, gtpOverJ2);
        }


        len_t getNFP(){return nfp;}
        virtual const bool isStellarator() const override {return true;} 

        static real_t AssembleFSAFunc(
            real_t BOverBmin, real_t BdotGradphi, real_t gttOverJ2, real_t gtpOverJ2, const int_t *Flist
        );
    };
}

#endif/*_DREAM_FVM_FLUX_SURFACE_AVERAGER_STELLARATOR_HPP*/

