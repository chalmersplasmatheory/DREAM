#ifndef _DREAM_FVM_NUMERIC_STELLARATOR_RADIAL_GRID_GENERATOR_HPP
#define _DREAM_FVM_NUMERIC_STELLARATOR_RADIAL_GRID_GENERATOR_HPP

#include <gsl/gsl_interp.h>
#include <softlib/SFile.h>
#include "FVM/Grid/Stellarator/RadialGridGeneratorStellarator.hpp"
#include "FVM/Grid/Stellarator/Interpolator3DSpatial.hpp"

namespace DREAM::FVM { 
    class NumericStellaratorRadialGridGenerator : public RadialGridGeneratorStellarator {
    public:
        struct eq_data {
            len_t nrho, ntheta, nphi;
            const real_t *rho, *theta, *phi;  // Coordinate arrays (1D)
            const real_t *dataR, *dataZ;      // Cylindrical coordinates
            const real_t *dataG, *dataI;      // toroial and poloidal magnetic field strengths (1D)
            const real_t *dataiota;           // Rotational transform (1D)
            const real_t *datapsi;            // Toroidal flux (1D)

            const real_t *dataB, *dataBdotGradphi;           // Magnetic field data (3D)
            const real_t *dataJacobian, *datagtt, *datagtp;  // Jacobian data (3D)
            const real_t *datalambdat, *datalambdap;         // Stream function data (3D)
        };
    
    private:
        struct eq_data *providedData;

        bool isBuilt = false;

        real_t rMin, rMax, rWall;
        real_t *rf_provided=nullptr;
        real_t *r=nullptr, *r_f=nullptr;

        // Input data
        len_t nrho, ntheta, nphi;

        // Interpolation objects for interpolating in input data
        gsl_spline *spline_G=nullptr, *spline_I=nullptr, *spline_iota=nullptr, *spline_psi=nullptr;
        
        FVM::Interpolator3DSpatial *interp_B=nullptr, *interp_Jacobian=nullptr,
                            *interp_BdotGradphi=nullptr, *interp_gtt=nullptr, *interp_gtp=nullptr,
                            *interp_lambdat=nullptr, *interp_lambdap=nullptr, 
                            *interp_R=nullptr, *interp_Z=nullptr; 

        gsl_interp_accel *acc_r;

		real_t *addThetaDataPoint(const real_t*, const len_t, const len_t, len_t);

        real_t _angleBounded(const real_t, const real_t) const;

    public:
        NumericStellaratorRadialGridGenerator(
            const len_t nr, const real_t r0, const real_t ra, const real_t rw, 
            const real_t R0, const len_t nfp, struct eq_data*,
			const len_t ntheta_interp=64, const len_t nphi_interp=64
        );
        NumericStellaratorRadialGridGenerator(
            const real_t *r_f, const len_t nr, const real_t rw,
            const real_t R0, const len_t nfp, struct eq_data*,
			const len_t ntheta_interp=64, const len_t nphi_interp=64
        );
        ~NumericStellaratorRadialGridGenerator();

        virtual bool NeedsRebuild(const real_t) const override { return (!isBuilt); }
        virtual bool Rebuild(const real_t, RadialGridStellarator*);

		real_t EvalB(const real_t, const real_t, const real_t);
        
        // Override virtual methods
		virtual real_t BAtThetaPhi(const len_t, const real_t, const real_t) override;
		virtual real_t BAtThetaPhi_f(const len_t, const real_t, const real_t) override;

        virtual real_t JacobianAtThetaPhi(const len_t ir, const real_t theta, const real_t phi) override { return JacobianAtThetaPhi(r[ir], theta, phi); }
        virtual real_t JacobianAtThetaPhi_f(const len_t ir, const real_t theta, const real_t phi) override { return JacobianAtThetaPhi(r_f[ir], theta, phi); }
        real_t JacobianAtThetaPhi(const real_t, const real_t, const real_t);

        virtual real_t BdotGradphiAtThetaPhi(const len_t ir, const real_t theta, const real_t phi) override { return BdotGradphiAtThetaPhi(r[ir], theta, phi); }
        virtual real_t BdotGradphiAtThetaPhi_f(const len_t ir, const real_t theta, const real_t phi) override { return BdotGradphiAtThetaPhi(r_f[ir], theta, phi); }
        real_t BdotGradphiAtThetaPhi(const real_t, const real_t, const real_t);

        virtual real_t gttAtThetaPhi(const len_t ir, const real_t theta, const real_t phi) override { return gttAtThetaPhi(r[ir], theta, phi); }
        virtual real_t gttAtThetaPhi_f(const len_t ir, const real_t theta, const real_t phi) override { return gttAtThetaPhi(r_f[ir], theta, phi); }
        real_t gttAtThetaPhi(const real_t, const real_t, const real_t);

        virtual real_t gtpAtThetaPhi(const len_t ir, const real_t theta, const real_t phi) override { return gtpAtThetaPhi(r[ir], theta, phi); }
        virtual real_t gtpAtThetaPhi_f(const len_t ir, const real_t theta, const real_t phi) override { return gtpAtThetaPhi(r_f[ir], theta, phi); }
        real_t gtpAtThetaPhi(const real_t, const real_t, const real_t);

        virtual void EvaluateGeometricQuantities(
            const len_t ir, const real_t theta, const real_t phi, real_t &B, real_t &Jacobian, real_t &BdotGradphi, real_t &gttOverJ2, real_t &gtpOverJ2
        )  override { EvaluateGeometricQuantities(r[ir], theta, phi, B, Jacobian, BdotGradphi, gttOverJ2, gtpOverJ2); }
        virtual void EvaluateGeometricQuantities_fr(
            const len_t ir, const real_t theta, const real_t phi, real_t &B, real_t &Jacobian, real_t &BdotGradphi, real_t &gttOverJ2, real_t &gtpOverJ2
        )  override { EvaluateGeometricQuantities(r_f[ir], theta, phi, B, Jacobian, BdotGradphi, gttOverJ2, gtpOverJ2); }

        void EvaluateGeometricQuantities(
            const real_t r, const real_t theta, real_t phi, real_t &B, real_t &Jacobian, real_t &BdotGradphi, real_t &gttOverJ2, real_t &gtpOverJ2
        );

        // For poloidal flux BC
        virtual real_t GetMinorRadius() override {return rMax;}
        virtual real_t GetWallRadius() override {return rWall;}


		// Output generation helper routines
		virtual const real_t GetZ0() override { return 0; }
		virtual const len_t GetNPsi() override { return this->GetNr(); }
		virtual const len_t GetNTheta() override { return this->ntheta; }
        virtual const len_t GetNPhi() override { return this->nphi; }

		virtual const real_t *GetPoloidalAngle() override;
		virtual const real_t *GetToroidalAngle() override;

        virtual real_t GetFluxSurfaceRMinusR0_theta(len_t /*ir*/, real_t /*theta*/) override { return 0; } // TODO
        virtual real_t GetFluxSurfaceZMinusZ0_theta(len_t /*ir*/, real_t /*theta*/) override { return 0; } // TODO

		virtual const real_t *GetFluxSurfaceRMinusR0() override;
		virtual const real_t *GetFluxSurfaceRMinusR0_f() override;
		virtual const real_t *GetFluxSurfaceZMinusZ0() override;
		virtual const real_t *GetFluxSurfaceZMinusZ0_f() override;
    };
}

#endif/*_DREAM_FVM_NUMERIC_STELLARATOR_RADIAL_GRID_GENERATOR_HPP*/
