/**
 * Implementation of a class that calculates and stores quantities related to the SPI shards
 */
#include <gsl/gsl_sf_expint.h>
#include <iostream>
#include <iomanip>
#include <cmath>
#include "DREAM/Equations/SPIHandler.hpp"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_expint.h>
#include "DREAM/IO.hpp"

using namespace DREAM;
using namespace std;

/** 
 * List of molar masses and solid densities.
 * Needed to calculate the density of a mixed species pellet with molar fractions given.
 * This is in turn needed in the NGS formula since the ablation rate (from Parks TSDW 2017) is given in g/s
 * Isotope 0 means naturally occuring mix
 */
const len_t SPIHandler::nMolarMassList=4;
const len_t SPIHandler::ZMolarMassList[nMolarMassList]={1,1,10,18};
const len_t SPIHandler::isotopesMolarMassList[nMolarMassList]={2,0,0,0};// 0 means naturally occuring mix
const real_t SPIHandler::molarMassList[nMolarMassList]={0.0020141,0.001008,0.020183,0.039948};// kg/mol

const len_t SPIHandler::nSolidDensityList=4;
const len_t SPIHandler::ZSolidDensityList[nSolidDensityList]={1,1,10,18};
const len_t SPIHandler::isotopesSolidDensityList[nSolidDensityList]={2,0,0,0};
const real_t SPIHandler::solidDensityList[nSolidDensityList]={205.9,86,1444,1623};// kg/m^3

// Normalisation constants used in the NGS formula
const real_t T0=2000.0;// eV
const real_t n0=1e20;// m^{-3}
const real_t r0=0.002;// m

const real_t qe = Constants::ec;//1.60217662e-19;// C
const real_t me = Constants::me;//9.10938356e-31;// kg
const real_t gamma_e = 1;//Adiabatic constant of electrons
const real_t gamma_i = 3;//Adiabatic constant of ions
const real_t Zavg0Drift = 1;// Assume all ion species are singly ionized directly after the neutral phase and while the cloud detaches from the pellet
const real_t N_Avogadro = Constants::N_Avogadro;//6.02214076e23

/**
 * Constructor
 */
SPIHandler::SPIHandler(FVM::Grid *g, FVM::UnknownQuantityHandler *u, len_t *Z, len_t *isotopes, const real_t *molarFraction, len_t NZ, 
    OptionConstants::eqterm_spi_velocity_mode spi_velocity_mode,
    OptionConstants::eqterm_spi_ablation_mode spi_ablation_mode,
    OptionConstants::eqterm_spi_deposition_mode spi_deposition_mode,
    OptionConstants::eqterm_spi_heat_absorbtion_mode spi_heat_absorbtion_mode,
    OptionConstants::eqterm_spi_cloud_radius_mode spi_cloud_radius_mode,
    OptionConstants::eqterm_spi_magnetic_field_dependence_mode spi_magnetic_field_dependence_mode, 
    OptionConstants::eqterm_spi_shift_mode spi_shift_mode, 
    real_t *TDrift, real_t T0Drift, real_t DeltaYDrift, real_t RmDrift, real_t *ZavgDriftArray,
	len_t nZavgDrift, len_t *ZsDrift, len_t *isotopesDrift, real_t *heatReDepositionFactorDrift,
    real_t VpVolNormFactor=1, real_t rclPrescribedConstant=0.01, const int_t *nbrShiftGridCell=nullptr){

    // Get pointers to relevant objects
    this->rGrid=g->GetRadialGrid();
    this->unknowns=u;
    this->VpVolNormFactor=VpVolNormFactor;

	// Get the major radius, to be used to properly normalize VpVol
	real_t R0 = this->rGrid->GetR0();
    rf = this->rf;
    qBgDrift = 1; //TODO Update if a self-consistent calculation of the q-profile becomes available

	// If R0 is infinite, i.e. toroidicity is not included in the simulation,
	// we can not use R0 from the radial grid of this simulation to calculate 
	// the size of the flux surfaces. The corresponding factor correcting the 
	// size of the flux surfaces must instead be included directly in the 
	// VpVolNormFactor. We also need the major radius for the drift displacement
	// calculation, so we also set this here if the R0 from the radial grid is finite
	// and no other value is specified by the user.
	if(!isinf(R0)){
	    this->VpVolNormFactor*=R0;
        if(RmDrift==-1)// RmDrift==-1 meeans that no value has been given by the user
            RmDrift=R0;// RmDrift is the major radius used for the drift calculation
    }else if(RmDrift==-1 && spi_shift_mode!=OptionConstants::EQTERM_SPI_SHIFT_MODE_NEGLECT)
        throw DREAMException("SPIHandler: The drift model requires a finite major radius.");

    // Store settings
    this->spi_velocity_mode=spi_velocity_mode;
    this->spi_ablation_mode=spi_ablation_mode;
    this->spi_deposition_mode=spi_deposition_mode;
    this->spi_heat_absorbtion_mode=spi_heat_absorbtion_mode;
    this->spi_cloud_radius_mode=spi_cloud_radius_mode;
    this->spi_magnetic_field_dependence_mode=spi_magnetic_field_dependence_mode;
    this->spi_shift_mode=spi_shift_mode;

    if (this->spi_shift_mode == OptionConstants::EQTERM_SPI_SHIFT_MODE_ANALYTICAL && DeltaYDrift <= 0)
        throw DREAMException("SPIHandler: DeltaYDrift must be non-zero when using the plasmoid drift model.");

    // Set prescribed cloud radius (if any)
    if(spi_cloud_radius_mode==OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_PRESCRIBED_CONSTANT){
        this->rclPrescribedConstant=rclPrescribedConstant;
    }else{
        this->rclPrescribedConstant=0.0;
    }

    // Get unknown ID's
    id_ncold = unknowns->GetUnknownID(OptionConstants::UQTY_N_COLD);
    id_Tcold = unknowns->GetUnknownID(OptionConstants::UQTY_T_COLD);
    id_Yp = unknowns->GetUnknownID(OptionConstants::UQTY_Y_P);
    id_xp = unknowns->GetUnknownID(OptionConstants::UQTY_X_P);
    id_vp = unknowns->GetUnknownID(OptionConstants::UQTY_V_P);
    id_ni = unknowns->GetUnknownID(OptionConstants::UQTY_ION_SPECIES);
    id_Wcold = unknowns->GetUnknownID(OptionConstants::UQTY_W_COLD);
    if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_KINETIC_NGS){
  	    id_Whot = unknowns->GetUnknownID(OptionConstants::UQTY_W_HOT);
        id_qhot = unknowns->GetUnknownID(OptionConstants::UQTY_Q_HOT);
        id_ntot = unknowns->GetUnknownID(OptionConstants::UQTY_N_TOT);
    }
    // Get number of grid points and number of shards
    this->nr=rGrid->GetNr();
    this->nShard=unknowns->GetUnknown(id_Yp)->NumberOfMultiples();
    
    this->NZ=NZ;

    // Memory allocation
    AllocateQuantities();
    
    // Ablation cloud quantities
    for(len_t ip=0;ip<nShard;ip++){
        this->TDrift[ip]=TDrift[ip];
        this->heatReDepositionFactorDrift[ip] = heatReDepositionFactorDrift[ip];
    }
    this->T0Drift=T0Drift;
    this->DeltaYDrift=DeltaYDrift;
    this->RmDrift=RmDrift;
    this->ZavgDriftArray=ZavgDriftArray;
    
    
    // Initialize rCoordPrevious to the radial coordinate at the plasma edge 
    // to use as a starting guess if rCoord must be solved for numerically
    for(len_t ip=0;ip<nShard;ip++)
        rCoordPPrevious[ip]=rGrid->GetR_f(nr-1);

    // Calculate pellet molar mass, molar volume, density and average charge of the ablation cloud
    // The later is calculated based on a user-given lookup table (ZavgArray) for the average charge
    // of the relevant species (specified in Zs and isotopesDrift), as the ADAS rates are not valid 
    // for the conditions inside the ablation cloud
    real_t molarMass=0;
    real_t solidDensity=0;
    real_t ZavgDriftList=0;
    for(len_t ip=0;ip<nShard;ip++){
        pelletMolarMass[ip]=0;
        pelletMolarVolume[ip]=0;
        pelletDeuteriumFraction[ip]=0;
        ZavgDrift[ip]=0;
    }
    
    len_t offset=0;
    len_t counter1=0;
    len_t counter2=0;
    for(len_t iZ=0;iZ<NZ;iZ++){
        if(molarFraction[offset]>=0){
            for(len_t i=0;i<nMolarMassList;i++){
                if(Z[iZ]==ZMolarMassList[i] && isotopes[iZ]==isotopesMolarMassList[i]){
                    molarMass=molarMassList[i];
                }
                else{counter1++;}
            }
            if(counter1==nMolarMassList){throw DREAMException("SPIHandler: Pellet type is not recognized. Currently only neon and deuterium pellets are supported. To support other types fill in the material data in src/Equations/SPIHandler.cpp and py/DREAM/Settings/Equations/SPI.py.");}
            counter1=0;
            
            for(len_t i=0;i<nSolidDensityList;i++){
                if(Z[iZ]==ZSolidDensityList[i] && isotopes[iZ]==isotopesSolidDensityList[i]){
                    solidDensity=solidDensityList[i];
                }
            }
			if (spi_shift_mode == OptionConstants::EQTERM_SPI_SHIFT_MODE_ANALYTICAL) {
				for(len_t i=0;i<nZavgDrift;i++){
					if(Z[iZ]==ZsDrift[i] && isotopes[iZ]==isotopesDrift[i]){
						ZavgDriftList=ZavgDriftArray[i];
					}
				}
			}
            for(len_t ip=0;ip<nShard;ip++){
		        pelletMolarMass[ip]+=molarMass*molarFraction[offset+ip];
		        pelletMolarVolume[ip]+=molarMass/solidDensity*molarFraction[offset+ip];
                
		        if(Z[iZ]==1 && isotopes[iZ]==2)
		            pelletDeuteriumFraction[ip]+=molarFraction[offset+ip];

                ZavgDrift[ip]+=ZavgDriftList*molarFraction[offset+ip];
                if (!((Z[iZ]==1 && isotopes[iZ]==2) || Z[iZ]==10) && counter2==0){
                    DREAM::IO::PrintWarning(DREAM::IO::WARNING_ABLATION_RATE_NOT_VALID, "SPIHandler: The currently available ablation rate is only derived for deuterium and neon mixtures. Results may be inaccurate");
                    counter2++;
                }
            }
            offset+=nShard;
        }else {
        	offset+=1;
        }
    }
    
    for(len_t ip=0;ip<nShard;ip++){
		pelletDensity[ip]=pelletMolarMass[ip]/pelletMolarVolume[ip];
		
		/**
		* Evaluate the lambda factor that differs for different pellet compositions
		* It seems that the lambda implemented here is only valid for composite neon-deuterium pellets
		* but since the only reference for it is Parks 2017 TSDW presentation it is rather unclear.
		* Also note that lambda in Parks TSDW presentation is defined in terms of the molar fraction of D_2, 
		* while the input gives the molar fraction of D, hence the seemingly weird input argument.
		*/
		lambda[ip]=CalculateLambda(pelletDeuteriumFraction[ip]/2.0/(1.0-pelletDeuteriumFraction[ip]/2.0));
		
		if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_FLUID_NGS)
			NGSConstantFactor[ip]=5.0/3.0*lambda[ip]*pow(1.0/T0,5.0/3.0)*pow(1.0/r0,4.0/3.0)*cbrt(1.0/n0)/(4.0*M_PI*pelletDensity[ip]);
		else if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_KINETIC_NGS)
			NGSConstantFactor[ip]=5.0/3.0*pow(M_PI*Constants::me/256.0,1.0/6.0)*lambda[ip]*pow(1.0/(Constants::ec*T0),5.0/3.0)*pow(1.0/r0,4.0/3.0)*cbrt(1.0/n0)/(4.0*M_PI*pelletDensity[ip]);
	}
	
	// Set the presdcribed number of grid cells to shift the deposition for every shard (if any)
	if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE)
		for(len_t ip=0;ip<nShard;ip++)
	        this->nbrShiftGridCellPrescribed[ip] = 1;
	else if(spi_shift_mode==OptionConstants::EQTERM_SPI_SHIFT_MODE_PRESCRIBED) {
	    for(len_t ip=0;ip<nShard;ip++){
	        this->nbrShiftGridCellPrescribed[ip] = nbrShiftGridCell[ip];
        }
	}

	delete [] ZsDrift;
	delete [] isotopesDrift;
}

/**
 * Destructor
 */
SPIHandler::~SPIHandler(){
	DeallocateQuantities();

	if (this->ZavgDriftArray != nullptr)
		delete [] this->ZavgDriftArray;
}

/**
 * Allocate memory for arrays stored in this object
 */
void SPIHandler::AllocateQuantities(){
    DeallocateQuantities();

    Ypdot = new real_t[nShard];
    rCld = new real_t[nShard];
    depositionRate = new real_t[nr];
    depositionProfilesAllShards = new real_t[nr*nShard];
    depositionProfilesWidthDerivative = new real_t[nr*nShard];
    pathTimeFractions = new real_t[nr*nShard];
    ablationRateWeights = new real_t[nr*nShard];
    pathCentres = new real_t[nr*nShard];
    heatAbsorbtionRate = new real_t[nr];
    heatAbsorbedShard = new real_t[nr];
    passedCells = new len_t[nr];
    passedHeatFluxDerivative = new real_t[nr];
    heatAbsorbtionProfilesAllShards = new real_t[nr*nShard];
    heatAbsorbtionProfilesWidthDerivative = new real_t[nr*nShard];
    rCoordPPrevious = new real_t[nShard];
    thetaCoordPPrevious = new real_t[nShard];
    phiCoordPPrevious = new real_t[nShard];
    rCoordPNext = new real_t[nShard];
    thetaCoordPNext = new real_t[nShard];
    phiCoordPNext = new real_t[nShard];
    irp = new len_t[nShard];
    gradRCartesianPrevious = new real_t[3];
    qtot = new real_t[nr];
    Eeff = new real_t[nr];
    pelletMolarMass = new real_t[nShard];
    pelletMolarVolume = new real_t[nShard];
    pelletDensity = new real_t[nShard];
    lambda = new real_t[nShard];
    NGSConstantFactor = new real_t[nShard];
    nbrShiftGridCell = new int_t[nShard];
    nbrShiftGridCellPrescribed = new int_t[nShard];
    TDrift = new real_t[nShard];
    heatReDepositionFactorDrift = new real_t[nShard];
    pelletDeuteriumFraction=new real_t[nShard];
    rp=new real_t[nShard];
    rpdot=new real_t[nShard];
    shift_r=new real_t[nShard];
    shift_store=new real_t[nShard];
    shift_store_major_radius=new real_t[nShard];
    YpdotPrevious=new real_t[nShard];
    ZavgDrift=new real_t[nShard];
    plasmoidAbsorbtionFactor=new real_t[nShard];
    cosThetaDrift = new real_t[nShard];

	for (len_t ip = 0; ip < nShard; ip++) {
		nbrShiftGridCell[ip] = 0;
		shift_store[ip] = 0;
		// All heat flowing into the cloud is absorbed, unless the
		// analytical drift model gives the fraction absorbed by the plasmoid
		plasmoidAbsorbtionFactor[ip] = 1;
	}
}

/**
 * Deallocate memory for arrays stored in this object
 */
void SPIHandler::DeallocateQuantities(){
    delete [] Ypdot;
    delete [] rCld;
    delete [] depositionRate;
    delete [] depositionProfilesAllShards;
    delete [] depositionProfilesWidthDerivative;
    delete [] pathTimeFractions;
    delete [] ablationRateWeights;
    delete [] pathCentres;
    delete [] heatAbsorbtionRate;
    delete [] heatAbsorbedShard;
    delete [] passedCells;
    delete [] passedHeatFluxDerivative;
    delete [] heatAbsorbtionProfilesAllShards;
    delete [] heatAbsorbtionProfilesWidthDerivative;
    delete [] rCoordPPrevious;
    delete [] thetaCoordPPrevious;
    delete [] phiCoordPPrevious;
    delete [] rCoordPNext;
    delete [] thetaCoordPNext;
    delete [] phiCoordPNext;
    delete [] irp;
    delete [] gradRCartesianPrevious;
    delete [] qtot;
    delete [] Eeff;
    delete [] pelletMolarMass;
    delete [] pelletMolarVolume;
    delete [] pelletDensity;
    delete [] lambda;
    delete [] NGSConstantFactor;
    delete [] nbrShiftGridCell;
    delete [] nbrShiftGridCellPrescribed;
    delete [] TDrift;
    delete [] heatReDepositionFactorDrift;
    delete [] pelletDeuteriumFraction;
    delete [] rp;
    delete [] rpdot;
    delete [] shift_r;
    delete [] shift_store;
    delete [] shift_store_major_radius;
    delete [] YpdotPrevious;
    delete [] ZavgDrift;
    delete [] plasmoidAbsorbtionFactor;
    delete [] cosThetaDrift;
}
/**
* Calculates the radius and ablation of each shard
*/
void SPIHandler::YpConversion(len_t ip){
    rp[ip] = pow(YpPrevious[ip], 3.0/5.0);
    rpdot[ip] = 3.0/5.0 * pow(rp[ip], -2.0/3.0) * YpdotPrevious[ip];
}
/**
 * Below are functions needed to compute the drift displacement of an ionised cloud
 * succeeding the pellet injection. The analytical model is derived in doi:10.1017/S0022377823000466
 */

 // Stores data about the surroundings of a shard
void SPIHandler::AssignShardSpecificDriftParameters(len_t ip){
    v0Drift = -vp[3*ip];
    neBgDrift = ncoldPrevious[irp[ip]];
    TeBgDrift = TcoldPrevious[irp[ip]];
    BBgDrift = sqrt(this->rGrid->GetFSA_B2(irp[ip])) * rGrid->GetBmin(irp[ip]);
    sigmaBgDrift = rf->GetElectricConductivity(irp[ip]);
    niBgDrift = 0;
    for(len_t iZ=0;iZ<NZ;iZ++){
        niBgDrift += rf->GetIonHandler()->GetTotalIonDensity(irp[ip], iZ);
    }
}

/**
 * Computes relevant quantities for the drift displacement and heat absorbtion of a shard
 * Zavg    : Total average charge inside the cloud
 * CST     : Sound speed inside the cloud during the majority of the drift
 * CST0    : Sound speed inside the cloud directly after the neutral phase
 * G       : Mass ablation rate
 * n_0     : Density directly after the neutral phase
 * a0      : Initial cloud acceleration
 * t_detach: Time it takes to move away from the pellet (shard)
 * Lc      : Initial length
 * n       : Line integrated density
 * v_lab   : Initial radial drift velocity in the lab frame
 * Reff    : Effective resistance to ohmic currents exiting the cloud parallell to the field lines
 */
void SPIHandler::AssignDriftComputationParameters(len_t ip){
    CSTDrift = sqrt((gamma_e*ZavgDrift[ip] + gamma_i) * qe * TDrift[ip]/(pelletMolarMass[ip]/N_Avogadro));
    CST0Drift = sqrt((gamma_e*ZavgDrift[ip] + gamma_i) * qe * T0Drift/(pelletMolarMass[ip]/N_Avogadro));
    G = -4 * M_PI * pelletDensity[ip] * rp[ip] * rp[ip] * rpdot[ip];
    n0Drift = (1 + Zavg0Drift)*G/(2 * M_PI * DeltaYDrift * DeltaYDrift * pelletMolarMass[ip]/N_Avogadro * CST0Drift);
    a0Drift = ((1 + Zavg0Drift)*qe*T0Drift/(pelletMolarMass[ip]/N_Avogadro*RmDrift));
    tDetachDrift = -v0Drift/a0Drift + sqrt(v0Drift*v0Drift/(a0Drift*a0Drift) + 2*DeltaYDrift/a0Drift);
    LcInitDrift = 2 * CST0Drift*tDetachDrift;
    nBarDrift = n0Drift * LcInitDrift; 
    vLabInitDrift = a0Drift * tDetachDrift;
    ReffBgDrift = -2*M_PI*M_PI*RmDrift*this->rGrid->GetMinorRadius()/(sigmaBgDrift*DeltaYDrift*DeltaYDrift*DeltaYDrift*log(DeltaYDrift/(this->rGrid->GetMinorRadius()*M_PI)));
    
       
    // Calculate the fraction of the heat flux being absorbed in the cloud, using eq. 4.77 in Nicos MSc thesis
    real_t x = rf->GetElectronCollisionTimeThermal(irp[ip])*neBgDrift/n0Drift*(1+Zavg0Drift)*sqrt(2*TeBgDrift*qe/me)/LcInitDrift;// Ratio of mean free path and cloud length
    plasmoidAbsorbtionFactor[ip] = 1-1/(x*x)*(exp(-1/sqrt(x))*(-0.5*sqrt(x)+0.5*x+x*sqrt(x)+x*x)-0.5*gsl_sf_expint_Ei(-1/sqrt(x)));

}

/**
 * Computes the characteristic quantities of time for the drift from a shard
 * tAccDrift : Acceleration time scale
 * tPolDrift : Poloidal rotation time scale
 * tPeDrift  : Pressure equilibration time scale
 * tExpDrift : Expansion time scale
 * tPolDriftPrime: Normalized tPolDrift
 * tPeDriftPrime : Normalized tPeDrift
 * tExpDriftPrime: Normalized tExpDrift
 */
void SPIHandler::AssignDriftTimeParameters(len_t ip){
    tAccDrift = nBarDrift/(1+ZavgDrift[ip])*pelletMolarMass[ip]/N_Avogadro*ReffBgDrift/(BBgDrift*BBgDrift);
    tPolDrift = qBgDrift*RmDrift/CSTDrift;
    tPeDrift = qe*TDrift[ip]*nBarDrift/(2*CSTDrift*(niBgDrift+neBgDrift)*qe*TeBgDrift);
    tExpDrift = LcInitDrift/(2*CSTDrift);
    tPolDriftPrime = tPolDrift/tAccDrift;
    tPeDriftPrime = tPeDrift/tAccDrift;
    tExpDriftPrime = tExpDrift/tAccDrift;
}


real_t SPIHandler::Integrand(real_t x, void *p){
    struct integrand_struct *params = (struct integrand_struct *)p;
    real_t temp = (params->a*cos(x) + x*sin(x))/((params->a)*(params->a)+x*x);
    return temp;
}
/**
 * Function to evaluate the difference of two complex exponential integrals in equation (A2) in doi:10.1017/S0022377823000466
 */
real_t SPIHandler::Epsiloni(real_t a, real_t b){
    real_t sum, error;
    if (a!=0){
        gsl_integration_workspace *workspace = gsl_integration_workspace_alloc(1000);
        gsl_function F;
        integrand_struct paramstruct = {a};
        F.function = &Integrand;
        F.params = &paramstruct;
        if (b>0){
            gsl_integration_qags(&F, 0, b, 1e-7, 1e-7, 1000, workspace, &sum, &error);
        }else{
            gsl_integration_qags(&F, b, 0, 1e-7, 1e-7, 1000, workspace, &sum, &error);
            sum = -sum;
        }
        gsl_integration_workspace_free(workspace);
    }else if(b>=0){
        sum = gsl_sf_Si(b) + 0.5*M_PI;
    }else{
        sum = gsl_sf_Si(b) - 0.5*M_PI;
    }
    return sum;

}


real_t SPIHandler::BisFunction(real_t t_prime){
    return t_prime + tExpDriftPrime;
}

//Function to evaluate two of the terms in equation (A4) 
real_t SPIHandler::PrimitiveFirstRow(real_t t_prime){//- at cos in article
    real_t t_bis = BisFunction(t_prime);
    real_t term1 = Epsiloni(t_bis, t_bis/tPolDriftPrime);
    real_t numerator = (sin(t_bis/tPolDriftPrime) + 1/tPolDriftPrime * cos(t_bis/tPolDriftPrime));
    real_t denominator =  tPeDriftPrime * (1 + 1/(tPolDriftPrime * tPolDriftPrime));
    real_t term2 = numerator/denominator;
    return term1 - term2;
}

// Function to evaluate two of the terms in equation (A4) 
real_t SPIHandler::PrimitiveSecondRow(real_t t_prime){
    real_t t_bis = BisFunction(t_prime);
    real_t term1 = Epsiloni(0, t_bis/tPolDriftPrime);
    real_t term2 = Epsiloni(t_bis, t_bis/tPolDriftPrime);
    real_t result = term1 - term2;
    return result;
}

// Function to evaluate two of the terms in equation (A4) 
real_t SPIHandler::PrimitiveThirdRow(real_t t_prime){
    real_t t_bis = BisFunction(t_prime);
    real_t term1 = tPolDriftPrime * cos(t_bis/tPolDriftPrime);
    real_t term2 = sin(t_bis/tPolDriftPrime);
    return term1 + term2;
}

real_t SPIHandler::FirstRow(){
    real_t term1 = PrimitiveFirstRow(tPeDriftPrime);
    real_t term2 = PrimitiveFirstRow(0);
    return term1 - term2;
}

real_t SPIHandler::SecondRow(){
    real_t term1 = PrimitiveSecondRow(tPeDriftPrime);
    real_t term2 = PrimitiveSecondRow(0);
    return term1 - term2;
}

real_t SPIHandler::ThirdRow(){
    real_t factor = 1/tPeDriftPrime * 1/(1 + 1/(tPolDriftPrime*tPolDriftPrime));
    real_t term1 = PrimitiveThirdRow(tPeDriftPrime);
    real_t term2 = PrimitiveThirdRow(0);
    return factor * (term1 - term2);
}

// Function to collect all terms to evaluate equation A4
real_t SPIHandler::DriftRadius(len_t ip){
    real_t first = FirstRow();
    real_t second = SecondRow();
    real_t third = ThirdRow();
    real_t term1 = vLabInitDrift * tAccDrift;
    real_t factor = (1+ZavgDrift[ip])*2*qe*TDrift[ip]*qBgDrift/(CSTDrift*pelletMolarMass[ip]/N_Avogadro)*tAccDrift;

	real_t DeltaR = (term1 + factor * (first + second + third));
        shift_store_major_radius[ip] = DeltaR;

	real_t xpDrift = this->xp[ip*3] + DeltaR*cos(this->phiCoordPNext[ip]);
	real_t ypDrift = this->xp[ip*3+1];
	real_t zpDrift = this->xp[ip*3+2] + DeltaR*sin(this->phiCoordPNext[ip]);

	// Locate flux surface to which the pellet drifts
	real_t r=0, theta=0, phi=0;
	this->rGrid->GetRThetaPhiFromCartesian(&r, &theta, &phi, xpDrift, ypDrift, zpDrift, 0.01, hypot(xpDrift, zpDrift));

    return r;
}

/**
 * Rebuild this object
 * dt: current time step duration
 */
void SPIHandler::Rebuild(real_t dt, real_t t){

    // Collect current data, and for some variables data from the previous time step
    xp=unknowns->GetUnknownData(id_xp);

    // Needed for the calculation of the time averaged delta function
    xpPrevious=unknowns->GetUnknownDataPrevious(id_xp);

    vp=unknowns->GetUnknownData(id_vp);
    ncold=unknowns->GetUnknownData(id_ncold);
    Tcold=unknowns->GetUnknownData(id_Tcold);
    Yp=unknowns->GetUnknownData(id_Yp);
    Wcold=unknowns->GetUnknownData(id_Wcold);
    ni=unknowns->GetUnknownData(id_ni);
    if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_KINETIC_NGS){
        Whot=unknowns->GetUnknownData(id_Whot);
        qhot=unknowns->GetUnknownData(id_qhot);
        ntot=unknowns->GetUnknownData(id_ntot);
    }

    // We use YpPrevious>0 as condition to keep the pellet terms active, 
    // to avoid making the functions discontinuous within a single time step
    YpPrevious=unknowns->GetUnknownDataPrevious(id_Yp);
    ncoldPrevious=unknowns->GetUnknownDataPrevious(id_ncold);
    TcoldPrevious=unknowns->GetUnknownDataPrevious(id_Tcold);

    // We need the time step to calculate the transient factor in the deposition rate
    this->dt=dt;

    // Calculate current and previus radial coordinate from the cartesian coordinates used for the shard positions
    // (unlesa the shards do not have a velocity)
    if(spi_velocity_mode==OptionConstants::EQTERM_SPI_VELOCITY_MODE_PRESCRIBED){
        
        // We calculate the distance the shard travels during one time step, 
        // to be used as a length scale used to determine the tolerance 
        // when doing a numerical coordinate transformation
        real_t distP;
        
        // Note that at the first iteration, xp in the current time step will be equal to xpPrevious, unless xp is prescribed!
        for(len_t ip=0;ip<nShard;ip++){
            distP=sqrt((xp[3*ip]-xpPrevious[3*ip])*(xp[3*ip]-xpPrevious[3*ip])+
                       (xp[3*ip+1]-xpPrevious[3*ip+1])*(xp[3*ip+1]-xpPrevious[3*ip+1])+
                       (xp[3*ip+2]-xpPrevious[3*ip+2])*(xp[3*ip+2]-xpPrevious[3*ip+2]));
                       
            // If distP is zero (or at least very small), perhaps because some shards have not started to move yet
            // it is not suitable to use as a length scale to set the tolerance
            // Here we instead use a hardcoded length scale of 1 cm
            if(distP<1e-20)
            	distP=0.01;
            	
            if(t!=t_old)
                rGrid->GetRThetaPhiFromCartesian(&rCoordPPrevious[ip], &thetaCoordPPrevious[ip], &phiCoordPPrevious[ip], xpPrevious[3*ip], xpPrevious[3*ip+1], xpPrevious[3*ip+2], distP, rCoordPPrevious[ip]);
            rGrid->GetRThetaPhiFromCartesian(&rCoordPNext[ip], &thetaCoordPNext[ip], &phiCoordPNext[ip], xp[3*ip], xp[3*ip+1], xp[3*ip+2], distP, rCoordPPrevious[ip]);
        }
    }else if(spi_velocity_mode==OptionConstants::EQTERM_SPI_VELOCITY_MODE_NONE){
        for(len_t ip=0;ip<nShard;ip++){
        	// If the shards do not move, we can not use the distance 
        	// the shards travel in one time step as a length scale to set the tolerance.
        	// Here we use a hardcoded length scale of 1 cm
            if(t!=t_old)
                rGrid->GetRThetaPhiFromCartesian(&rCoordPPrevious[ip], &thetaCoordPPrevious[ip], &phiCoordPPrevious[ip], xpPrevious[3*ip], xpPrevious[3*ip+1], xpPrevious[3*ip+2], 0.01, rCoordPPrevious[ip]);
                
            rGrid->GetRThetaPhiFromCartesian(&rCoordPNext[ip], &thetaCoordPNext[ip], &phiCoordPNext[ip], xp[3*ip], xp[3*ip+1], xp[3*ip+2], 0.01, rCoordPPrevious[ip]);
        }
    }else {throw DREAMException("SPIHandler: unrecognized SPI shard velocity mode");}
    
    // Calculate the radial index of each shard, and the fraction of the
    // time step it spends in each radial cell
    CalculateIrp();
    CalculatePathTimeFractions();
    
    // Calculate ablation rate (if any)
    if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_FLUID_NGS){
        CalculateYpdotNGSParksTSDW();
        if(t!=t_old)
            for(len_t ip=0; ip<nShard; ip++)
                YpdotPrevious[ip] = Ypdot[ip];       
    }else if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_KINETIC_NGS){ 
    
        for(len_t ir=0;ir<nr;ir++){
            // Total electron heat flux. 
            // The factor 1/4 is an approximate way to convert from the flux in all directions to the flux in only one direction
            qtot[ir]=(qhot[ir] + 4.0*sqrt(2.0/(M_PI*Constants::me))*ncold[ir]*pow(Constants::ec*Tcold[ir],3.0/2.0))/4.0;
            
            // Effective energy of incomming electrons
            Eeff[ir]=4.0/3.0*(Wcold[ir]+Whot[ir])/ntot[ir];
        }
        CalculateYpdotNGSParksTSDWKinetic();
        if(t!=t_old)
            for(len_t ip=0; ip<nShard; ip++)
                YpdotPrevious[ip] = Ypdot[ip]; 
    }else if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_NEGLECT){
        for(len_t ip=0;ip<nShard;ip++){
            Ypdot[ip]=0;
            YpdotPrevious[ip]=0;
        }
    }else if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_NGPS){
        throw NotImplementedException("SPIHandler: NGPS ablation is not yet supported");
    }else {throw DREAMException("SPIHandler: unrecognized SPI shard ablation mode");}
    
    // Calculate radius of the neutral cloud (if any)
    if(spi_cloud_radius_mode!=OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_NEGLECT)
        CalculateRCld();

    // Calculate deposition (if any)
    if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL || spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE){
        CalculateTimeAveragedDeltaSourceLocal(depositionProfilesAllShards, true);
        
    }else if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_GAUSSIAN){
        CalculateGaussianSourceLocal(depositionProfilesAllShards, depositionProfilesWidthDerivative);

    }else if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_NEGLECT){
        for(len_t ir=0;ir<nr;ir++)
            depositionRate[ir]=0;
    }else {throw DREAMException("SPIHandler: unrecognized SPI material deposition mode");}
    
    // Calculate drift (if any)
    if(spi_shift_mode!=OptionConstants::EQTERM_SPI_SHIFT_MODE_NEGLECT || spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE){
    
        // Calculate the projection of the major radius unit vector on the flux surface normal, cos(thetaDrift)=R dot grad r / (|R|*|grad r|).
        // The drift is in general not only directed along the major radius, as the E-field causing the drift rotates
        // with the twist of the field lines, but it turns out that the radial drift component will anyway be modified 
        // by this factor. This can be seen by noting that the angle between Yhat and yhat in Vallhagen et al JPP 2023
        // will everywhere be modified by thetaDrift for shards not on the outboard midplane, and after performing the 
        // integral in eq. 2.8 an overall modifying factor of cos(thetaDrift) falls out.
        if(t!=t_old){
            for(len_t ip=0;ip<nShard;ip++){
                if(rCoordPPrevious[ip]<rGrid->GetR_f(nr)){
                    rGrid->GetGradRCartesian(gradRCartesianPrevious,rCoordPPrevious[ip],thetaCoordPPrevious[ip],phiCoordPPrevious[ip]);
                    
                    // Note that even if we need a finite value for the major radius when calculating the drift, this value
                    // does not affect the angle against the flux surface normal, if the major radius of the radial grid is infinite.
                    // In that case, the major radius unit vector simply coincides with the unit vector for x in the SPI coordinate
                    // system.
                    real_t R0 = this->rGrid->GetR0();
                    if(isinf(R0))
                        cosThetaDrift[ip] = gradRCartesianPrevious[0]/sqrt(gradRCartesianPrevious[0]*gradRCartesianPrevious[0] + gradRCartesianPrevious[1]*gradRCartesianPrevious[1] + gradRCartesianPrevious[2]*gradRCartesianPrevious[2]);
                    else
                        cosThetaDrift[ip] = ((xpPrevious[3*ip] + R0)*gradRCartesianPrevious[0] + xpPrevious[3*ip+2]*gradRCartesianPrevious[2])/sqrt(((xpPrevious[3*ip] + R0)*(xpPrevious[3*ip] + R0) + xpPrevious[3*ip+2]*xpPrevious[3*ip+2]) * (gradRCartesianPrevious[0]*gradRCartesianPrevious[0] + gradRCartesianPrevious[1]*gradRCartesianPrevious[1] + gradRCartesianPrevious[2]*gradRCartesianPrevious[2]));
                } else {
                    cosThetaDrift[ip]=1;
                }
            }
        }
    
        if(spi_shift_mode==OptionConstants::EQTERM_SPI_SHIFT_MODE_ANALYTICAL){
            // We only calculate the drift once per time step, to avoid a discontinuity between Newton iterations
            if(t!=t_old){
                for(len_t ip=0;ip<nShard;ip++){
                    if (YpPrevious[ip]>0 && irp[ip]<nr){
                        YpConversion(ip);
                        AssignShardSpecificDriftParameters(ip);
                        AssignDriftComputationParameters(ip);
                        AssignDriftTimeParameters(ip);
                        shift_r[ip] = DriftRadius(ip);
                        nbrShiftGridCell[ip] = CalculateDriftIrp(ip, shift_r[ip]);// Negative if shift is towards smaller radii
                        shift_store[ip] = shift_r[ip] - rCoordPNext[ip];
                    }else{
                        nbrShiftGridCell[ip]=0;
                        shift_store[ip]=0;
                    }
                }
            }
        } else if(spi_shift_mode==OptionConstants::EQTERM_SPI_SHIFT_MODE_PRESCRIBED || spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE){// Prescribed drift (in terms of grid cells)
            // If the radial projection of the drift is negative, the shift should go towards smaller radii, 
            // unless the shift goes past the core and ends at a larger radii on the other side. Here we 
            // account for this when setting the prescribed shift, keeping in mind that nbrShiftGridCell 
            // should be negative if the shift is towards smaller radii, while nbrShiftGridCellPrescribed 
            // is always positive
            for(len_t ip=0;ip<nShard;ip++){
                if(cosThetaDrift[ip]<0){// Is the radial projection of the drift negative?
                    nbrShiftGridCell[ip] = std::abs((int_t)irp[ip]-nbrShiftGridCellPrescribed[ip])-(int_t)irp[ip];
                    
                    //Account for that grid cell 0 should be counted twice (on both sides of the magnetic axis)
                    if((int_t)irp[ip]-nbrShiftGridCellPrescribed[ip]<0)
                        nbrShiftGridCell[ip]--;    
                }else if(rCoordPNext[ip]<rCoordPPrevious[ip]){
                    nbrShiftGridCell[ip] = nbrShiftGridCellPrescribed[ip];
			   }
            }
        }
        // Shift the deposition profile (and its derivative with respect to
        // the cloud radius, which is used in the jacobian)
        for(len_t ip=0;ip<nShard;ip++){
            ShiftProfile(ip, depositionProfilesAllShards);
            if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_GAUSSIAN &&
               spi_cloud_radius_mode==OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_SELFCONSISTENT)
                ShiftProfile(ip, depositionProfilesWidthDerivative);
        }
    }else if(spi_shift_mode==OptionConstants::EQTERM_SPI_SHIFT_MODE_NEGLECT){
        for(len_t ip=0;ip<nShard;ip++){
            nbrShiftGridCell[ip] = 0;
        }
    }else {throw DREAMException("SPIHandler: unrecognized SPI shift mode");}

    // Calculate heat absorbtion
    if(spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS){
        CalculateTimeAveragedDeltaSourceLocal(heatAbsorbtionProfilesAllShards, false);
        CalculateAdiabaticHeatAbsorbtionRateMaxwellian();

    }else if(spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS_GAUSSIAN){
        CalculateGaussianSourceLocal(heatAbsorbtionProfilesAllShards, heatAbsorbtionProfilesWidthDerivative);
        CalculateAdiabaticHeatAbsorbtionRateMaxwellian();

    }else if(spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_NEGLECT){
        for(len_t ir=0;ir<nr;ir++)
            heatAbsorbtionRate[ir]=0;
    }else {throw DREAMException("SPIHandler: unrecognized SPI heat absorbtion mode");}
    this->t_old=t;	
}

/**
 * Ablation rate of shard ip in radial cell ir (without the minus sign),
 * according to the NGS formula from Parks TSDW presentation 2017.
 */
real_t SPIHandler::NGSRateInCell(len_t ip, len_t ir){
    return BFieldDamping(ir)*NGSConstantFactor[ip]*pow(Tcold[ir],5.0/3.0)*cbrt(ncold[ir]);
}

/**
 * Ablation rate of shard ip in radial cell ir (without the minus sign),
 * according to the NGS formula expressed in terms of the heat flux and
 * effective energy of the hot and cold electrons combined.
 */
real_t SPIHandler::NGSKineticRateInCell(len_t ip, len_t ir){
    return BFieldDamping(ir)*NGSConstantFactor[ip]*pow(qtot[ir],1.0/3.0)*pow(Eeff[ir],7.0/6.0);
}

/**
 * Ablation rate according to NGS formula from Parks TSDW presentation 2017.
 * The rate is averaged over the radial cells that the shard passes during the
 * time step, weighted by the fraction of the step spent in each cell (see
 * CalculatePathTimeFractions).
 */
void SPIHandler::CalculateYpdotNGSParksTSDW(){
    for(len_t ip=0;ip<nShard;ip++){
        Ypdot[ip]=0;
        if(!(YpPrevious[ip]>0))
            continue;
        for(len_t ir=0;ir<nr;ir++){
            const real_t w=ablationRateWeights[ir*nShard+ip];
            if(w>0)
                Ypdot[ip]-=w*NGSRateInCell(ip, ir);
        }
    }
}


/**
 * Ablation rate according to NGS formula from Parks TSDW presentation 2017,
 * including contribution from a kinetically treated species. The kinetically treated
 * species is taken into account by expressing the NGS formula in terms of the
 * heat flux and effective energy of the incomming electrons, and then calculating the
 * total value of these for the hot and cold population combined.
 */
void SPIHandler::CalculateYpdotNGSParksTSDWKinetic(){
    for(len_t ip=0;ip<nShard;ip++){
        Ypdot[ip]=0;
        if(!(YpPrevious[ip]>0))
            continue;
        for(len_t ir=0;ir<nr;ir++){
            const real_t w=ablationRateWeights[ir*nShard+ip];
            if(w>0)
                Ypdot[ip]-=w*NGSKineticRateInCell(ip, ir);
        }
    }
}

real_t SPIHandler::CalculateBFieldDampingJOREK(len_t ir){
    if(ir<rGrid->GetNr()){
        if((rGrid->GetFSA_B(ir)*rGrid->GetBmin(ir))>2.0)
            return pow(2.0/(rGrid->GetFSA_B(ir)*rGrid->GetBmin(ir)),0.843);
        else
            return 1.0;
    }else{
        return 0.0;
    }
}

/**
 * Damping factor of the ablation rate due to the magnetic field in radial
 * cell ir (1 unless the JOREK model is used).
 */
real_t SPIHandler::BFieldDamping(len_t ir){
    if(spi_magnetic_field_dependence_mode==OptionConstants::EQTERM_SPI_MAGNETIC_FIELD_DEPENDENCE_MODE_JOREK)
        return CalculateBFieldDampingJOREK(ir);
    else
        return 1.0;
}

/**
 * Yp^(9/5), proportional to the volume of a shard (rp^3), which is zero for
 * an exhausted shard (Yp <= 0): Yp may become negative in the time step in
 * which the shard is exhausted.
 */
real_t SPIHandler::ShardVolumeFactor(real_t Y){
    return (Y>0) ? pow(Y,9.0/5.0) : 0;
}

/**
 * Calculate deposition corresponding to the ablation, with a density conserving discretisation.
 * The material deposited in a time step is the change of the shard volumes, so an exhausted
 * shard deposits what was left of it.
 */
real_t *SPIHandler::CalculateDepositionRate(real_t *SPIMolarFraction){
    for(len_t ir=0;ir<nr;ir++){
        depositionRate[ir]=0;
        for(len_t ip=0;ip<nShard;ip++){
            if(YpPrevious[ip]>0 && irp[ip]<nr){
                depositionRate[ir]+=-SPIMolarFraction[ip]*4.0*M_PI*(ShardVolumeFactor(Yp[ip])-ShardVolumeFactor(YpPrevious[ip]))/3.0/pelletMolarVolume[ip]*Constants::N_Avogadro/dt*depositionProfilesAllShards[ir*nShard+ip];
            }
        }
    }
    return depositionRate;
}

/**
 * Heat flux going into the cloud of shard ip, from the (Maxwellian) cold
 * electrons in radial cell ir.
 * Dividing by exp(1.8) is an approximate way to account for the sheath potential
 * damping of the absorbed heat flux (see e.g. Parks et al PoP 2000,
 * https://doi.org/10.1063/1.874052)
 */
real_t SPIHandler::HeatFluxIntoCloud(len_t ip, len_t ir){
    return plasmoidAbsorbtionFactor[ip]*M_PI*rCld[ip]*rCld[ip]*ncold[ir]*sqrt(8.0*Constants::ec*Tcold[ir]/(M_PI*Constants::me))*Constants::ec*Tcold[ir]/exp(1.8);
}

/**
 * Heat flux into the cloud of shard ip averaged over its path during the time
 * step, weighted by the fraction of the time step spent in each radial cell
 * (used with the gaussian kernel).
 */
real_t SPIHandler::PathAveragedHeatFlux(len_t ip){
    real_t H=0;
    for(len_t c=0;c<nr;c++)
        if(pathTimeFractions[c*nShard+ip]>0)
            H+=pathTimeFractions[c*nShard+ip]*HeatFluxIntoCloud(ip, c);
    return H;
}

/**
 * Heat which shard ip re-deposits (due to the drift) in radial cell ir, from the
 * heat absorbed in each radial cell given in src (per unit volume): src
 * shifted by nbrShiftGridCell grid cells, conserving the total.
 */
real_t SPIHandler::ShiftedHeat(len_t ip, len_t ir, const real_t *src){
    const int_t j=(int_t)ir-nbrShiftGridCell[ip];
    if(j<0 || j>=(int_t)nr)
        return 0;
    return rGrid->GetVpVol(j)*rGrid->GetDr(j)*src[j]/(rGrid->GetVpVol(ir)*rGrid->GetDr(ir));
}

/**
 * Calculate the total heat flux going into the pellet cloud assuming Maxwellian distribution for the insident electrons.
 * With the time averaged delta function deposition, the heat is absorbed in
 * each radial cell that the shard passes during the time step, from the
 * plasma in that cell. With the Gaussian deposition, the heat flux into the
 * cloud is averaged over the cells passed, weighted by the fraction of the
 * time step spent in each.
 */
void SPIHandler::CalculateAdiabaticHeatAbsorbtionRateMaxwellian(){
    const bool gaussian = (spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS_GAUSSIAN);
    for(len_t ir=0;ir<nr;ir++)
        heatAbsorbtionRate[ir]=0;

    for(len_t ip=0;ip<nShard;ip++){
        if(!(YpPrevious[ip]>0 && irp[ip]<nr))
            continue;

        // Heat absorbed in each radial cell (per unit volume)
        const real_t H=gaussian ? PathAveragedHeatFlux(ip) : 0;
        for(len_t ir=0;ir<nr;ir++){
            const real_t prof=heatAbsorbtionProfilesAllShards[ir*nShard+ip];
            heatAbsorbedShard[ir] = (prof==0) ? 0 : prof*(gaussian ? H : HeatFluxIntoCloud(ip, ir));
        }

        // Absorbed heat, and the part re-deposited after the drift
        // NOTE: only strictly valid for delta function kernel (assumes deposition only on one side of r=0)
        for(len_t ir=0;ir<nr;ir++)
            heatAbsorbtionRate[ir]+=-heatAbsorbedShard[ir]+heatReDepositionFactorDrift[ip]*ShiftedHeat(ip, ir, heatAbsorbedShard);
    }
}

/**
 * Calculate a delta function averaged over the current time step (which gives a "box"-function)
 * and grid cell volume (splits the "box" between the cells passed during the time step).
 * Derivation available on github in SPIDeltaSoure.pdf
 * The fraction of the time step that the shard spends in each cell is given
 * by pathTimeFractions (CalculatePathTimeFractions).
 *
 * normaliseInPlasma: if true, the weights are normalised to the part of the
 * time step spent inside the plasma, so that a shard entering the plasma
 * during the step deposits all the material it ablates (used for the
 * deposition). If false, the time spent outside the plasma keeps its weight
 * (used for the heat absorption, as no heat is absorbed outside the plasma).
 */
void SPIHandler::CalculateTimeAveragedDeltaSourceLocal(real_t *timeAveragedDeltaSource, bool normaliseInPlasma){
    for(len_t ip=0;ip<nShard;ip++){
        real_t wTot=1;
        if(normaliseInPlasma){
            wTot=0;
            for(len_t ir=0;ir<nr;ir++)
                wTot+=pathTimeFractions[ir*nShard+ip];
        }
        for(len_t ir=0;ir<nr;ir++)
            timeAveragedDeltaSource[ir*nShard+ip]=(wTot>0) ? pathTimeFractions[ir*nShard+ip]/
                (wTot*rGrid->GetVpVol(ir)*VpVolNormFactor*rGrid->GetDr(ir)) : 0;
    }
}

/**
 * Calculates a gaussian deposition profile with 1/e length scale equal to the shards' cloud radii.
 * The profile is averaged over the path of the shard during the time step: it is a sum of
 * gaussians centred on the mean radial coordinate of the path in each radial cell passed,
 * weighted by the fraction of the time step spent in each cell (normalised to the time spent
 * inside the plasma). The fraction of each gaussian in a radial cell is divided by
 * the volume of the cell. NOTE: this profile is gaussian in the radial coordinate,
 * not a 2D-gaussian in the poloidal plane!
 */
void SPIHandler::CalculateGaussianSourceLocal(real_t *gaussianSource, real_t *widthDerivative){
    // The derivative with respect to the cloud radius is only needed in the
    // jacobian with a self-consistent cloud radius
    if(spi_cloud_radius_mode!=OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_SELFCONSISTENT)
        widthDerivative=nullptr;
    // Derivative of erf((x-rc)/w)/2 with respect to the width w
    auto dErfdw = [](real_t x, real_t rc, real_t w) -> real_t {
        const real_t u=(x-rc)/w;
        return -u*exp(-u*u)/(sqrt(M_PI)*w);
    };
    for(len_t ip=0;ip<nShard;ip++){
        for(len_t ir=0;ir<nr;ir++){
            gaussianSource[ir*nShard+ip]=0;
            if(widthDerivative!=nullptr)
                widthDerivative[ir*nShard+ip]=0;
        }

        real_t wTot=0;
        for(len_t ic=0;ic<nr;ic++)
            wTot+=pathTimeFractions[ic*nShard+ip];
        if(wTot<=0)
            continue;

        for(len_t ic=0;ic<nr;ic++){
            const real_t w=pathTimeFractions[ic*nShard+ip]/wTot;
            if(w<=0)
                continue;
            const real_t rc=pathCentres[ic*nShard+ip];
            // A kernel of zero width (self-consistent cloud radius of a shard
            // with Yp = 0): deposition in the cell of the path
            if(rCld[ip]<=0){
                gaussianSource[ic*nShard+ip]+=w/(rGrid->GetVpVol(ic)*VpVolNormFactor*rGrid->GetDr(ic));
                continue;
            }
            for(len_t ir=0;ir<nr;ir++){
                const real_t a=rGrid->GetR_f(ir), b=rGrid->GetR_f(ir+1);
                const real_t V=rGrid->GetVpVol(ir)*VpVolNormFactor*rGrid->GetDr(ir);
                gaussianSource[ir*nShard+ip]+=w*((erf((b-rc)/rCld[ip])-erf((a-rc)/rCld[ip]))/2+
                                              (erf((-a-rc)/rCld[ip])-erf((-b-rc)/rCld[ip]))/2)/V;  //second term: contribution on the "other" side of the magnetic axis
                if(widthDerivative!=nullptr)
                    widthDerivative[ir*nShard+ip]+=w*(dErfdw(b,rc,rCld[ip])-dErfdw(a,rc,rCld[ip])+
                                                    dErfdw(-a,rc,rCld[ip])-dErfdw(-b,rc,rCld[ip]))/V;
            }
        }
    }
}

/**
 * Derivative of the cloud radius of shard ip with respect to Yp (zero
 * unless the cloud radius is self-consistent). For r_cld = 10 |Yp|^(3/5)
 * this is (3/5) r_cld/Yp for either sign of Yp (Yp < 0 in the time step
 * in which the shard is exhausted).
 */
real_t SPIHandler::CloudRadiusDerivative(len_t ip){
    if(spi_cloud_radius_mode!=OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_SELFCONSISTENT || Yp[ip]==0)
        return 0;
    return 3.0/5.0*rCld[ip]/Yp[ip];
}

/**
 * General function to find the grid cell indexes corresponding to the shard positions
 * This functionality could be moved to the radial grid generator-classes, and be optimised for every specific grid
 */
void SPIHandler::CalculateIrp(){
    for(len_t ip=0;ip<nShard;ip++){
        for(len_t ir=0; ir<nr;ir++){
            // A shard on a cell face belongs to the outer cell (on the axis, to the innermost)
            if(rCoordPNext[ip]<rGrid->GetR_f(ir+1) && rCoordPNext[ip]>=rGrid->GetR_f(ir)){
                irp[ip]=ir;
                break;
            }
            irp[ip]=nr;
        }
    }
}

/**
 * Calculate the fraction of the time step that each shard spends in each
 * radial cell, assuming that the shard moves through the radial coordinate at
 * a constant rate (as for the time averaged delta function deposition). If the
 * shard passes its point of closest approach to the magnetic axis during the
 * step, the path is split there. The time spent outside the plasma has no
 * weight. As for the deposition, the shards only ablate in a time step if they
 * end it inside the plasma. The mean radial coordinate of the path in each
 * cell (pathCentres) is used to centre the gaussian deposition kernels.
 *
 * With LOCAL_LAST_FLUX_TUBE deposition, the material ablated in a time step
 * is deposited in the cell behind the shard, and the shard is assumed to
 * ablate in plasma not yet reached by its own material: the ablation rate is
 * then evaluated in the cell in which the shard ends the time step
 * (ablationRateWeights), while the deposition is distributed over the path.
 */
void SPIHandler::CalculatePathTimeFractions(){
    for(len_t ip=0;ip<nShard;ip++){
        for(len_t ir=0;ir<nr;ir++){
            pathTimeFractions[ir*nShard+ip]=0;
            ablationRateWeights[ir*nShard+ip]=0;
            pathCentres[ir*nShard+ip]=rCoordPNext[ip];
        }
        if(irp[ip]>=nr)
            continue;
        if(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE)
            ablationRateWeights[irp[ip]*nShard+ip]=1;

        const real_t r0=rCoordPPrevious[ip], r1=rCoordPNext[ip];

        // Has the shard passed its turning point, where the radial coordinate
        // goes from decreasing to increasing? This is the case if the projection
        // of the direction of motion on the gradient of the radial coordinate
        // changes sign during the step.
        real_t g0[3], g1[3], d0=0, d1=0;
        rGrid->GetGradRCartesian(g1,rCoordPNext[ip],thetaCoordPNext[ip],phiCoordPNext[ip]);
        rGrid->GetGradRCartesian(g0,rCoordPPrevious[ip],thetaCoordPPrevious[ip],phiCoordPPrevious[ip]);
        for(len_t k=0;k<3;k++){
            d0+=g0[k]*(xp[3*ip+k]-xpPrevious[3*ip+k]);
            d1+=g1[k]*(xp[3*ip+k]-xpPrevious[3*ip+k]);
        }
        real_t seg[2][2];
        len_t nSeg=1;
        if(d0*d1<0){
            const real_t rm=rGrid->FindClosestApproach(xp[3*ip],xp[3*ip+1],xp[3*ip+2],xpPrevious[3*ip],xpPrevious[3*ip+1],xpPrevious[3*ip+2]);
            seg[0][0]=min(r0,rm); seg[0][1]=max(r0,rm);
            seg[1][0]=min(rm,r1); seg[1][1]=max(rm,r1);
            nSeg=2;
        }else{
            seg[0][0]=min(r0,r1); seg[0][1]=max(r0,r1);
        }
        real_t L=0;
        for(len_t k=0;k<nSeg;k++)
            L+=seg[k][1]-seg[k][0];

        // No radial motion: the whole step in the cell of the shard
        if(L<=0)
            pathTimeFractions[irp[ip]*nShard+ip]=1;
        else
            for(len_t ir=0;ir<nr;ir++){
                const real_t a=rGrid->GetR_f(ir), b=rGrid->GetR_f(ir+1);
                real_t len=0, moment=0;
                for(len_t k=0;k<nSeg;k++){
                    const real_t lo=max(a,seg[k][0]), hi=min(b,seg[k][1]);
                    if(hi>lo){
                        len+=hi-lo;
                        moment+=(hi-lo)*(hi+lo)/2;
                    }
                }
                pathTimeFractions[ir*nShard+ip]=len/L;
                if(len>0)
                    pathCentres[ir*nShard+ip]=moment/len;
            }

        if(spi_deposition_mode!=OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE)
            for(len_t ir=0;ir<nr;ir++)
                ablationRateWeights[ir*nShard+ip]=pathTimeFractions[ir*nShard+ip];
    }
}

/**
* Function used to calculate the number of grid cells to shift the deposition due to the drift
* (the shift is only made in integer steps of the radial resolution)
* ip: shard index
* radius: the (minor) radial coordinate of the shifted shard (exact, not necessarily an integer of radial grid cells)
*/
int_t SPIHandler::CalculateDriftIrp(len_t ip, real_t radius) {
    for(len_t ir=0; ir<nr;ir++)
        if ((std::abs(radius) < rGrid->GetR_f(ir+1)) && (std::abs(radius) >= rGrid->GetR_f(ir)))
            return (int_t)ir - (int_t)this->irp[ip];

    return nr;
}

/**
 * Shift the deposition profile of shard ip in profiles (stored as
 * profiles[ir*nShard+ip], per unit volume) by nbrShiftGridCell grid cells,
 * conserving the total, except for what is shifted out of the plasma or,
 * inwards, past the magnetic axis.
 */
void SPIHandler::ShiftProfile(len_t ip, real_t *profiles){
    if(nbrShiftGridCell[ip]<0){
        for(len_t ir=0;ir<nr;ir++){
            if(ir>=nr+nbrShiftGridCell[ip])
                profiles[ir*nShard+ip]=0;
            else
                // recall that nbrShiftGridCell is now negative here, 
                // so the point that we move inwards, with index ir-nbrShiftGridCell, is really outside the point with index ir
                profiles[ir*nShard+ip]=rGrid->GetVpVol((int_t)ir-nbrShiftGridCell[ip])*rGrid->GetDr((int_t)ir-nbrShiftGridCell[ip])/(rGrid->GetVpVol(ir)*rGrid->GetDr(ir))*profiles[((int_t)ir-nbrShiftGridCell[ip])*nShard+ip];
        }
    }else if(nbrShiftGridCell[ip]>0){
        for(int_t ir=nr-1;ir>=0;ir--){// Use ant int as a loop index so that the loop can be terminated by ir becoming <0
            if(ir<nbrShiftGridCell[ip])
                profiles[ir*nShard+ip]=0;
            else
                profiles[ir*nShard+ip]=rGrid->GetVpVol(ir-nbrShiftGridCell[ip])*rGrid->GetDr(ir-nbrShiftGridCell[ip])/(rGrid->GetVpVol(ir)*rGrid->GetDr(ir))*profiles[(ir-nbrShiftGridCell[ip])*nShard+ip];
        }
    }
}

/**
 * Calculates the shards' cloud radius (no good way to do this self-consistently yet!)
 */
void SPIHandler::CalculateRCld(){
    for(len_t ip=0;ip<nShard;ip++){
        if(spi_cloud_radius_mode==OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_PRESCRIBED_CONSTANT){
            rCld[ip]=rclPrescribedConstant;
        }else if(spi_cloud_radius_mode==OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_SELFCONSISTENT){

            // Very approximate. 
            // Could be improved based on the Parks 2005 paper, 
            // but the scaling given there does not agree with more advanced studies (eg Legnyel et al, NF 1999)
            rCld[ip]=10*pow(Yp[ip],3.0/5.0);
        }
    }
}

/**
 * Calculate lambda factor that differs between different pellet compositions
 * according to Parks 2017 TSDW presentation
 *
 * X: fraction of D2
 */
real_t SPIHandler::CalculateLambda(real_t X){
    return (27.0837+tan(1.48709*X))/1000.0;
}

/**
 * Wrapper function for calculation of partial derivatives of the ablation rate, depending on the settings
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS
 */ 
bool SPIHandler::setJacobianYpdot(FVM::Matrix *jac, len_t derivId, real_t scaleFactor){
    if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_FLUID_NGS){
        return setJacobianYpdotNGS(jac, derivId, scaleFactor);
    }else if(spi_ablation_mode==OptionConstants::EQTERM_SPI_ABLATION_MODE_KINETIC_NGS){
        return setJacobianYpdotNGSKinetic(jac, derivId, scaleFactor);
    }else{
        return false;
    }
}

/**
 * Wrapper function for calculation of partial derivatives of the deposition rate, depending on the settings
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS and to apply weights (eg ionization energies and/or molar fractions)
 */
bool SPIHandler::setJacobianDepositionRate(FVM::Matrix *jac, len_t derivId, real_t *scaleFactor, real_t *SPIMolarFraction, len_t rOffset){
    if((spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL || 
        spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_LAST_FLUX_TUBE)||
        spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_GAUSSIAN){
        return setJacobianDepositionRateDensCons(jac, derivId, scaleFactor, SPIMolarFraction, rOffset);
    }else{
        return false;
    }
}

/**
 * Wrapper function for calculation of partial derivatives of the heat absorbtion rate, depending on the settings
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS
 */
bool SPIHandler::setJacobianAdiabaticHeatAbsorbtionRate(FVM::Matrix *jac, len_t derivId, real_t scaleFactor){
    if(spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS ||
        spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS_GAUSSIAN){
        return setJacobianAdiabaticHeatAbsorbtionRateMaxwellian(jac, derivId, scaleFactor);
    }else{
        return false;
    }
}

/**
 * Sets jacobian block contribution from the ablation rate,
 * for the NGS ablation rate from Parks 2017 TSDW presentation
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS
 */
bool SPIHandler::setJacobianYpdotNGS(FVM::Matrix *jac,len_t derivId, real_t scaleFactor){
    if(derivId!=id_Tcold && derivId!=id_ncold)
        return false;

    bool jacIsSet=false;
    for(len_t ip=0;ip<nShard;ip++){
        if(!(YpPrevious[ip]>0))
            continue;
        for(len_t ir=0;ir<nr;ir++){
            const real_t w=ablationRateWeights[ir*nShard+ip];
            if(w<=0)
                continue;
            // Contribution from radial cell ir to the ablation rate
            const real_t term=-w*NGSRateInCell(ip, ir);
            if(derivId==id_Tcold)
                jac->SetElement(ip,ir, scaleFactor*5.0/3.0*term/Tcold[ir]);
            else
                jac->SetElement(ip,ir, scaleFactor*1.0/3.0*term/ncold[ir]);
            jacIsSet=true;
        }
    }
    return jacIsSet;
}

/**
 * Sets jacobian block contribution from the ablation rate,
 * for the NGS ablation rate from Parks 2017 TSDW presentation,
 * with a kinetic hot population included
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS
 */
bool SPIHandler::setJacobianYpdotNGSKinetic(FVM::Matrix *jac,len_t derivId, real_t scaleFactor){
    if(derivId!=id_Tcold && derivId!=id_ncold && derivId!=id_Whot && derivId!=id_qhot &&
       derivId!=id_ntot && derivId!=id_Wcold)
        return false;

    bool jacIsSet=false;
    for(len_t ip=0;ip<nShard;ip++){
        if(!(YpPrevious[ip]>0))
            continue;
        for(len_t ir=0;ir<nr;ir++){
            const real_t w=ablationRateWeights[ir*nShard+ip];
            if(w<=0)
                continue;
            // Contribution from radial cell ir to the ablation rate, which is
            // proportional to qtot^(1/3) Eeff^(7/6), with qtot = qcold + qhot/4
            // and Eeff = 4/3 (Wcold+Whot)/ntot
            const real_t term=-w*NGSKineticRateInCell(ip, ir);
            const real_t qcold=qtot[ir]-qhot[ir]/4.0;
            real_t d;
            if(derivId==id_Tcold)
                d=1.0/3.0*term/qtot[ir]*3.0/2.0*qcold/Tcold[ir];
            else if(derivId==id_ncold)
                d=1.0/3.0*term/qtot[ir]*qcold/ncold[ir];
            else if(derivId==id_qhot)
                d=1.0/3.0*term/qtot[ir]/4.0;
            else if(derivId==id_ntot)
                d=-7.0/6.0*term/ntot[ir];
            else    // Whot or Wcold
                d=7.0/6.0*term/(Whot[ir]+Wcold[ir]);
            jac->SetElement(ip,ir, scaleFactor*d);
            jacIsSet=true;
        }
    }
    return jacIsSet;
}

/**
 * Sets jacobian block contribution from the deposition rate,
 * for the density conserving discretisation
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS and to apply weights (eg ionization energies and/or molar fractions)
 * SPIMolarFraction: molar fraction of the pellet consisting of the currently considered species
 * rOffset: offset for the currently considered species in the vector with ion densities at different radial indexes
 */
bool SPIHandler::setJacobianDepositionRateDensCons(FVM::Matrix *jac,len_t derivId, real_t *scaleFactor, real_t *SPIMolarFraction, len_t rOffset){
    bool jacIsSet=false;
    if(derivId==id_Yp){
        for(len_t ir=0;ir<nr;ir++){
            for(len_t ip=0;ip<nShard;ip++){
                if(YpPrevious[ip]>0){
                    // (an exhausted shard, Yp <= 0, has no volume left)
                    real_t d=(Yp[ip]>0) ? -scaleFactor[ir]*SPIMolarFraction[ip]*12.0/5.0*M_PI*pow(Yp[ip],4.0/5.0)/pelletMolarVolume[ip]*Constants::N_Avogadro/dt*depositionProfilesAllShards[ir*nShard+ip] : 0;
                    // With a self-consistent cloud radius, the gaussian profile
                    // depends on Yp through its width
                    const real_t drCld=(spi_deposition_mode==OptionConstants::EQTERM_SPI_DEPOSITION_MODE_LOCAL_GAUSSIAN) ? CloudRadiusDerivative(ip) : 0;
                    if(drCld!=0)
                        d+=-scaleFactor[ir]*SPIMolarFraction[ip]*4.0*M_PI*(ShardVolumeFactor(Yp[ip])-ShardVolumeFactor(YpPrevious[ip]))/3.0/pelletMolarVolume[ip]*Constants::N_Avogadro/dt*
                            depositionProfilesWidthDerivative[ir*nShard+ip]*drCld;
                    jac->SetElement(ir+rOffset,ip,d);
                    jacIsSet=true;
                }
            }
        }
    }
    return jacIsSet;
}

/**
 * Sets jacobian block contribution from the heat absorbtion rate,
 * assuming Maxwellian distribution for the insident electrons
 *
 * jac: jacobian block to set partial derivatives to
 * derivId: ID for variable to differentiate with respect to
 * scaleFactor: Used to move terms between LHS and RHS
 */
bool SPIHandler::setJacobianAdiabaticHeatAbsorbtionRateMaxwellian(FVM::Matrix *jac,len_t derivId, real_t scaleFactor){
    const bool dYp = (derivId==id_Yp && spi_cloud_radius_mode==OptionConstants::EQTERM_SPI_CLOUD_RADIUS_MODE_SELFCONSISTENT);
    if(!dYp && derivId!=id_Tcold && derivId!=id_ncold)
        return false;

    const bool gaussian = (spi_heat_absorbtion_mode==OptionConstants::EQTERM_SPI_HEAT_ABSORBTION_MODE_LOCAL_FLUID_NGS_GAUSSIAN);
    bool jacIsSet=false;
    for(len_t ip=0;ip<nShard;ip++){
        if(!(YpPrevious[ip]>0 && irp[ip]<nr))
            continue;

        // The heat flux into the cloud in cell c, h(c), is proportional to
        // ncold*Tcold^(3/2) and (with the self-consistent cloud radius) to Yp^(6/5)
        auto dh = [&](len_t c) -> real_t {
            const real_t h=HeatFluxIntoCloud(ip, c);
            if(derivId==id_Tcold) return 3.0/2.0*h/Tcold[c];
            else if(derivId==id_ncold) return h/ncold[c];
            else return (Yp[ip]!=0) ? 6.0/5.0*h/Yp[ip] : 0;
        };
        // With the gaussian kernel, the heat flux into the cloud is averaged
        // over the cells passed, H = sum_c w(c) h(c): the cells passed and
        // w(c) dh(c), and, with respect to Yp, dH. With a self-consistent
        // cloud radius, the profile also depends on Yp through its width.
        len_t nPassed=0;
        real_t H=0, dH=0, drCld=0;
        if(gaussian){
            for(len_t c=0;c<nr;c++){
                const real_t w=pathTimeFractions[c*nShard+ip];
                if(w>0){
                    passedCells[nPassed]=c;
                    passedHeatFluxDerivative[nPassed]=w*dh(c);
                    nPassed++;
                }
            }
            if(dYp){
                H=PathAveragedHeatFlux(ip);
                for(len_t k=0;k<nPassed;k++)
                    dH+=passedHeatFluxDerivative[k];
                drCld=CloudRadiusDerivative(ip);
            }
        }
        // Derivative of the heat absorbed in cell j (heatAbsorbedShard[j]) with
        // respect to the unknowns (or to Yp of the shard), times factor, added
        // to row ir
        auto addAbsorbed = [&](len_t ir, len_t j, real_t factor) {
            const real_t prof=heatAbsorbtionProfilesAllShards[j*nShard+ip];
            const real_t dProf=(drCld!=0) ? heatAbsorbtionProfilesWidthDerivative[j*nShard+ip]*drCld : 0;
            if((prof==0 && dProf==0) || factor==0)
                return;
            if(dYp)
                jac->SetElement(ir,ip, scaleFactor*factor*(gaussian ? prof*dH+dProf*H : prof*dh(j)));
            else if(gaussian)
                for(len_t k=0;k<nPassed;k++)
                    jac->SetElement(ir,passedCells[k], scaleFactor*factor*prof*passedHeatFluxDerivative[k]);
            else
                jac->SetElement(ir,j, scaleFactor*factor*prof*dh(j));
            jacIsSet=true;
        };

        const real_t redep=heatReDepositionFactorDrift[ip];
        for(len_t ir=0;ir<nr;ir++){
            // Absorbed heat
            addAbsorbed(ir, ir, -1.0);
            // Re-deposited heat (as in ShiftedHeat)
            const int_t j=(int_t)ir-nbrShiftGridCell[ip];
            if(j>=0 && j<(int_t)nr)
                addAbsorbed(ir, j, redep*rGrid->GetVpVol(j)*rGrid->GetDr(j)/(rGrid->GetVpVol(ir)*rGrid->GetDr(ir)));
        }
    }
    return jacIsSet;
}
