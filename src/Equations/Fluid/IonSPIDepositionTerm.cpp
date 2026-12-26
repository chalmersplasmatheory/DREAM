/**
 * Implementation of the SPI source, based on the data provided by the SPIHandler.
 * The deposited material is added with the equilibrium distribution of charge states,
 * to avoid having to resolve the very fast ionization of the low charge states at the
 * usually high temperatures of the plasma the pellet is injected into
 *
 * Note that this equation is applied to a single _ion species_,
 * (and to all its charge states).
 */
#include <iostream>

#include "DREAM/Equations/Fluid/IonSPIDepositionTerm.hpp"
#include "DREAM/IonHandler.hpp"
#include "DREAM/NotImplementedException.hpp"
#include "FVM/Grid/Grid.hpp"


using namespace DREAM;
using namespace std;


/**
 * Constructor.
 */
IonSPIDepositionTerm::IonSPIDepositionTerm(
    FVM::Grid *g, IonHandler *ihdl, const len_t iIon, ADAS *adas, FVM::UnknownQuantityHandler *unknowns,bool addFluidIonization, bool addFluidJacobian,
    SPIHandler *SPI, const real_t *SPIMolarFraction, len_t offset, real_t scaleFactor = 1.0, bool isAbl = false,
    OptionConstants::eqterm_spi_abl_ioniz_mode spi_abl_ioniz_mode = OptionConstants::EQTERM_SPI_ABL_IONIZ_MODE_SINGLY_IONIZED
) : IonRateEquation(g, ihdl, iIon, adas, unknowns, addFluidIonization, addFluidJacobian, isAbl ), SPI(SPI), scaleFactor(scaleFactor){

    len_t Nr = this->grid->GetNr();
    weights = new real_t[(Zion+1)*Nr];
    weightsCS = new real_t[Nr];
    dWeightsdT = new real_t[(Zion+1)*Nr];
    dWeightsdn = new real_t[(Zion+1)*Nr];
    for(len_t i=0;i<(Zion+1)*Nr;i++){
        dWeightsdT[i]=0;
        dWeightsdn[i]=0;
    }
        
    len_t nShard = SPI->GetNShard();
    this->SPIMolarFraction = new real_t[nShard];
    for(len_t ip=0;ip<nShard;ip++)
        this->SPIMolarFraction[ip] = SPIMolarFraction[offset+ip];
    	
    // Specifies if this term applies to an "ordinary ion species"
    // or an ion species among the ablated but not yet equilibrated material
    this->isAbl=isAbl; 
    
    /* As the temperature of the ablated but not yet equilibrated material 
     * might be relatively low (or even unknown, in a simple model), it is 
     * not trivially a good idea to deposit the material into the equilibrium
     * charge state distribution. Instead, other options are available, such
     * as deposition into the first ionized state (which is required for confinement)
     */
    this->spi_abl_ioniz_mode=spi_abl_ioniz_mode;
}

/**
 * Destructor.
 */
IonSPIDepositionTerm::~IonSPIDepositionTerm() {
	delete [] weights;
	delete [] weightsCS;
	delete [] dWeightsdT;
	delete [] dWeightsdn;
	delete [] SPIMolarFraction;
}

/**
 * Rebuild rate coefficients.
 */
void IonSPIDepositionTerm::Rebuild(
    const real_t t, const real_t dt, FVM::UnknownQuantityHandler* unknowns
) {

	len_t Nr=this->grid->GetNr();
	//if(this->isAbl && this->spi_abl_ioniz_mode==OptionConstants::EQTERM_SPI_ABL_IONIZ_MODE_SINGLY_IONIZED){
	if(this->spi_abl_ioniz_mode==OptionConstants::EQTERM_SPI_ABL_IONIZ_MODE_NEUTRAL){
		for(len_t ir=0;ir<Nr;ir++)
			for(len_t iZ=0;iZ<Zion+1;iZ++)
				if(iZ==0)
					weights[ir*(Zion+1)+iZ]=1;
				else
					weights[ir*(Zion+1)+iZ]=0;
	
	}else if(this->spi_abl_ioniz_mode==OptionConstants::EQTERM_SPI_ABL_IONIZ_MODE_SINGLY_IONIZED){
		for(len_t ir=0;ir<Nr;ir++)
			for(len_t iZ=0;iZ<Zion+1;iZ++)
				if(iZ==1)
					weights[ir*(Zion+1)+iZ]=1;
				else
					weights[ir*(Zion+1)+iZ]=0;
	
	}else{
	
		// Use the IonRateEquation rebuild function to get the updated rate coefficients ...
		IonRateEquation::Rebuild(t,dt,unknowns);
		
		// ... and then use them to calculate the weights corresponding to the equilibrium
		// charge state distribution, w_(Z0+1) = w_Z0 * I_Z0/R_(Z0+1), normalised to
		// a sum of 1, together with their derivatives with respect to T_cold and n_cold
		// (through the rate coefficients)
		real_t sum, dsumdT, dsumdn;
		for(len_t ir=0;ir<Nr;ir++){
			real_t *w=weights+ir*(Zion+1), *dwdT=dWeightsdT+ir*(Zion+1), *dwdn=dWeightsdn+ir*(Zion+1);
			w[0]=1; dwdT[0]=0; dwdn[0]=0;
			sum=1; dsumdT=0; dsumdn=0;
			for(len_t iZ=0;iZ<Zion;iZ++){
				const real_t R=Rec[iZ+1][ir], q=Ion[iZ][ir]/R;
				w[iZ+1]=w[iZ]*q;
				dwdT[iZ+1]=dwdT[iZ]*q+w[iZ]*(PartialTIon[iZ][ir]-q*PartialTRec[iZ+1][ir])/R;
				dwdn[iZ+1]=dwdn[iZ]*q+w[iZ]*(PartialNIon[iZ][ir]-q*PartialNRec[iZ+1][ir])/R;
				sum+=w[iZ+1]; dsumdT+=dwdT[iZ+1]; dsumdn+=dwdn[iZ+1];
			}
			for(len_t iZ=0;iZ<Zion+1;iZ++){
				w[iZ]/=sum;
				dwdT[iZ]=dwdT[iZ]/sum-w[iZ]*dsumdT/sum;
				dwdn[iZ]=dwdn[iZ]/sum-w[iZ]*dsumdn/sum;
			}
		}
	}
}


/**
 * Build block of Jacobian matrix for the given charge state.
 *
 * derivId: ID of unknown quantity with respect to which differentiation
 *          should be carried out.
 * uqtyId:  ID of unknown quantity to differentiate.
 * jac:     Jacobian matrix to build.
 * x:       Current value of the unknown quantity.
 * iIon:    Index of ion to build jacobian for.
 * Z0:      Ion charge state.
 * rOffset: Offset in matrix block to set elements of.
 */
bool IonSPIDepositionTerm::SetCSJacobianBlock(
    const len_t, const len_t derivId, FVM::Matrix *jac,
    const real_t* ,
    const len_t, const len_t Z0, const len_t rOffset
) {

	len_t Nr=this->grid->GetNr();
	for(len_t ir=0;ir<Nr;ir++)
		weightsCS[ir]=scaleFactor*weights[ir*(Zion+1)+Z0];

	bool contributes=SPI->setJacobianDepositionRate(jac,derivId, weightsCS, SPIMolarFraction, rOffset);

	// The equilibrium charge state distribution depends on T_cold and n_cold
	if(this->spi_abl_ioniz_mode==OptionConstants::EQTERM_SPI_ABL_IONIZ_MODE_SELF_CONSISTENT &&
		(derivId==id_T_cold || derivId==id_n_cold)){
		const real_t *dw=(derivId==id_T_cold) ? dWeightsdT : dWeightsdn;
		const real_t *depositionRate=SPI->CalculateDepositionRate(SPIMolarFraction);
		for(len_t ir=0;ir<Nr;ir++)
			jac->SetElement(rOffset+ir, ir, scaleFactor*dw[ir*(Zion+1)+Z0]*depositionRate[ir]);
		contributes=true;
	}

	return contributes;
}

/**
 * Build linear operator matrix for this equation.
 *
 * mat:     Linear operator matrix.
 * rhs:     Vector representing the equation right-hand-side.
 * iIon:    Index of ion to build matrix for.
 * Z0:      Ion charge state.
 * rOffset: Offset in matrix block to set elements of.
 */
void IonSPIDepositionTerm::SetCSMatrixElements(
    FVM::Matrix*, real_t* rhs, const len_t iIon, const len_t Z0, const len_t rOffset
) {
    this->SetCSVectorElements(rhs, nullptr, iIon, Z0, rOffset);
}

/**
 * Build function vector.
 *
 * vec:     Function vector to set elements of.
 * nions:   Ion densities.
 * iIon:    Index of ion to build matrix for.
 * Z0:      Ion charge state.
 * rOffset: Offset in matrix block to set elements of.
 */
void IonSPIDepositionTerm::SetCSVectorElements(
    real_t *vec, const real_t*,
    const len_t, const len_t Z0, const len_t rOffset
) {

    real_t *depositionRate = SPI->CalculateDepositionRate(SPIMolarFraction);
    const len_t nr = this->grid->GetNr();
    for(len_t ir=0;ir<nr;ir++){
        vec[rOffset+ir]+=scaleFactor*weights[ir*(Zion+1)+Z0]*depositionRate[ir];
    }
}

