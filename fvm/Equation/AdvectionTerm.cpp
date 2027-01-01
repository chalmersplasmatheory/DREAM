/**
 * Implementation of a general advection term.
 */

#include "FVM/Equation/AdvectionTerm.hpp"
#include "FVM/Grid/Grid.hpp"
#include <algorithm>

using namespace DREAM::FVM;

/**
 * Constructor.
 *
 * rg:          Grid on which this term should be defined.
 * allocCoeffs: If 'true', allocates memory for the coefficients
 *              held by this term. Otherwise, it is expected that
 *              coefficient arrays will be given to this term via
 *              calls to 'SetCoefficients()' and
 *              'SetInterpolationCoefficients()' immediately after
 *              creation.
 */
AdvectionTerm::AdvectionTerm(Grid *g, bool allocCoeffs)
    : EquationTerm(g) {
    
    if (allocCoeffs) {
        this->AllocateCoefficients();
        this->AllocateInterpolationCoefficients();
    }

}

void AdvectionTerm::AllocateInterpolationCoefficients(){
    if (!this->interpolationCoefficientsShared)
        DeallocateInterpolationCoefficients();

    deltar = new AdvectionInterpolationCoefficient(grid, FLUXGRIDTYPE_RADIAL, AdvectionInterpolationCoefficient::AD_BC_MIRRORED, AdvectionInterpolationCoefficient::AD_BC_DIRICHLET);
    delta1 = new AdvectionInterpolationCoefficient(grid, FLUXGRIDTYPE_P1, AdvectionInterpolationCoefficient::AD_BC_DIRICHLET, AdvectionInterpolationCoefficient::AD_BC_DIRICHLET);
    delta2 = new AdvectionInterpolationCoefficient(grid, FLUXGRIDTYPE_P2, AdvectionInterpolationCoefficient::AD_BC_MIRRORED, AdvectionInterpolationCoefficient::AD_BC_MIRRORED);

    this->interpolationCoefficientsShared = false;
}

/**
 * Destructor.
 */
AdvectionTerm::~AdvectionTerm() {
    if (!this->coefficientsShared)
        DeallocateCoefficients();

    DeallocateDifferentiationCoefficients();

    if (!this->interpolationCoefficientsShared)
        DeallocateInterpolationCoefficients();
}

/**
 * Allocate new memory for the advection coefficients
 * based on the current grid sizes.
 */
void AdvectionTerm::AllocateCoefficients() {
    if (!this->coefficientsShared)
        DeallocateCoefficients();

    this->fr = new real_t*[nr+1];
    this->f1 = new real_t*[nr];
    this->f2 = new real_t*[nr];
    this->f1pSqAtZero = new real_t*[nr];

    len_t
        nElements_fr = n1[nr-1]*n2[nr-1],
        nElements_f1 = 0,
        nElements_f2 = 0,
        nElements_f1pSq = 0;

    for (len_t i = 0; i < nr; i++) {
        nElements_fr += n1[i]*n2[i];
        nElements_f1 += (n1[i]+1)*n2[i];
        nElements_f2 += n1[i]*(n2[i]+1);
        nElements_f1pSq += n2[i];
    }

    this->fr[0] = new real_t[nElements_fr];
    this->f1[0] = new real_t[nElements_f1];
    this->f2[0] = new real_t[nElements_f2];
    this->f1pSqAtZero[0] = new real_t[nElements_f1pSq];

    for (len_t i = 1; i < nr; i++) {
        this->fr[i] = this->fr[i-1] + (n1[i-1]*n2[i-1]);
        this->f1[i] = this->f1[i-1] + ((n1[i-1]+1)*n2[i-1]);
        this->f2[i] = this->f2[i-1] + (n1[i-1]*(n2[i-1]+1));
        this->f1pSqAtZero[i] = this->f1pSqAtZero[i-1] + n2[i-1];
    }

    // XXX: Here we assume that the momentum grid is the same
    // at all radial grid points, so that n1_{nr+1/2} = n1_{nr-1/2}
    // (and the same for n2)
    this->fr[nr]  = this->fr[nr-1]  + n1[nr-1]*n2[nr-1];

    this->ResetCoefficients();

    // Set interpolation coefficients for unknowns to radial flux grid
    this->deltaRadialFlux = new real_t[nr+1];
    for(len_t ir=0; ir<nr+1; ir++){
        if(ir==0)
            deltaRadialFlux[0] = 1;
        else if (ir<nr)
            deltaRadialFlux[ir] = 0.5*grid->GetRadialGrid()->GetDr(ir-1)/grid->GetRadialGrid()->GetDr_f(ir-1); // linear interpolation coefficient
        else 
            deltaRadialFlux[nr] = 0;
    }

    this->coefficientsShared = false;
}

/**
 * Allocate differentiation coefficients.
 */
void AdvectionTerm::AllocateDifferentiationCoefficients() {
    DeallocateDifferentiationCoefficients();
    len_t nMultiples = GetMaxNumberOfMultiplesJacobian();

    this->dfr = new real_t*[(nr+1)*nMultiples];
    this->df1 = new real_t*[nr*nMultiples];
    this->df2 = new real_t*[nr*nMultiples];

    this->df1pSqAtZero = new real_t*[nr*nMultiples];
    this->JacobianColumn = new real_t[grid->GetNCells()];

    len_t
        nElements_fr = n1[nr-1]*n2[nr-1],
        nElements_f1 = 0,
        nElements_f2 = 0,
        nElements_f1pSq = 0;

    for (len_t i = 0; i < nr; i++) {
        nElements_fr += n1[i]*n2[i];
        nElements_f1 += (n1[i]+1)*n2[i];
        nElements_f2 += n1[i]*(n2[i]+1);
        nElements_f1pSq += n2[i];
    }
    
    for (len_t n = 0; n<nMultiples; n++){
        this->dfr[n*(nr+1)] = new real_t[nElements_fr];
        this->df1[n*nr] = new real_t[nElements_f1];
        this->df2[n*nr] = new real_t[nElements_f2];
        this->df1pSqAtZero[n*nr] = new real_t[nElements_f1pSq];
    }
    for (len_t n = 0; n<nMultiples; n++){
        for (len_t ir = 1; ir < nr; ir++) {
            this->dfr[ir+n*(nr+1)] = this->dfr[ir-1+n*(nr+1)] + (n1[ir-1]*n2[ir-1]);
            this->df1[ir+n*nr] = this->df1[ir-1+n*nr] + ((n1[ir-1]+1)*n2[ir-1]);
            this->df2[ir+n*nr] = this->df2[ir-1+n*nr] + (n1[ir-1]*(n2[ir-1]+1));
            this->df1pSqAtZero[ir+n*nr] = this->df1pSqAtZero[ir-1+n*nr] + n2[ir-1];
        }

        // XXX: Here we assume that the momentum grid is the same
        // at all radial grid points, so that n1_{nr+1/2} = n1_{nr-1/2}
        // (and the same for n2)
        this->dfr[nr+n*(nr+1)] = this->dfr[nr-1+n*(nr+1)] + n1[nr-1]*n2[nr-1];
    }

    this->ResetDifferentiationCoefficients();
}

/**
 * Deallocates the memory used by the advection coefficients.
 */
void AdvectionTerm::DeallocateCoefficients() {
    if (f2 != nullptr) {
        delete [] f2[0];
        delete [] f2;
    }
    if (f1 != nullptr) {
        delete [] f1[0];
        delete [] f1;
    }
    if (fr != nullptr) {
        delete [] fr[0];
        delete [] fr;
    }
    if (f1pSqAtZero != nullptr) {
        delete [] f1pSqAtZero[0];
        delete [] f1pSqAtZero;
    }
    
    if(deltaRadialFlux != nullptr)
        delete [] deltaRadialFlux;

}

/**
 * Dellocate the memory used by the differentiation coefficients.
 */
void AdvectionTerm::DeallocateDifferentiationCoefficients() {
    // Differentiation coefficients
    if (df2 != nullptr) {
        delete [] df2[0];
        delete [] df2;
    }
    if (df1 != nullptr) {
        delete [] df1[0];
        delete [] df1;
    }
    if (dfr != nullptr) {
        delete [] dfr[0];
        delete [] dfr;
    }
    if (JacobianColumn != nullptr){
        delete [] JacobianColumn;
    }
	if (df1pSqAtZero != nullptr) {
		delete [] df1pSqAtZero[0];
		delete [] df1pSqAtZero;
	}
}

/**
 * Assign the memory regions to store the coefficients
 * of this term. This means that we will assume that the
 * memory region is 'shared', and will leave it to someone
 * else to 'free' the memory later on.
 *
 * fr: List of radial advection coefficients.
 * f1: List of first momentum advection coefficients.
 * f2: List of second momentum advection coefficients.
 */
void AdvectionTerm::SetCoefficients(
    real_t **fr, real_t **f1, real_t **f2, real_t **f1pSqAtZero, real_t *delta
) {
    DeallocateCoefficients();

    this->fr = fr;
    this->f1 = f1;
    this->f2 = f2;
    this->f1pSqAtZero = f1pSqAtZero;
    this->deltaRadialFlux = delta;

    this->coefficientsShared = true;
}

/**
 * Set the interpolation coefficients explicitly.
 * This equation term will then rely on the owner of these
 * coefficients to de-allocate them later on.
 */
void AdvectionTerm::SetInterpolationCoefficients(
    AdvectionInterpolationCoefficient *dr, AdvectionInterpolationCoefficient *d1, AdvectionInterpolationCoefficient *d2
) {
    DeallocateInterpolationCoefficients();

    this->deltar = dr;
    this->delta1 = d1;
    this->delta2 = d2;

    this->interpolationCoefficientsShared = true;
}

/**
 * Deallocator
 */
void AdvectionTerm::DeallocateInterpolationCoefficients(){
    
    if(deltar!=nullptr){
        delete deltar;
        deltar = nullptr;
    }
    if(delta1!=nullptr){
        delete delta1;
        delta1 = nullptr;
    }
    if(delta2!=nullptr){
        delete delta2;
        delta2 = nullptr;
    }
}

/**
 * This function is called whenever the computational grid is
 * re-built, in case the grid has been re-sized (in which case we might
 * need to re-allocate memory for the advection coefficients)
 */
bool AdvectionTerm::GridRebuilt() {
    bool rebuilt = false;
    this->EquationTerm::GridRebuilt();

    // Do not re-build if our coefficients are owned by someone else
    if (!this->coefficientsShared) {
        this->AllocateCoefficients();
        rebuilt = true;
    }


    if (!this->interpolationCoefficientsShared) {
        deltar->GridRebuilt();
        delta1->GridRebuilt();
        delta2->GridRebuilt();
        deltar->SetCoefficient(this->fr);
        delta1->SetCoefficient(this->f1);
        delta2->SetCoefficient(this->f2);

        rebuilt = true;
    }

    // TODO: find condition for when to allocate these
    this->AllocateDifferentiationCoefficients();
    
    return rebuilt;
}

/**
 * Add additional damping of the flux limiter schemes 
 * as iteration in non-linear solver becomes large.
 * Adds an additional damping factor that linearly goes from 1 
 * at iteration=itThresh to minDamping at iteration=itMax.
 */
void AdvectionTerm::RebuildFluxLimiterDamping(const real_t t, const real_t dt) {
    if(withDynamicFluxLimiterDamping){
        real_t minDamping = 0.8;
        len_t itMax = 100;
        len_t itThresh = 30;

        // Manually count iteration number indirectly
        if((this->t_prev==t) && (this->dt_prev==dt))
            iteration +=1;
        else {
            this->iteration = 1;
            dampingWithIteration = 1.0;
        }
        if(this->iteration>itThresh)
            dampingWithIteration = std::max(minDamping, 
                1.0 - ((1.0-minDamping)*(iteration-itThresh))/(itMax-itThresh));
        this->t_prev = t;
        this->dt_prev = dt;
    }
}

/**
 * Rebuild the interpolation coefficients.
 *
 * drr: R-R diffusion coefficient (may be nullptr).
 * d11: P1-P1 diffusion coefficient (may be nullptr).
 * d22: P2-P2 diffusion coefficient (may be nullptr).
 */
void AdvectionTerm::RebuildInterpolationCoefficients(
    UnknownQuantityHandler* uqty,
    real_t **drr, real_t **d11, real_t **d22
) {
    deltar->SetCoefficient(this->fr, drr, uqty,  dampingWithIteration*fluxLimiterDampingFactor);
    delta1->SetCoefficient(this->f1, d11, uqty, dampingWithIteration*fluxLimiterDampingFactor);
    delta2->SetCoefficient(this->f2, d22, uqty, dampingWithIteration*fluxLimiterDampingFactor);
}

/**
 * Set all advection coefficients to zero.
 */
void AdvectionTerm::ResetCoefficients() {
    const len_t
        nr = this->grid->GetNr();

    for (len_t ir = 0; ir < nr+1; ir++) {
        // XXX here we assume that all momentum grids are the same
        const len_t np2 = this->grid->GetMomentumGrid(0)->GetNp2();
        const len_t np1 = this->grid->GetMomentumGrid(0)->GetNp1();

        len_t N = np1*np2;
        for (len_t idx = 0; idx < N; idx++)
                this->fr[ir][idx]  = 0;
    }

    for (len_t ir = 0; ir < nr; ir++) {
        const len_t np2 = this->grid->GetMomentumGrid(ir)->GetNp2();
        const len_t np1 = this->grid->GetMomentumGrid(ir)->GetNp1();

        len_t N = (np1+1)*np2;
        for (len_t idx = 0; idx < N; idx++)
                this->f1[ir][idx]  = 0;
        for (len_t j = 0; j < np2; j++)        
            this->f1pSqAtZero[ir][j] = 0;
        N = np1*(np2+1);
        for (len_t idx = 0; idx < N; idx++)
            this->f2[ir][idx]  = 0;
    }
}

/**
 * Set all differentiation coefficients to zero.
 */
void AdvectionTerm::ResetDifferentiationCoefficients() {
    len_t nMultiples = GetMaxNumberOfMultiplesJacobian();

    const len_t
        nr = this->grid->GetNr();

    for(len_t n=0; n<nMultiples; n++){
        for (len_t ir = 0; ir < nr+1; ir++) {
            // XXX here we assume that all momentum grids are the same
            const len_t np2 = this->grid->GetMomentumGrid(0)->GetNp2();
            const len_t np1 = this->grid->GetMomentumGrid(0)->GetNp1();

            len_t irn = ir+n*(nr+1);
            len_t N = np2*np1;
            for (len_t idx = 0; idx<N; idx++) 
                this->dfr[irn][idx] = 0;
        }

        for (len_t ir = 0; ir < nr; ir++) {
            const len_t np2 = this->grid->GetMomentumGrid(ir)->GetNp2();
            const len_t np1 = this->grid->GetMomentumGrid(ir)->GetNp1();

            len_t irn = ir + n*nr;

            len_t N = np2*(np1+1);
            for (len_t idx = 0; idx<N; idx++) 
                this->df1[irn][idx] = 0;

            N = (np2+1)*np1;
            for (len_t idx = 0; idx<N; idx++) 
                this->df2[irn][idx] = 0;

            for (len_t j = 0; j < np2; j++)
                this->df1pSqAtZero[irn][j] = 0;
        }
    }
}

/**
 * Sets the Jacobian matrix for the specified block
 * in the given matrix.
 *
 * uqtyId:  ID of the unknown quantity which the term
 *          is applied to (block row).
 * derivId: ID of the quantity with respect to which the
 *          derivative is to be evaluated.
 * jac:     Jacobian matrix block to populate.
 * x:       Value of the unknown quantity.
 */
bool AdvectionTerm::SetJacobianBlock(
    const len_t uqtyId, const len_t derivId, Matrix *jac, const real_t* x
) {
    bool contributes = (uqtyId == derivId);
    interp_mode = AdvectionInterpolationCoefficient::AD_INTERP_MODE_JACOBIAN;
    if ( (uqtyId == derivId) && !this->coefficientsShared)
        this->SetMatrixElements(jac, nullptr);
    
   /**
    * Check if derivId is one of the id's that contribute
    * to this advection coefficient 
    */
    len_t nMultiples;
    if(!HasJacobianContribution(derivId, &nMultiples))
        return contributes;
    else
        contributes = true;
    

    // TODO: allocate differentiation coefficients in a more logical location
    if(df1 == nullptr)
        AllocateDifferentiationCoefficients();

    // Set partial advection coefficients for this advection term 
    SetPartialAdvectionTerm(derivId, nMultiples);

    for(len_t n=0; n<nMultiples; n++){
        SetPartialJacobianContribution(0, JACOBIAN_SET_CENTER, n, jac, x);
        // Only interior radial faces can couple different radii. Each
        // multiple stores all its faces contiguously, including both ends.
        const auto faces = dfr + n*(nr+1);
        if (std::all_of(faces[1], faces[nr], [](real_t v){ return v == 0; }))
            continue;

        SetPartialJacobianContribution(-1,JACOBIAN_SET_LOWER, n, jac, x);
        SetPartialJacobianContribution(+1,JACOBIAN_SET_UPPER, n, jac, x);
    }

    return contributes;
}


/**
 * Sets one of the diagonals in the jacobian block.
 */
void AdvectionTerm::SetPartialJacobianContribution(int_t diagonalOffset, jacobian_interp_mode set_mode, len_t n, Matrix *jac, const real_t *x){
        ResetJacobianColumn();
        SetVectorElements(JacobianColumn, x, dfr+n*(nr+1),
                            df1+n*nr, df2+n*nr, df1pSqAtZero+n*nr, set_mode);

    // A distribution which is initially zero can acquire a local
    // electric-field derivative after PETSc has packed the rows.
    MatInfo info;
    const bool reserve = reserveLocalColumn && diagonalOffset == 0 &&
        grid->GetNCells() >= 200000 && !MatGetInfo(jac->mat(), MAT_LOCAL, &info) &&
        info.assemblies == 0;
    len_t offset = 0;
    for (len_t ir = 0; ir < nr; ir++) {
        const len_t m = n1[ir]*n2[ir];
        if ((ir == 0 && diagonalOffset == -1) || ir + diagonalOffset >= nr) {
            offset += m;
            continue;
        }
        const len_t col = n*nr + ir + diagonalOffset;
        if (reserve) {
            PetscInt c = col;
            const PetscScalar zero = 0;
            for (len_t k = 0; k < m; ++k)
                if (JacobianColumn[offset+k] == 0)
                    jac->SetRow(offset+k, 1, &c, &zero, ADD_VALUES);
        }
        jac->SetColumn(
            offset, col, m, JacobianColumn + offset
        );

        offset += m;
    }
}


/**
 * Sets the jacobian helper vector to zero
 */
void AdvectionTerm::ResetJacobianColumn(){
    const len_t N = grid->GetNCells();
    for(len_t i=0; i<N; i++)
        JacobianColumn[i] = 0;
}

/**
 * Build the matrix elements for this operator.
 *
 * mat: Matrix to build elements of.
 * rhs: Right-hand-side of equation (not used).
 */
void AdvectionTerm::SetMatrixElements(Matrix *mat, real_t*) {
    jacobian_interp_mode set = NO_JACOBIAN;
    mat->BeginBufferedSet(ADD_VALUES, (PetscInt)this->GetNumberOfNonZerosPerRow());

    // A flat TCDF profile can drop an immediate p1 neighbour. A change
    // of upwind direction can also activate the opposite outer neighbour.
    // Reserve both p1 directions even on modest multi-radius grids.
    constexpr len_t minCells = 200000;
    bool reserveP1 = false;
    if (interp_mode == AdvectionInterpolationCoefficient::AD_INTERP_MODE_JACOBIAN &&
        grid->GetNr() > 1 &&
        delta1->HasWideJacobianStencil()) {
        MatInfo info;
        if (!MatGetInfo(mat->mat(), MAT_LOCAL, &info))
            reserveP1 = (info.assemblies == 0);
    }

    const bool reserveP2 = reserveP1 && grid->GetNCells() >= minCells && delta2->HasWideJacobianStencil();
    auto insert = [mat, reserveP1](PetscInt row, PetscInt col, PetscScalar v, bool p1Neighbour) {
        if (reserveP1 && p1Neighbour && v == 0)
            mat->SetRow(row, 1, &col, &v, ADD_VALUES); // SetElement skips zeros
        else
            mat->SetElement(row, col, v);
    };
    #define f(K,I,J,V) insert(row, offset + ((K)-ir)*np2*np1 + (J)*np1 + (I), (V), \
                             (I)+1 == i || (I) == i+1 || \
                             (I)+2 == i || (I) == i+2 || \
                             (reserveP2 && ((J)+1 == j || (J) == j+1 || \
                                ((J)+2 == j && F2(ir,i,j,f2) > 0) || \
                                ((J) == j+2 && F2(ir,i,j+1,f2) < 0))))
    #   include "AdvectionTerm.set.cpp"
    #undef f
    mat->EndBufferedSet();
}


/**
 * Instead of building a linear operator (matrix) to apply to a vector
 * 'x', this routine builds immediately the resulting vector.
 *
 * vec: Vector to set elements of.
 * x:   Input x vector.
 */
void AdvectionTerm::SetVectorElements(real_t *vec, const real_t *x) {
    this->SetVectorElements(vec, x, this->fr, this->f1, this->f2, this->f1pSqAtZero);
}
void AdvectionTerm::SetVectorElements(
    real_t *vec, const real_t *x, const real_t *const* fr, const real_t *const* f1, 
    const real_t *const* f2, const real_t *const* f1pSqAtZero, jacobian_interp_mode set
) {
    interp_mode = AdvectionInterpolationCoefficient::AD_INTERP_MODE_FULL;
    #define f(K,I,J,V) vec[row] += (V)*x[offset+((K)-ir)*np2*np1 + (J)*np1 + (I)]
    #   include "AdvectionTerm.set.cpp"
    #undef f
}

/**
 * Save a list of the AdvectionTerm coefficients to a file,
 * specified by the given SFile object.
 */
void AdvectionTerm::SaveCoefficientsSFile(const std::string& filename) {
    SFile *sf = SFile::Create(filename, SFILE_MODE_WRITE);
    SaveCoefficientsSFile(sf);
    sf->Close();
}
void AdvectionTerm::SaveCoefficientsSFile(SFile *sf) {
    sfilesize_t dims[3];
    // XXX here we assume that all momentum grids are the same
    const sfilesize_t
        nr = this->grid->GetNr(),
        n1 = this->grid->GetMomentumGrid(0)->GetNp1(),
        n2 = this->grid->GetMomentumGrid(0)->GetNp2();

    if (this->fr != nullptr) {
        dims[0]=nr+1; dims[1]=n2; dims[2]=n1;
        sf->WriteMultiArray("Fr", this->fr[0], 3, dims);
    }
    if (this->f2 != nullptr) {
        dims[0]=nr; dims[1]=n2+1; dims[2]=n1;
        sf->WriteMultiArray("F2", this->f2[0], 3, dims);
    }
    if (this->f1 != nullptr) {
        dims[0]=nr; dims[1]=n2; dims[2]=n1+1;
        sf->WriteMultiArray("F1", this->f1[0], 3, dims);
    }
}

