/**
 * This boundary condition ensures that the trapped region is handled correctly
 * in kinetic simulations using toroidal geometry. The B.C. resets the equation
 * at f(xi0) corresponding -xi_T <= xi0 < 0 so that this region is exactly
 * governed by the equation f(-xi0) = f(xi0) at 0 < -xi0 <= xi_T.
 * The radial stencils deposit their fluxes directly in the independent
 * rows. This condition transfers only the pitch flux at the boundary.
 * NOTE: Only the diagonal is reset, and the implementations of individual
 *       other equation terms must make sure that other elements are not set
 */

#include <functional>
#include "FVM/FVMException.hpp"
#include "FVM/Equation/BoundaryConditions/PXiInternalTrapping.hpp"


using namespace DREAM::FVM;
using namespace DREAM::FVM::BC;
using namespace std;


/**
 * Constructor.
 */
PXiInternalTrapping::PXiInternalTrapping(
    Grid *g, Operator *oprtr
) : PXiAdvectionDiffusionBoundaryCondition(g, oprtr) {
    
    SetName("PXiInternalTrapping");

    this->LocateTrappedRegion();
}

/**
 * Destructor.
 */
PXiInternalTrapping::~PXiInternalTrapping() {
    this->DeallocateTrappedIndices();
}

/**
 * Deallocate memory for the 'trappedNegXi_indices' array.
 */
void PXiInternalTrapping::DeallocateTrappedIndices() {
    len_t nr = this->grid->GetNr();
    for (len_t ir = 0; ir < nr; ir++) {
        delete [] trappedNegXi_indices[ir];
        delete [] trappedPosXi_indices[ir];
    }

    delete [] trappedNegXi_indices;
    delete [] trappedPosXi_indices;
    delete [] nTrappedNegXi_indices;

    delete [] rowsToReset;

    this->trappedNegXi_indices = nullptr;
    this->trappedPosXi_indices = nullptr;
    this->nTrappedNegXi_indices = nullptr;
    this->rowsToReset = nullptr;
}

/**
 * Method which is called after the grid has been rebuilt.
 */
bool PXiInternalTrapping::GridRebuilt() {
    this->LocateTrappedRegion();
    return PXiAdvectionDiffusionBoundaryCondition::GridRebuilt();
}

/**
 * Construct the array 'trappedNegXi_indices', which contains indices to the
 * points of xi0 which are located inside the trapped region, and which have
 * xi0 < 0 (i.e. those points which should be copied from the points with
 * xi0 > 0).
 */
void PXiInternalTrapping::LocateTrappedRegion() {
    if (this->trappedNegXi_indices != nullptr)
        this->DeallocateTrappedIndices();

    len_t nr = this->grid->GetNr();
    this->trappedNegXi_indices  = new PetscInt*[nr];
    this->trappedPosXi_indices  = new PetscInt*[nr];
    this->nTrappedNegXi_indices = new PetscInt[nr];

    this->nRowsToReset = 0;
    // Count number of xi0 cells with upper (pitch) cell face inside [-xi_T, 0]
    for (len_t ir = 0; ir < nr; ir++) {
        auto mg = this->grid->GetMomentumGrid(ir);
        const PetscInt nXi  = mg->GetNp2();
        const PetscInt nP   = mg->GetNp1();

        this->nTrappedNegXi_indices[ir] = 0;
        PetscInt minidx = nXi;

        for (PetscInt j = 0; j < nXi; j++){
            if (this->grid->IsNegativePitchTrappedIgnorableCell(ir,j)) {
                this->nTrappedNegXi_indices[ir]++;
                if (j < minidx)
                    minidx = j;
            }
        }

        // XI INDICES

        // Populate index array (later to be passed to the PETSc Mat API)...
        this->trappedNegXi_indices[ir] = new PetscInt[this->nTrappedNegXi_indices[ir]];
        for (PetscInt i = 0; i < this->nTrappedNegXi_indices[ir]; i++)
            this->trappedNegXi_indices[ir][i] = minidx + i;

        this->trappedPosXi_indices[ir] = new PetscInt[this->nTrappedNegXi_indices[ir]];
        for (PetscInt i = 0; i < this->nTrappedNegXi_indices[ir]; i++)
            this->trappedPosXi_indices[ir][i] = grid->GetMirroredPitchIndex(ir, trappedNegXi_indices[ir][i]);

        this->nRowsToReset += nP*nTrappedNegXi_indices[ir];
    }

    // create large index vector for rows to reset 
    this->rowsToReset = new PetscInt[nRowsToReset];
    len_t offset=0;
    for (len_t ir = 0, it = 0; ir < nr; ir++) {
        len_t nP = grid->GetNp1(ir);
        len_t nXi = grid->GetNp2(ir);
        for(PetscInt j=0; j<nTrappedNegXi_indices[ir]; j++){
            len_t indXi = offset + nP*trappedNegXi_indices[ir][j];
            for (len_t i = 0; i < nP; i++, it++) 
                rowsToReset[it] = indXi + i;
        }
        offset += nP*nXi;
    }
}

/**
 * Rebuild this boundary condition (not used).
 */
bool PXiInternalTrapping::Rebuild(const real_t, UnknownQuantityHandler*) { return false; }

/**
 * Add elements to the Jacobian.
 */
bool PXiInternalTrapping::AddToJacobianBlock(
    const len_t uqtyId, const len_t derivId, Matrix *jac, const real_t *x
) {
    bool contributes = false;
    if (uqtyId == derivId){
        interp_mode = AdvectionInterpolationCoefficient::AD_INTERP_MODE_JACOBIAN;
        this->AddToMatrixElements(jac, nullptr);
        contributes = true;
    }
    // Handle derivatives of coefficients (we assume that the coefficients
    // do not depend on the distribution functions...)
    else
        contributes |=
            this->PXiAdvectionDiffusionBoundaryCondition::AddPartialJacobianContributions(
                uqtyId, derivId, jac, x, false
            );

    return contributes;
}

/**
 * Add elements to the linear operator matrix.
 */
void PXiInternalTrapping::AddToMatrixElements(Matrix *mat, real_t*) {
    const real_t *const* Ax  = this->oprtr->GetAdvectionCoeff2();
    const real_t *const* Dxp = this->oprtr->GetDiffusionCoeff21();
    const real_t *const* Dxx = this->oprtr->GetDiffusionCoeff22();

    this->_addElements([&mat](const len_t I, const len_t J, const real_t V) {
        mat->SetElement(I, J, V);
    }, Ax, Dxp, Dxx);
}

/**
 * Add elements to the function vector.
 */
void PXiInternalTrapping::AddToVectorElements_c(
    real_t *vec, const real_t *f,
    const real_t *const*, const real_t *const*,
    const real_t *const* df2, const real_t *const*,
    const real_t *const*, const real_t *const*,
    const real_t *const* dd21, const real_t *const* dd22,
    jacobian_interp_mode set_mode
) {
    if (set_mode == JACOBIAN_SET_LOWER || set_mode == JACOBIAN_SET_UPPER)
        return;

    this->interp_mode = AdvectionInterpolationCoefficient::AD_INTERP_MODE_FULL;
    this->_addElements([&vec,&f](const len_t I, const len_t J, const real_t V) {
        vec[I] += V*f[J];
    }, df2, dd21, dd22, set_mode != NO_JACOBIAN);
}

/**
 * Internal routine for adding fluxes to matrix or vector. The purpose
 * of this routine is to add the flux from f(-xi_T^-}) to f(+xi_T^+),
 * i.e. from just _outside_ the trapped region at negative xi0, to just
 * _inside_ the trapped region at positive xi0.
 */
void PXiInternalTrapping::_addElements(
    function<void(const len_t, const len_t, const real_t)> f,
    const real_t *const* cAx, const real_t *const* cDxp, const real_t *const* cDxx, bool partial
) {
    const len_t nr = this->grid->GetNr();

    len_t offset = 0;
    for (len_t ir = 0; ir < nr; ir++) {
        auto mg = this->grid->GetMomentumGrid(ir);
        const len_t np  = mg->GetNp1();
        const len_t nxi = mg->GetNp2();

        const real_t
            *Vp     = this->grid->GetVp(ir),
            *Vp_f2  = this->grid->GetVp_f2(ir),
            *dp_f   = mg->GetDp1(),
            *dxi0   = mg->GetDp2(),
            *dxi0_f = mg->GetDp2_f();

        const real_t *Ax  = (cAx!=nullptr  ? cAx[ir] : nullptr);
        const real_t *Dxx = (cDxx!=nullptr ? cDxx[ir] : nullptr);
        const real_t *Dxp = (cDxp!=nullptr ? cDxp[ir] : nullptr);

        if (grid->HasTrappedPassingFaces() && grid->GetPassingFacePlus(ir)) {
            if (Dxp)
                for (len_t i=0; i<np; i++)
                    if (Dxp[grid->GetPassingFaceMinus(ir)*np+i] || Dxp[grid->GetPassingFacePlus(ir)*np+i])
                        throw FVMException("Mixed pitch-momentum diffusion at an exact trapped-passing face is unsupported.");
            AddJunction(f,ir,offset,Ax,Dxx,partial);
        } else if (this->nTrappedNegXi_indices[ir]) {
            // indices indicating in which cells to mirror pitch fluxes
            len_t jm = trappedNegXi_indices[ir][0];
            len_t jp = trappedPosXi_indices[ir][0];

            // Iterate over all p and set the fluxes...
            for (len_t i = 0; i < np; i++) {
                const len_t idxm = jm*np + i;
                const len_t idxp = jp*np + i;

                // XI ADVECTION
                real_t S_i;
                if (Ax != nullptr) {
                    S_i = Ax[idxm] * Vp_f2[idxm] / (Vp[idxp]*dxi0[jp]);
                    AdvectionInterpolationCoefficient *delta2 = oprtr->GetInterpolationCoeff2();
                    const real_t *delta = delta2->GetCoefficient(ir, i, jm, interp_mode);
                    for (len_t n, k = delta2->GetKmin(jm, &n); k <= delta2->GetKmax(jm, nxi); k++, n++)
                        f(offset+idxp, offset+k*np+i, -S_i * delta[n]);
                }

                // XI-XI DIFFUSION
                if (jm > 0 && Dxx != nullptr) {
                    S_i = Dxx[idxm] * Vp_f2[idxm] / (Vp[idxp]*dxi0[jp]*dxi0_f[jm-1]);

                    f(offset+idxp, offset+jm*np+i,     +S_i);
                    f(offset+idxp, offset+(jm-1)*np+i, -S_i);
                }

                // XI-P DIFFUSION
                if (jm > 0 && (i > 0 && i < np-1) && Dxp != nullptr) {
                    S_i = Dxp[idxm] * Vp_f2[idxm] / (Vp[idxp]*dxi0[jp]*(dp_f[i]+dp_f[i-1]));

                    f(offset+idxp, offset+(jm-1)*np+i+1, +S_i);
                    f(offset+idxp, offset+jm*np+i+1,     +S_i);
                    f(offset+idxp, offset+(jm-1)*np+i-1, -S_i);
                    f(offset+idxp, offset+jm*np+i-1,     -S_i);
                }
            }
        }

        offset += np*nxi;
    }
}

/**
 * Eliminate a common trace f* at the three-way junction. Orient each
 * integrated flux away from it: Gamma_s = c_s f* - d_s f_s. The residual
 * of the receiving cell gets -Gamma_s divided by its own inventory.
 *
 * In a partial Jacobian call Ax and Dxx are coefficient derivatives.
 * Differentiate the trace using the TOTAL coefficients on the operator.
 */
void PXiInternalTrapping::AddJunction(
    const function<void(len_t,len_t,real_t)>& add, len_t ir, len_t offset,
    const real_t *Ax, const real_t *Dxx, bool partial
) const {
    const auto *mg = grid->GetMomentumGrid(ir);
    const len_t np = mg->GetNp1();
    const len_t jm = grid->GetPassingFaceMinus(ir), jp = grid->GetPassingFacePlus(ir);
    const len_t j[] = {jp,jm-1,jp-1};  // passing +, passing -, folded trapped
    const real_t *dx = mg->GetDp2(), *V = grid->GetVp(ir);
    const real_t g[] = {2/dx[j[0]],2/dx[j[1]],4/dx[j[2]]};
    // Flux limiters use a one-sided upwind flux at this branch point.
    const bool upwind = oprtr->GetInterpolationCoeff2()->GetInterpolationMethod()
        != AdvectionInterpolationCoefficient::AD_INTERP_CENTRED;
    const real_t *A = oprtr->GetAdvectionCoeff2(ir);
    const real_t *D = oprtr->GetDiffusionCoeff22(ir);

    for (len_t i=0; i<np; i++) {
        const len_t m = jm*np+i, p = jp*np+i;
        // The odd electric contribution cancels on the trapped orbit.
        // The even radiation and diffusion contributions count both legs.
        const real_t a[] = {A[p],-A[m],A[m]-A[p]};
        const real_t ap = Ax ? Ax[p] : 0, am = Ax ? Ax[m] : 0;
        const real_t da[] = {ap,-am,am-ap};
        const real_t diffusion = Dxx ? Dxx[p] : 0;

        real_t c[3], d[3], dc[3], dd[3], w[3];
        real_t sum = 0, dsum = 0;
        for (len_t s=0; s<3; s++) {
            const bool incoming = upwind && a[s]<0;
            c[s] = g[s]*D[p] + (incoming ? 0 : a[s]);
            d[s] = g[s]*D[p] - (incoming ? a[s] : 0);
            dc[s] = g[s]*diffusion + (incoming ? 0 : da[s]);
            dd[s] = g[s]*diffusion - (incoming ? da[s] : 0);
            sum += d[s];
            dsum += dd[s];
        }
        // sum(c)=sum(d). For centred advection cancel D analytically,
        // retaining the continuous limit as D goes to zero.
        if (upwind && !sum)
            continue;
        for (len_t s=0; s<3; s++)
            w[s] = upwind ? d[s]/sum : g[s]/(g[0]+g[1]+g[2]);

        for (len_t s=0; s<3; s++) {
            const len_t row = j[s]*np+i;
            for (len_t k=0; k<3; k++) {
                const real_t dw = partial && upwind ? (dd[k]-w[k]*dsum)/sum : 0;
                const real_t value = (s==k ? dd[s] : 0) - dc[s]*w[k] - c[s]*dw;
                add(offset+row, offset+j[k]*np+i, value/(V[row]*dx[j[s]]));
            }
        }
    }
}

/**
 * Reset the rows of the jacobian corresponding to -xi_T <= xi0 < 0.
 */
bool PXiInternalTrapping::SetJacobianBlock(
    const len_t uqtyId, const len_t derivId, Matrix *jac, const real_t*
) {
    if (uqtyId == derivId)
        this->SetMatrixElements(jac, nullptr);
    
    return (uqtyId == derivId);
}

/**
 * Reset the rows of the matrix corresponding to -xi_T <= xi0 < 0
 * and set f(xi0) = f(-xi0) in this region.
 */
void PXiInternalTrapping::SetMatrixElements(
    Matrix *mat, real_t *rhs
) {
    // override diagonal and reset rhs in trapped region
    mat->SetDiagonalConstant(nRowsToReset, rowsToReset, -1.0);
    if(rhs != nullptr)
        for(len_t it=0; it<nRowsToReset; it++)
            rhs[rowsToReset[it]] = 0;
    
    const len_t nr = this->grid->GetNr();
    len_t offset = 0;
    // Iterate over all rows with -xi_T <= xi0 < 0.
    for (len_t ir = 0; ir < nr; ir++) {
        // NOTE: Must be 'INSERT_VALUES' since we called 'SetDiagonalConstant(...)' 
        // above and didn't call 'PartialAssemble()' after...
        offset += this->_setElements(
            ir, offset,
            [&mat](const len_t I, const len_t J, const real_t v)
            { mat->SetElement(I, J, v, INSERT_VALUES); }
        );
    }
}

/**
 * Reset the elements of the vector corresponding to -xi_T <= xi0 < 0
 * and set f(xi0) = f(-xi0) in this region.
 */
void PXiInternalTrapping::SetVectorElements(real_t *vec, const real_t *f) {
    const len_t nr = this->grid->GetNr();
    len_t offset = 0;

    // Reset elements corresponding to -xi_T <= xi0 < 0
    for(len_t it=0; it<nRowsToReset; it++)
        vec[rowsToReset[it]] = -f[rowsToReset[it]];

    // Iterate over all rows with -xi_T <= xi0 < 0.
    for (len_t ir = 0; ir < nr; ir++) {
        offset += this->_setElements(
            ir, offset,
            [&vec,&f](const len_t I, const len_t J, const real_t v) { vec[I] += v*f[J]; }
        );
    }
}

/**
 * Internal routine used for setting f(xi0) = f(-xi0) in the region
 * xi_T <= xi0 < 0.
 *
 * offset: Offset of the current radial coordinate.
 * f:      Function which sets the element.
 */
len_t PXiInternalTrapping::_setElements(
    const len_t ir, const len_t offset,
    function<void(const len_t, const len_t, const real_t)> f
) {
    PetscInt nidcs = this->nTrappedNegXi_indices[ir];
    PetscInt *idcs = this->trappedNegXi_indices[ir];
    // Set the row to f(xi0) = f(-xi0)
    auto mg = this->grid->GetMomentumGrid(ir);
    const len_t np  = mg->GetNp1();
    const len_t nxi = mg->GetNp2();
    const real_t *xi0 = mg->GetP2();
    
    for (PetscInt j = 0; j < nidcs; j++) {
        const len_t J  = idcs[j];
        const len_t pJ = this->trappedPosXi_indices[ir][j];

        // interpolate in the direction of the closest grid point
        int_t interpolationDirection;
        if( xi0[pJ] > - xi0[J])
            interpolationDirection = -1;
        else 
            interpolationDirection = 1;

        // Interpolation coefficient (xi0[J] is negative)
        real_t delta =
            (pJ == nxi-1) ?
                1.0 :
                (-xi0[J] - xi0[pJ]) / (xi0[pJ+interpolationDirection] - xi0[pJ]);
        // set nearly vanishing elements to identically zero to reduce nnz
        if(fabs(1-delta)<100*realeps)
            delta=1.0;
        else if (fabs(delta)<100*realeps)
            delta=0.0;

        // Avoid overwriting diagonal
        if (pJ+interpolationDirection == J)
            delta = 0;

        for (len_t i = 0; i < np; i++) {
            f(offset + J*np + i, offset + pJ*np + i, 1-delta);

            if (pJ+1 < nxi-1 && delta != 0)
                f(offset + J*np + i, offset + (pJ+interpolationDirection)*np + i, delta);
        }
    }

    return np*nxi;
}
