#ifndef _DREAM_FVM_MATRIX_INVERTER_MKL_HPP
#define _DREAM_FVM_MATRIX_INVERTER_MKL_HPP

#include <vector>
#include <petscksp.h>
#include "FVM/config.h"
#include "FVM/MatrixInverter.hpp"

namespace DREAM::FVM {
	class MIMKL : public MatrixInverter {
    private:
        bool verbose = false;
        const std::vector<PetscInt> schurIndices;
        len_t xn;

        // PARDISO Schur factor, kept between solves to reuse its symbolic
        // analysis while the matrix and its sparsity pattern are unchanged
        Mat schurFactor = nullptr;
        PetscObjectId schurMatrixId = 0;
        PetscObjectState schurNonzeroState = 0;

        PetscErrorCode InvertSchur(Mat, Vec, Vec);
	public:
		MIMKL(const len_t, bool verbose=false, std::vector<PetscInt> schurIndices={});
        ~MIMKL();

		virtual void Invert(Matrix*, Vec*, Vec*) override;
	};
}

#endif/*_DREAM_FVM_MATRIX_INVERTER_MKL_HPP*/
