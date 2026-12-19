#ifndef _DREAM_KINETIC_FACTOR_HPP
#define _DREAM_KINETIC_FACTOR_HPP

#include <vector>
#include "DREAM/Solver/Solver.hpp"

namespace DREAM {
    /**
     * Factor a sequential kinetic matrix once for several right-hand sides.
     * With external primaries the last row is dense. PARDISO can eliminate
     * the sparse kinetic block first and leave that scalar in the Schur block.
     */
    class KineticFactor {
        Mat lu = nullptr;
        KSP ksp = nullptr;
        IS rows = nullptr;
        Vec rhs = nullptr, sol = nullptr;

    public:
        KineticFactor() = default;
        KineticFactor(const KineticFactor&) = delete;
        KineticFactor& operator=(const KineticFactor&) = delete;
        ~KineticFactor() {
            KSPDestroy(&ksp);
            VecDestroy(&sol);
            VecDestroy(&rhs);
            ISDestroy(&rows);
            MatDestroy(&lu);
        }

        static void Check(PetscErrorCode err) {
            if (err)
                throw SolverException("PETSc kinetic solve failed (error %d).", (int)err);
        }

        void Factor(Mat a, OptionConstants::linear_solver backend, PetscInt reservoir=-1) {
            const MPI_Comm comm = PetscObjectComm((PetscObject)a);
            Check(MatCreateVecs(a, &sol, &rhs));
            if (backend == OptionConstants::LINEAR_SOLVER_LU) {
                Check(KSPCreate(comm, &ksp));
                Check(KSPSetOperators(ksp, a, a));
                Check(KSPSetType(ksp, KSPPREONLY));
                PC pc;
                Check(KSPGetPC(ksp, &pc));
                Check(PCSetType(pc, PCLU));
                Check(PCFactorSetMatSolverType(pc, MATSOLVERPETSC));
                Check(KSPSetErrorIfNotConverged(ksp, PETSC_TRUE));
                Check(KSPSetUp(ksp));
                return;
            }

#ifdef PETSC_HAVE_MKL_PARDISO
            if (backend == OptionConstants::LINEAR_SOLVER_MKL ||
                backend == OptionConstants::LINEAR_SOLVER_MKL_SCHUR) {
                Check(MatGetFactor(a, MATSOLVERMKL_PARDISO, MAT_FACTOR_LU, &lu));
                Check(MatMkl_PardisoSetCntl(lu, 65, 1));
                if (backend == OptionConstants::LINEAR_SOLVER_MKL_SCHUR && reservoir >= 0) {
                    Check(ISCreateGeneral(comm, 1, &reservoir, PETSC_COPY_VALUES, &rows));
                    Check(MatFactorSetSchurIS(lu, rows));
                }
                Check(MatLUFactorSymbolic(lu, a, nullptr, nullptr, nullptr));
                Check(MatLUFactorNumeric(lu, a, nullptr));
                MatFactorError error;
                Check(MatFactorGetError(lu, &error));
                if (error != MAT_FACTOR_NOERROR)
                    throw SolverException("Singular kinetic correction.");
                return;
            }
#else
            (void)reservoir;
#endif
            throw SolverException("Select PETSc LU or a build with MKL PARDISO.");
        }

        void Solve(std::vector<real_t>& b, std::vector<real_t>& x, bool transpose=false) {
            Check(VecPlaceArray(rhs, b.data()));
            Check(VecPlaceArray(sol, x.data()));
            if (transpose)
                Check(ksp ? KSPSolveTranspose(ksp, rhs, sol) : MatSolveTranspose(lu, rhs, sol));
            else
                Check(ksp ? KSPSolve(ksp, rhs, sol) : MatSolve(lu, rhs, sol));
            Check(VecResetArray(sol));
            Check(VecResetArray(rhs));
        }
    };
}

#endif
