#ifndef _DREAM_KINETIC_PRECONDITIONER_HPP
#define _DREAM_KINETIC_PRECONDITIONER_HPP

#include <petscmat.h>
#include <vector>

namespace DREAM::KineticPreconditioner {
    // One contiguous p-fast block of the Newton system for each kinetic surface.
    struct Surface {
        PetscInt first, np, nxi;
    };

    // These values are written to solver/kinetic_status.
    enum class Status { CONVERGED = 0, UNSUPPORTED = 1, BREAKDOWN = 2, ITERATION_LIMIT = 3, SKIPPED = 4 };
    struct Result {
        Status status = Status::UNSUPPORTED;
        int iterations = 0;
        double backwardError = -1, relativeResidual = -1;
    };

    // The correction is committed only on convergence. A and b remain unchanged.
    Result TrySolve(Mat A, Vec b, Vec x, const std::vector<Surface> &);
} // namespace DREAM::KineticPreconditioner
#endif
