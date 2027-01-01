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
    enum class Method { PLAIN = 0, FORWARD = 1, MOMENTS = 2, AUTO = 3 };
    struct Feedback {
        Method method = Method::PLAIN;
        Method preferred = Method::PLAIN;
        // Global fluid coordinates in the assembled Newton system.
        std::vector<PetscInt> columns, rows;
    };

    struct Result {
        Status status = Status::UNSUPPORTED;
        int iterations = 0, method = -1, attempts = 0;
        double backwardError = -1, relativeResidual = -1;
    };

    // The correction is committed only on convergence. A and b remain unchanged.
    // A is already preconditioned. With both weights, b and x are in
    // physical units. Otherwise they use the original linear coordinates.
    Result TrySolve(Mat A, Vec b, Vec x, const std::vector<Surface> &,
        Vec left = nullptr, Vec right = nullptr,
        const Feedback & = {});
} // namespace DREAM::KineticPreconditioner
#endif
