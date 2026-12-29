/** Exercise the preconditioner on small systems with known solutions. */
#include "KineticPreconditioner.hpp"
#include "DREAM/Solver/KineticPreconditioner.hpp"
#include <cmath>
#include <limits>

using namespace DREAM::KineticPreconditioner;

namespace {
    struct Problem {
        static constexpr PetscInt n = 54;
        Mat A;
        Vec x, b, exact;
        const std::vector<Surface> surfaces;

        Problem(PetscInt np = 6, PetscInt nxi = 4) : surfaces{{1, np, nxi}, {26, np, nxi}} {
            MatCreateSeqAIJ(PETSC_COMM_SELF, n, n, n, nullptr, &A);
            MatSetOption(A, MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_FALSE);
            MatCreateVecs(A, &x, &b);
            VecDuplicate(b, &exact);
            PetscScalar *p;
            VecGetArray(exact, &p);
            for (PetscInt i = 0; i < n; i++) {
                Set(i, i, 1);
                p[i] = 1.0 + i / 64.0;
            }
            p[52] = p[53] = 0;
            VecRestoreArray(exact, &p);
            Assemble();
        }

        ~Problem() {
            VecDestroy(&exact);
            VecDestroy(&b);
            VecDestroy(&x);
            MatDestroy(&A);
        }

        void Set(PetscInt i, PetscInt j, double v) { MatSetValue(A, i, j, v, INSERT_VALUES); }

        void Assemble() {
            MatAssemblyBegin(A, MAT_FINAL_ASSEMBLY);
            MatAssemblyEnd(A, MAT_FINAL_ASSEMBLY);
            MatMult(A, exact, b);
        }

        bool Accept() {
            Assemble();
            VecSet(x, -7);
            const auto info = TrySolve(A, b, x, surfaces);
            VecAXPY(x, -1, exact);
            PetscReal err;
            VecNorm(x, NORM_INFINITY, &err);
            return info.status == Status::CONVERGED && info.iterations > 0 && info.backwardError <= 5e-14 &&
                   info.relativeResidual <= 5e-8 && err < 2e-12;
        }

        bool Reject(const std::vector<Surface> &layout, Status reason) {
            Mat A0;
            Vec b0, x0;
            VecSet(x, -7);
            VecDuplicate(x, &x0);
            VecDuplicate(b, &b0);
            VecCopy(x, x0);
            VecCopy(b, b0);
            MatDuplicate(A, MAT_COPY_VALUES, &A0);
            const auto info = TrySolve(A, b, x, layout);
            PetscBool sameA, sameB, sameX;
            MatEqual(A, A0, &sameA);
            VecEqual(x, x0, &sameX);
            VecEqual(b, b0, &sameB);
            MatDestroy(&A0);
            VecDestroy(&b0);
            VecDestroy(&x0);
            return info.status == reason && sameA && sameB && sameX;
        }
    };
} // namespace

bool DREAMTESTS::_DREAM::KineticPreconditioner::Run(bool) {
    Problem p;
    // Two kinetic surfaces separated by a fluid equation. Include pitch
    // mirrors, mixed derivatives, a trace equation and two-way feedback.
    for (auto s : p.surfaces) {
        for (int i = 0; i < 24; i++) {
            const auto j = s.first + i;
            if (i % 6 < 4)
                p.Set(j, j + 2, -0.05);
            if (i >= 6)
                p.Set(j, j - 6, -0.13);
            if (i < 18)
                p.Set(j, j + 6, 0.07);
            p.Set(j, 25, 0.02);
            p.Set(0, j, -0.01);
        }
        p.Set(s.first, s.first + 18, -1);
        p.Set(s.first + 21, s.first + 3, 0.2);
    }
    p.Set(25, 0, 0.5);
    p.Set(50, 50, 1e-36);
    p.Set(50, 26, -2e-37);
    p.Set(51, 51, 0);
    p.Set(51, 25, 1);
    p.Set(25, 51, 1);
    p.Set(52, 53, -100);
    p.Set(25, 52, 1);
    if (!p.Accept())
        return false;
    // Change the graph and numbers without changing the layout.
    p.Set(1, 26, -0.04);
    p.Set(26, 1, -0.04);
    p.Set(15, 1, 0.07);
    p.Set(0, 0, 1.3);
    if (!p.Accept())
        return false;
    VecSet(p.exact, 0);
    if (!p.Accept())
        return false;

    Problem q;
    if (!q.Reject({}, Status::UNSUPPORTED) || !q.Reject({{1, 6, 4}, {24, 6, 4}}, Status::UNSUPPORTED) ||
        !q.Reject({{1, 6, 10}}, Status::UNSUPPORTED) || !q.Reject({{1, 0, 1}}, Status::UNSUPPORTED))
        return false;

    // Nonsingular system whose inter-surface stationary iteration diverges.
    q.Set(1, 26, 2);
    q.Set(26, 1, 2);
    q.Assemble();
    if (!q.Reject(q.surfaces, Status::ITERATION_LIMIT))
        return false;

    // The local momentum half-bandwidth is six. Keep the wide-stencil
    // test independent of the divergent inter-surface couplings in q.
    Problem wide(8, 3);
    wide.Set(1, 7, 0.1); // offset +6 is retained
    if (!wide.Accept())
        return false;
    wide.Set(1, 8, 0.1); // offset +7 is outside the band
    wide.Assemble();
    if (!wide.Reject(wide.surfaces, Status::BREAKDOWN))
        return false;

    // Separate kinetic and fluid breakdowns.
    q.Set(1, 1, 0);
    q.Assemble();
    if (!q.Reject(q.surfaces, Status::BREAKDOWN))
        return false;
    q.Set(1, 1, 1);
    q.Set(0, 0, 0);
    q.Assemble();
    if (!q.Reject(q.surfaces, Status::BREAKDOWN))
        return false;

    Problem overflow;
    overflow.Set(1, 1, std::numeric_limits<double>::denorm_min());
    overflow.Assemble();
    return overflow.Reject(overflow.surfaces, Status::BREAKDOWN);
}
