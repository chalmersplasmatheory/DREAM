/**
 * Optional defect correction for a kinetic Newton system. Only the inverse
 * action is approximate. Test every update against the full scaled Jacobian.
 * All numeric data are specific to this call, including after a rejected step.
 */
#include "DREAM/Solver/KineticPreconditioner.hpp"
#include "DREAM/Solver/Solver.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <new>
#include <set>
#include <vector>

using namespace DREAM;
using namespace DREAM::KineticPreconditioner;

namespace {
    using Index = PetscInt;
    using Vector = std::vector<double>;

    constexpr int width = 6;
    constexpr int band = 2 * width + 1;
    constexpr int maxIterations = 24;
    constexpr int cleanupPasses = 4;
    constexpr double backwardTolerance = 5e-14;
    constexpr double relativeTolerance = 5e-8;
    constexpr double pivotFloor = 64 * std::numeric_limits<double>::epsilon();

    void Check(PetscErrorCode err) {
        if (err)
            throw SolverException("Kinetic preconditioner PETSc error %d.", static_cast<int>(err));
    }

    // Bound the squared norm of the private RHS by 2^(max_exponent-2).
    // If |F_i| < 2^f and |P_i| < 2^p then |2^k P_i F_i| <= 2^(k+f+p),
    // including rounding. Also keep both shifted diagonal weights normal.
    // Use exponents only: even max(|F|)*max(|P|) need not be representable.
    int TrialShift(Index n, const double *F, const double *P, const double *invQ) {
        using Limits = std::numeric_limits<double>;
        double maxF = 0, maxP = 0, minQ = Limits::max();
        for (Index i = 0; i < n; ++i) {
            if (!std::isfinite(F[i]) || !std::isnormal(P[i]) || !std::isnormal(invQ[i]))
                return -1;
            maxF = std::max(maxF, std::abs(F[i]));
            maxP = std::max(maxP, std::abs(P[i]));
            minQ = std::min(minQ, std::abs(invQ[i]));
        }
        if (maxF == 0)
            return 0;
        int f, p, q, logN = 0;
        std::frexp(maxF, &f);
        std::frexp(maxP, &p);
        std::frexp(minQ, &q);
        for (Index m = n-1; m > 0; m /= 2)
            ++logN;
        const int target = (Limits::max_exponent - 2 - logN) / 2;
        return std::min({target - f - p, Limits::max_exponent - 2,
            Limits::max_exponent - p, q - Limits::min_exponent});
    }

    // Borrow one assembled, zero-based SeqAIJ view. Release all PETSc views
    // before either returning to Newton or using the ordinary linear solver.
    struct System {
        Mat A;
        Vec b;
        Index n = 0;
        const Index *row = nullptr, *col = nullptr;
        const PetscScalar *value = nullptr, *original = nullptr, *rhs = nullptr;
        Vec left = nullptr, right = nullptr;
        const PetscScalar *P = nullptr, *invQ = nullptr;
        Vector scaled;
        double scale = 1;
        PetscBool done = PETSC_FALSE;

        System(Mat A, Vec b) : A(A), b(b) {}
        System(const System &) = delete;
        System &operator=(const System &) = delete;

        bool Open(Vec x) {
            PetscBool seq;
            Check(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(A), MATSEQAIJ, &seq));
            if (!seq || b == x)
                return false;
            Index m, k, l;
            Check(MatGetSize(A, &m, &k));
            Check(VecGetLocalSize(b, &l));
            if (m != k || l != m)
                return false;
            Check(VecGetLocalSize(x, &l));
            if (m != l)
                return false;
            Check(MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &row, &col, &done));
            if (!done)
                return false;
            Check(MatSeqAIJGetArrayRead(A, &value));
            Check(VecGetArrayRead(b, &original));
            rhs = original;
            return true;
        }

        bool Normalize(Vec l, Vec r) {
            Index nl, nr;
            Check(VecGetLocalSize(l, &nl));
            Check(VecGetLocalSize(r, &nr));
            if (nl != n || nr != n)
                return false;
            left = l;
            right = r;
            Check(VecGetArrayRead(left, &P));
            Check(VecGetArrayRead(right, &invQ));
            const int shift = TrialShift(n, original, P, invQ);
            if (shift < 0)
                return false;
            scale = std::ldexp(1.0, shift);
            scaled.resize(n);
            for (Index i = 0; i < n; ++i) {
                scaled[i] = original[i] * (P[i] * scale);
                if (!std::isfinite(scaled[i]) || (original[i] != 0 && scaled[i] == 0))
                    return false;
            }
            rhs = scaled.data();
            return true;
        }

        bool ToPhysical(Vector &x) const {
            // Combine both scalings before multiplying the solution, avoiding
            // an extra rounding into the subnormal range of the old coordinates.
            const double inverse = 1 / scale;
            for (Index i = 0; i < n; ++i) {
                x[i] *= invQ[i] * inverse;
                if (!std::isfinite(x[i]))
                    return false;
            }
            return true;
        }

        ~System() {
            if (invQ)
                VecRestoreArrayRead(right, &invQ);
            if (P)
                VecRestoreArrayRead(left, &P);
            if (original)
                VecRestoreArrayRead(b, &original);
            if (value)
                MatSeqAIJRestoreArrayRead(A, &value);
            if (done)
                MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &row, &col, &done);
        }

        // A guarded division, even v / (d > 0 ? d : 1), can compile to
        // a speculative 0/0 that sets FE_INVALID and rejects the trial.
        // Add one only at zero, preserving even subnormal denominators.
        static double ResidualDivisor(double d) {
            return d + (d == 0 ? 1.0 : 0.0);
        }

        bool Residual(const Vector &x, Vector &r, Result &info, bool earlyCleanup) const {
            double eta = 0, rmax = 0, bmax = 0;
            for (Index i = 0; i < n; i++) {
                double d = std::abs(rhs[i]), v = rhs[i];
                for (Index p = row[i]; p < row[i + 1]; p++) {
                    const double a = value[p] * x[col[p]];
                    v -= a;
                    d += std::abs(a);
                }
                if (!std::isfinite(v) || !std::isfinite(d) || !std::isfinite(x[i]))
                    return false;
                // In the last few corrections, avoid transferring roundoff
                // from already balanced equations into much smaller ones.
                // Only change the next preconditioner RHS. Both acceptance
                // tests below still use the full, unmodified residual v.
                // After a norm-only rejection, allow one unfiltered group
                // of passes, then resume cleanup for the final group.
                const bool cleanup = info.iterations >= maxIterations - cleanupPasses &&
                    (info.iterations < maxIterations || info.iterations >= maxIterations + cleanupPasses);
                r[i] = (cleanup || earlyCleanup) && std::abs(v) <= 8 * std::numeric_limits<double>::epsilon() * d ? 0 : v;
                // A zero denominator implies v == 0, so this row contributes zero.
                eta = std::max(eta, std::abs(v) / ResidualDivisor(d));
                bmax = std::max(bmax, std::abs(rhs[i]));
                rmax = std::max(rmax, std::abs(v));
            }
            // For a zero RHS retain the 0 (exact) or 1 (failed) convention.
            if (bmax == 0 && rmax != 0)
                rmax = 1.0;
            const double relative = rmax / ResidualDivisor(bmax);
            if (!std::isfinite(relative))
                return false;
            info.backwardError = eta;
            info.relativeResidual = relative;
            return true;
        }
    };

    // Each pitch-pitch submatrix is a narrow band in p. Retain the pitch
    // elimination graph, including nonadjacent trapped-particle constraints.
    class SurfaceLU {
        struct Block {
            Index pitch;
            int center;
        };
        struct Line {
            std::vector<Block> blocks;
            int diag = -1, stride = 0;
            size_t base = 0;
        };
        const Index start, np, nxi;
        std::vector<Line> lines;
        Vector lu;

        bool Local(Index j) const { return j >= start && j < start + np * nxi; }

        // Fill from earlier pitch lines must be visited in increasing order.
        // Bound storage even if the input contains dense nonlocal operators.
        bool Pattern(const System &a) {
            size_t count = 0;
            for (Index h = 0; h < nxi; h++) {
                std::set<Index> cols;
                const Index first = start + h * np;
                for (Index p = a.row[first]; p < a.row[first + np]; p++)
                    if (Local(a.col[p]) && a.value[p] != 0)
                        cols.insert((a.col[p] - start) / np);
                auto &line = lines[h];
                line.base = count;
                for (Index j : cols) {
                    if (j < h)
                        for (const auto &g : lines[j].blocks)
                            if (g.pitch > j)
                                cols.insert(g.pitch);
                    if (j == h)
                        line.diag = static_cast<int>(line.blocks.size());
                    if (line.stride > std::numeric_limits<int>::max() - band)
                        return false;
                    line.blocks.push_back({j, line.stride + width});
                    line.stride += band;
                    count += size_t(np) * band;
                    if (count > size_t(12) * band * np * nxi)
                        return false;
                }
                if (line.diag < 0)
                    return false;
            }
            lu.resize(count);
            return true;
        }

      public:
        explicit SurfaceLU(const Surface &s) : start(s.first), np(s.np), nxi(s.nxi), lines(nxi) {}

        bool Factor(const System &a) {
            if (!Pattern(a))
                return false;
            std::vector<int> offset(nxi);
            for (Index h = 0; h < nxi; h++) {
                const auto &line = lines[h];
                for (const auto &g : line.blocks)
                    offset[g.pitch] = g.center;

                for (Index i = 0; i < np; i++) {
                    double *r = lu.data() + line.base + size_t(i) * line.stride;
                    const Index row = start + h * np + i;
                    double largest = 0;
                    for (Index p = a.row[row]; p < a.row[row + 1]; p++) {
                        if (!Local(a.col[p]) || a.value[p] == 0)
                            continue;
                        const Index col = a.col[p] - start;
                        const Index d = col % np - i;
                        if (std::abs(d) > width)
                            return false;
                        r[offset[col / np] + d] = a.value[p];
                        largest = std::max(largest, std::abs(a.value[p]));
                    }
                    // Store unit-diagonal L and the reciprocal pivots of U.
                    for (int k = 0; k <= line.diag; k++) {
                        const auto &g = line.blocks[k];
                        const auto &upper = lines[g.pitch];
                        const int last = g.pitch == h ? -1 : width;
                        for (int d = std::max<Index>(-width, -i); d <= std::min<Index>(last, np - 1 - i);
                             d++) {
                            double &l = r[g.center + d];
                            if (l == 0)
                                continue;
                            const double *u = lu.data() + upper.base + size_t(i + d) * upper.stride;
                            l *= u[upper.blocks[upper.diag].center];
                            for (size_t t = upper.diag; t < upper.blocks.size(); t++) {
                                const auto &f = upper.blocks[t];
                                const int begin = f.pitch == g.pitch ? 1 : std::max(-width, -width - d);
                                const int end = std::min(width, width - d);
                                for (int j = begin; j <= end; j++)
                                    r[offset[f.pitch] + d + j] -= l * u[f.center + j];
                            }
                        }
                    }
                    double &pivot = r[offset[h]];
                    if (!std::isfinite(pivot) || std::abs(pivot) <= pivotFloor * largest)
                        return false;
                    pivot = 1 / pivot;
                }
            }
            return true;
        }

        // Apply L^{-1} or U^{-1} in place. The outer two indices are pitch
        // and p. Only the diagonal block needs a triangular band limit.
        template <bool forward> void Sweep(Vector &x) const {
            for (Index k = 0; k < nxi; k++) {
                const Index h = forward ? k : nxi - 1 - k;
                const auto &l = lines[h];
                const size_t end = forward ? size_t(l.diag) + 1 : l.blocks.size();
                for (Index j = 0; j < np; j++) {
                    const Index i = forward ? j : np - 1 - j;
                    double &v = x[start + h * np + i];
                    const double *r = lu.data() + l.base + size_t(i) * l.stride;
                    for (size_t b = forward ? 0 : l.diag; b < end; b++) {
                        const auto &g = l.blocks[b];
                        const int lo = std::max<Index>(-i, g.pitch == h && !forward ? 1 : -width);
                        const int hi = std::min<Index>(np - 1 - i, g.pitch == h && forward ? -1 : width);
                        const Index base = start + g.pitch * np + i;
                        for (int d = lo; d <= hi; d++)
                            v -= r[g.center + d] * x[base + d];
                    }
                    if (!forward)
                        v *= r[l.blocks[l.diag].center];
                }
            }
        }

        // Solve U^T and then L^T by scattering along the same packed rows.
        template <bool upper> void Transpose(Vector &x) const {
            for (Index k = 0; k < nxi; k++) {
                const Index h = upper ? k : nxi - 1 - k;
                const auto &l = lines[h];
                for (Index j = 0; j < np; j++) {
                    const Index i = upper ? j : np - 1 - j;
                    double &v = x[start + h * np + i];
                    const double *r = lu.data() + l.base + size_t(i) * l.stride;
                    if (upper)
                        v *= r[l.blocks[l.diag].center];
                    const size_t end = upper ? l.blocks.size() : size_t(l.diag) + 1;
                    for (size_t b = upper ? l.diag : 0; b < end; b++) {
                        const auto &g = l.blocks[b];
                        const int lo = std::max<Index>(-i, g.pitch == h && upper ? 1 : -width);
                        const int hi = std::min<Index>(np - 1 - i, g.pitch == h && !upper ? -1 : width);
                        const Index base = start + g.pitch * np + i;
                        for (int d = lo; d <= hi; d++)
                            x[base + d] -= r[g.center + d] * v;
                    }
                }
            }
        }
    };

    // One slot per selected quantity that actually touches a surface.
    // Reuse storage between disjoint surfaces, including different grids.
    // keys[s][q] is a fluid index, while w[q] uses global kinetic indices.
    struct Response {
        std::vector<std::vector<Index>> keys;
        std::vector<Vector> w;
        std::vector<Index> owner;

        bool Build(const System &a, const std::vector<Index> &fluid, const std::vector<Index> &map,
            const std::vector<Surface> &surfaces, const std::vector<SurfaceLU> &blocks,
            const std::vector<Index> &indices, Vector &product, bool moments
        ) {
            const Index n = fluid.size();
            if (indices.empty())
                return false;
            std::vector<bool> selected(n);
            for (Index j : indices) {
                if (j < 0 || j >= a.n || map[j] < 0)
                    return false;
                selected[map[j]] = true;
            }
            keys.resize(surfaces.size());
            owner.assign(a.n, -1);
            for (size_t s = 0; s < surfaces.size(); s++) {
                const auto &g = surfaces[s];
                std::fill_n(owner.begin()+g.first, g.np*g.nxi, s);
            }

            // Traverse only B or C, ignoring reserved zeros. Stop if a
            // nonlocal coupling would exceed the per-surface storage cap.
            auto collect = [&](Index i, Index j, double value) {
                auto &ids = keys[owner[i]];
                const size_t q = std::find(ids.begin(), ids.end(), j) - ids.begin();
                if (q == ids.size()) {
                    if (q == (moments ? 4u : 3u))
                        return false;
                    ids.push_back(j);
                    if (q == w.size())
                        w.emplace_back(a.n);
                }
                w[q][i] = value;
                return true;
            };
            if (moments) {
                for (Index j = 0; j < n; j++) {
                    if (!selected[j])
                        continue;
                    for (Index p = a.row[fluid[j]]; p < a.row[fluid[j]+1]; p++)
                        if (map[a.col[p]] < 0 && a.value[p] != 0 && !collect(a.col[p], j, a.value[p]))
                            return false;
                }
            } else {
                for (Index i = 0; i < a.n; i++) {
                    if (map[i] >= 0)
                        continue;
                    for (Index p = a.row[i]; p < a.row[i+1]; p++) {
                        const Index j = map[a.col[p]];
                        if (j >= 0 && selected[j] && a.value[p] != 0 && !collect(i, j, a.value[p]))
                            return false;
                    }
                }
            }
            if (w.empty())
                return false;

            Vector defect(moments ? a.n : 0);
            for (size_t s = 0; s < surfaces.size(); s++)
                for (size_t q = 0; q < keys[s].size(); q++) {
                    if (moments) {
                        Moment(a, fluid[keys[s][q]], surfaces[s], blocks[s], w[q], defect);
                        continue;
                    }
                    blocks[s].Sweep<true>(w[q]);
                    blocks[s].Sweep<false>(w[q]);
                }

            // Unscaled feedback matrix. FluidLU restricts both axes to
            // the forced subsystem before subtracting it from D.
            product.assign(n*n, 0);
            if (moments) {
                // U^T B includes all ion and other fluid input columns.
                for (Index i = 0; i < a.n; i++) {
                    if (map[i] >= 0)
                        continue;
                    const auto &ids = keys[owner[i]];
                    for (Index p = a.row[i]; p < a.row[i+1]; p++) {
                        const Index j = map[a.col[p]];
                        if (j >= 0 && a.value[p] != 0)
                            for (size_t q = 0; q < ids.size(); q++)
                                product[ids[q]*n+j] += w[q][i] * a.value[p];
                    }
                }
                return true;
            }
            // C W includes all fluid output equations.
            for (Index j = 0; j < n; j++)
                for (Index p = a.row[fluid[j]]; p < a.row[fluid[j]+1]; p++) {
                    const Index i = a.col[p];
                    if (map[i] >= 0 || a.value[p] == 0)
                        continue;
                    const auto &ids = keys[owner[i]];
                    for (size_t q = 0; q < ids.size(); q++)
                        product[j*n+ids[q]] += a.value[p] * w[q][i];
                }
            return true;
        }

        // Refine only the selected moment responses, locally. Radial
        // terms remain in the full matrix used to verify every pass.
        static void Moment(const System &a, Index row, const Surface &s, const SurfaceLU &block,
            Vector &u, Vector &defect
        ) {
            const Index end = s.first + s.np*s.nxi;
            block.Transpose<true>(u);
            block.Transpose<false>(u);
            for (int step = 0; step < 2; step++) {
                std::fill(defect.begin()+s.first, defect.begin()+end, 0);
                for (Index p = a.row[row]; p < a.row[row+1]; p++)
                    if (a.col[p] >= s.first && a.col[p] < end)
                        defect[a.col[p]] = a.value[p];
                for (Index i = s.first; i < end; i++)
                    for (Index p = a.row[i]; p < a.row[i+1]; p++)
                        if (a.col[p] >= s.first && a.col[p] < end)
                            defect[a.col[p]] -= a.value[p] * u[i];
                block.Transpose<true>(defect);
                block.Transpose<false>(defect);
                for (Index i = s.first; i < end; i++)
                    u[i] += defect[i];
            }
        }

        void Apply(const std::vector<Surface> &surfaces, Vector &v, Vector &y, bool transpose) const {
            for (size_t s = 0; s < surfaces.size(); s++) {
                const auto &g = surfaces[s];
                const Index end = g.first + g.np*g.nxi;
                for (size_t q = 0; q < keys[s].size(); q++) {
                    const Index j = keys[s][q];
                    if (transpose) {
                        double dot = 0;
                        for (Index i = g.first; i < end; i++)
                            dot += w[q][i] * v[i];
                        y[j] -= dot;
                    } else {
                        for (Index i = g.first; i < end; i++)
                            v[i] -= w[q][i] * y[j];
                    }
                }
            }
        }
    };

    // The nonkinetic block is small for the intended grids. Equilibrate
    // each equation and prefer the diagonal in near-ties to avoid polluting
    // trace charge states with large current and energy rows.
    class FluidLU {
        Index n;
        std::vector<Index> pivot;
        Vector lu, scale;

      public:
        bool Factor(const System &a, const std::vector<Index> &rows, const std::vector<Index> &map,
            const Vector &product = {}
        ) {
            n = rows.size();
            lu.resize(n * n);
            pivot.resize(n);
            scale.resize(n);
            std::vector<bool> active(n);
            for (Index i = 0; i < n; i++) {
                const Index r = rows[i];
                active[i] = a.rhs[r] != 0;
                for (Index p = a.row[r]; p < a.row[r + 1]; p++) {
                    const Index j = map[a.col[p]];
                    if (j < 0) {
                        if (a.value[p] != 0)
                            active[i] = true;
                        continue;
                    }
                    lu[i * n + j] = a.value[p];
                    scale[i] = std::max(scale[i], std::abs(a.value[p]));
                }
                if (scale[i] == 0)
                    return false;
                for (Index j = 0; j < n; j++)
                    lu[i * n + j] /= scale[i];
            }

            // Find the transitive closure of the forced fluid equations.
            // The complement is an independent homogeneous square subsystem.
            // Prevent pivoting from mixing it with the forced equations, so
            // prescribed species and their dependents stay exactly zero.
            std::vector<Index> queue;
            for (Index i = 0; i < n; i++)
                if (active[i])
                    queue.push_back(i);
            for (size_t j = 0; j < queue.size(); j++)
                for (Index i = 0; i < n; i++)
                    if (!active[i] && lu[i * n + queue[j]] != 0) {
                        active[i] = true;
                        queue.push_back(i);
                    }
            for (Index i : queue)
                for (Index j = 0; j < n; j++)
                    if (!active[j])
                        lu[i * n + j] = 0;

            if (!product.empty())
                for (Index i : queue)
                    for (Index j : queue)
                        lu[i*n+j] -= product[i*n+j] / scale[i];

            for (Index i = 0; i < n; i++) {
                Index best = i;
                for (Index j = i + 1; j < n; j++)
                    if (std::abs(lu[j * n + i]) > std::abs(lu[best * n + i]))
                        best = j;
                if (std::abs(lu[i * n + i]) >= 0.1 * std::abs(lu[best * n + i]))
                    best = i;
                if (!std::isfinite(lu[best * n + i]) || std::abs(lu[best * n + i]) <= pivotFloor)
                    return false;
                pivot[i] = best;
                if (best != i)
                    for (Index j = 0; j < n; j++)
                        std::swap(lu[i * n + j], lu[best * n + j]);
                for (Index j = i + 1; j < n; j++) {
                    if (lu[j * n + i] == 0)
                        continue;
                    const double z = (lu[j * n + i] /= lu[i * n + i]);
                    for (Index k = i + 1; k < n; k++)
                        lu[j * n + k] -= z * lu[i * n + k];
                }
            }
            return true;
        }

        void Solve(Vector &v) const {
            for (Index i = 0; i < n; i++)
                v[i] /= scale[i];
            for (Index i = 0; i < n; i++) {
                std::swap(v[i], v[pivot[i]]);
            }
            for (Index i = 0; i < n; i++)
                for (Index j = 0; j < i; j++)
                    v[i] -= lu[i * n + j] * v[j];
            for (Index i = n; i-- > 0;) {
                for (Index j = i + 1; j < n; j++)
                    v[i] -= lu[i * n + j] * v[j];
                v[i] /= lu[i * n + i];
            }
        }
    };

    Result Trial(const System &a, const std::vector<Surface> &surfaces, Vector &x,
        const std::vector<Index> &fluid, const std::vector<Index> &map,
        const std::vector<SurfaceLU> &blocks, const FluidLU &d,
        const Feedback &feedback, Method method, bool *deferPlain = nullptr
    ) {
        Result result;
        Response response;
        FluidLU schur;
        const bool forward = method == Method::FORWARD;
        const bool moments = method == Method::MOMENTS;
        if (method != Method::PLAIN) {
            Vector product;
            const auto &indices = moments ? feedback.rows : feedback.columns;
            if (!response.Build(a, fluid, map, surfaces, blocks, indices, product, moments))
                return result;
            if (!schur.Factor(a, fluid, map, product)) {
                result.status = Status::BREAKDOWN;
                return result;
            }
        }

        result.method = static_cast<int>(method);
        result.attempts = 1;
        result.status = Status::BREAKDOWN;
        Vector predictor;
        Vector r(a.rhs, a.rhs + a.n), dx(a.n), y(fluid.size());
        x.assign(a.n, 0);
        double secondUpdate = 0;
        int budget = maxIterations;
        bool triedCleanup = false;
        for (int k = 1; k <= budget; k++) {
            result.iterations = k;
            // The predictor uses every column of B. The last fluid
            // update always sees all of C, including kinetic ionization.
            for (size_t j = 0; j < fluid.size(); j++)
                y[j] = r[fluid[j]];
            if (moments) {
                // t = (D - U^T B)^{-1} (r_f - U^T r_k)
                response.Apply(surfaces, r, y, true);
                schur.Solve(y);
            } else
                d.Solve(y);
            if (forward)
                predictor = y;

            for (Index i = 0; i < a.n; i++) {
                if (map[i] >= 0)
                    continue;
                double v = r[i];
                for (Index p = a.row[i]; p < a.row[i + 1]; p++) {
                    const Index j = map[a.col[p]];
                    if (j >= 0)
                        v -= a.value[p] * y[j];
                }
                dx[i] = v;
            }
            for (const auto &block : blocks) {
                block.Sweep<true>(dx);
                block.Sweep<false>(dx);
            }

            for (size_t j = 0; j < fluid.size(); j++) {
                const Index i = fluid[j];
                double v = forward ? 0 : r[i];
                for (Index p = a.row[i]; p < a.row[i + 1]; p++)
                    if (map[a.col[p]] < 0)
                        v -= a.value[p] * dx[a.col[p]];
                y[j] = v;
            }
            if (forward) {
                // z = M^{-1}(r_k - B predictor), s = -(D - C W)^{-1} C z
                // Return (z - W s, predictor + s).
                schur.Solve(y);
                response.Apply(surfaces, dx, y, false);
                for (size_t j = 0; j < fluid.size(); j++)
                    y[j] += predictor[j];
            } else
                d.Solve(y);
            for (size_t j = 0; j < fluid.size(); j++)
                dx[fluid[j]] = y[j];
            for (Index i = 0; i < a.n; i++)
                x[i] += dx[i];

            // The previous full residual can indicate that only a few
            // rows are left near roundoff. Filter one correction RHS
            // early, retaining both raw residual tests and the late retry.
            const bool earlyCleanup = !triedCleanup && k > 1 && k < maxIterations - cleanupPasses
                && result.relativeResidual <= relativeTolerance
                && result.backwardError <= 32 * backwardTolerance;
            triedCleanup = triedCleanup || earlyCleanup;
            if (!a.Residual(x, r, result, earlyCleanup))
                return result;
            if (result.backwardError <= backwardTolerance && result.relativeResidual <= relativeTolerance) {
                result.status = Status::CONVERGED;
                return result;
            }
            // A slow fluid mode can survive a rapid decrease in the
            // normwise residual. This heuristic changes trial order only.
            if (deferPlain && (k == 2 || k == 3)) {
                double update = 0;
                for (Index i : feedback.columns)
                    if (i >= 0 && i < a.n && map[i] >= 0)
                        update = std::max(update, std::abs(dx[i]));
                if (k == 2)
                    secondUpdate = update;
                else if (secondUpdate > 0 && update > 0.25 * secondUpdate && result.backwardError > 1e-3) {
                    *deferPlain = true;
                    break;
                }
            }

            // Only retry if the componentwise test already passed. A row
            // cleaned relative to its local scale can still dominate ||r||.
            if (k == maxIterations && result.backwardError <= backwardTolerance)
                budget += 2 * cleanupPasses;
        }
        result.status = Status::ITERATION_LIMIT;
        return result;
    }

    Result Iterate(const System &a, const std::vector<Surface> &surfaces, Vector &x,
        const Feedback &feedback
    ) {
        Result result;
        // Preserve the actual matrix order. Multiple kinetic grids, disjoint
        // radial slices, and scalar unknowns between them are all permitted.
        std::vector<Index> fluid, map(a.n, -1);
        Index previous = 0;
        for (const auto &s : surfaces) {
            if (s.first < previous || s.first >= a.n || s.np < 1 || s.nxi < 1 ||
                s.nxi > (a.n - s.first) / s.np)
                return result;
            for (Index i = previous; i < s.first; i++)
                fluid.push_back(i);
            previous = s.first + s.np * s.nxi;
        }
        for (Index i = previous; i < a.n; i++)
            fluid.push_back(i);
        // Keep the dense fluid factor at or below 8 MiB.
        if (fluid.size() > 1024)
            return result;
        for (size_t j = 0; j < fluid.size(); j++)
            map[fluid[j]] = j;

        result.status = Status::BREAKDOWN;
        std::vector<SurfaceLU> blocks;
        blocks.reserve(surfaces.size());
        for (const auto &s : surfaces) {
            blocks.emplace_back(s);
            if (!blocks.back().Factor(a))
                return result;
        }
        FluidLU d;
        if (!d.Factor(a, fluid, map))
            return result;

        if (feedback.method != Method::AUTO) {
            result = Trial(a, surfaces, x, fluid, map, blocks, d, feedback, feedback.method);
            if (result.status != Status::UNSUPPORTED || feedback.method == Method::PLAIN)
                return result;
            return Trial(a, surfaces, x, fluid, map, blocks, d, feedback, Method::PLAIN);
        }

        // Reuse factors only within this call. Each retry starts at x=0
        // with its own cleanup schedule. Count rejected work as well.
        int passes = 0, attempts = 0;
        Method order[] = {Method::PLAIN, Method::FORWARD, Method::MOMENTS, Method::PLAIN};
        if (feedback.preferred == Method::FORWARD)
            std::swap(order[0], order[1]);
        if (feedback.preferred == Method::MOMENTS)
            std::rotate(order, order+2, order+3);
        // On a cold choice only, postpone a slow plain iteration. Restore
        // its full budget if both enhancements are unavailable or time out.
        const bool probe = order[0] == Method::PLAIN && !feedback.columns.empty();
        bool deferred = false;
        for (int i = 0; i < (deferred ? 4 : 3); i++) {
            auto next = Trial(a, surfaces, x, fluid, map, blocks, d, feedback, order[i],
                probe && i == 0 ? &deferred : nullptr);
            if (next.status == Status::UNSUPPORTED)
                continue;
            passes += next.iterations;
            attempts += next.attempts;
            result = next;
            result.iterations = passes;
            result.attempts = attempts;
            if (result.status != Status::ITERATION_LIMIT ||
                std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO))
                break;
        }
        return result;
    }

    // Debug builds can trap arithmetic exceptions. Reject a bad trial instead
    // of aborting before the selected solver gets a chance to solve it.
    struct TrialEnvironment {
        std::fenv_t saved;
        bool active = std::feholdexcept(&saved) == 0;
        ~TrialEnvironment() {
            if (active)
                std::fesetenv(&saved);
        }
    };
} // namespace

Result DREAM::KineticPreconditioner::TrySolve(Mat A, Vec b, Vec x, const std::vector<Surface> &surfaces, Vec left, Vec right,
    const Feedback &feedback
) {
    Vector candidate;
    Result result;
    {
        System a(A, b);
        if (surfaces.empty() || (left == nullptr) != (right == nullptr) ||
            left == x || right == x || !a.Open(x))
            return result;
        TrialEnvironment env;
        if (!env.active)
            return result;
        try {
            if (left && !a.Normalize(left, right))
                return result;
            result = Iterate(a, surfaces, candidate, feedback);
            if (left && result.status == Status::CONVERGED && !a.ToPhysical(candidate))
                result.status = Status::BREAKDOWN;
        } catch (const std::bad_alloc &) {
            result.status = Status::BREAKDOWN;
        }
        if (std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO))
            result.status = Status::BREAKDOWN;
    }
    if (result.status == Status::CONVERGED) {
        PetscScalar *out;
        Check(VecGetArray(x, &out));
        std::copy(candidate.begin(), candidate.end(), out);
        Check(VecRestoreArray(x, &out));
    }
    return result;
}
