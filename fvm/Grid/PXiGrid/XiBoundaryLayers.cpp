/**
 * Insertion of boundary layer cells around the trapped-passing boundaries
 * into an arbitrary pitch grid.
 *
 * 1. The given grid is made mirror symmetric in the trapped region: its faces
 *    in (-xiT, 0), where xiT = max(xi0Trapped), are replaced by the mirror
 *    images of those in (0, xiT). In the trapped
 *    region, PXiInternalTrapping sets f at xi0 < 0 from f at -xi0, which is
 *    exact only on a symmetric grid. Every step below is mirror symmetric,
 *    so the result is symmetric in the trapped region, and everywhere if
 *    the given grid is.
 *
 * 2. Each boundary +/-xi0Trapped[ir] is placed in the middle of a cell of
 *    nominal width w. Boundaries closer than MERGE_DISTANCE*w share one cell
 *    (as long as it spans at most MAX_CLUSTER_SPAN*w), centred on them.
 *    Cells that would overlap, or leave a gap narrower than CLOSE_GAP*w
 *    (also to xi0 = +/-1), are made narrower or wider on both sides, so
 *    that they stay centred and meet midway (or end at +/-1). Where this is
 *    not possible (e.g. three cells close to each other), they meet at the
 *    midpoint of the remaining gap. Faces inside these cells are removed.
 *
 * 3. Next to each boundary layer cell, let d be the distance to the nearest
 *    face of the grid and D the width of the cell on its other side. If
 *    d >= KEEP_RATIO*D, the face is kept. Otherwise, the two cells on either
 *    side of it are replaced by the fewest equal cells that are not wider
 *    than the cells of the grid (from step 1) they overlap. (For cells in
 *    the trapped region, the cells containing +/-xiT count only up to
 *    +/-xiT, so that both sides are treated alike.) If the cells
 *    replaced from the two ends of a gap between boundary layer cells
 *    overlap, the whole gap is replaced in the same way.
 *
 * Faces at xi0 = -1, 0, 1 are kept, unless they lie inside a boundary layer
 * cell. No cell other than a boundary layer cell is wider than the widest
 * cell of the grid from step 1 that it overlaps, and no cell is narrower
 * than min(MERGE_DISTANCE, CLOSE_GAP)*w/2 or than half the narrowest cell of
 * the grid from step 1.
 */

#include <algorithm>
#include <cmath>
#include <vector>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/PXiGrid/XiBoundaryLayers.hpp"


using namespace DREAM::FVM;
using namespace DREAM::FVM::PXiGrid;
using namespace std;


namespace {
    struct Cluster { real_t lo, hi; };

    /**
     * Group the positive trapped-passing boundaries into clusters that will
     * share one cell.
     */
    vector<Cluster> PositiveClusters(vector<real_t> c, const real_t w) {
        std::sort(c.begin(), c.end());

        vector<Cluster> cl;
        for (const real_t x : c) {
            if (!cl.empty() &&
                x - cl.back().hi < XiBoundaryLayers::MERGE_DISTANCE*w &&
                x - cl.back().lo <= XiBoundaryLayers::MAX_CLUSTER_SPAN*w)
                cl.back().hi = x;
            else
                cl.push_back({x, x});
        }

        return cl;
    }
}


/**
 * Insert boundary layer cells into the given pitch grid.
 *
 * xi_f:       Faces of the given pitch grid (increasing, from -1 to 1).
 * xi0Trapped: Trapped-passing boundary at each radius (0 if there is none).
 * nr:         Number of radial grid points.
 * width:      Nominal width w of the boundary layer cells.
 *
 * Returns the faces of the new grid.
 */
vector<real_t> XiBoundaryLayers::Insert(
    const vector<real_t>& xi_f, const real_t *xi0Trapped,
    const len_t nr, const real_t w
) {
    if (xi_f.size() < 2 || xi_f.front() != -1 || xi_f.back() != 1)
        throw FVMException("XiBoundaryLayers: The pitch grid must span [-1, 1].");
    for (len_t i = 1; i < xi_f.size(); i++)
        if (!(xi_f[i] > xi_f[i-1]))
            throw FVMException("XiBoundaryLayers: The pitch grid faces must be increasing.");
    if (!(w > 0 && w < 1))
        throw FVMException("XiBoundaryLayers: The boundary layer width must be in (0, 1). Given: %e.", w);

    // Positive boundaries (the negative ones are their mirror images)
    vector<real_t> pos;
    for (len_t ir = 0; ir < nr; ir++)
        if (xi0Trapped[ir] > 0 && xi0Trapped[ir] < 1)
            pos.push_back(xi0Trapped[ir]);

    if (pos.empty())
        return xi_f;

    // 1. Make the grid mirror symmetric in the trapped region
    const real_t xiT = *std::max_element(pos.begin(), pos.end());
    vector<real_t> base;
    for (const real_t x : xi_f) {
        if (x <= -xiT || x >= 0)
            base.push_back(x);
        if (x > 0 && x < xiT)
            base.push_back(-x);
    }
    std::sort(base.begin(), base.end());
    base.erase(std::unique(base.begin(), base.end()), base.end());

    // 2. Boundary layer cells: clusters on xi0 > 0, mirrored to xi0 < 0. A
    // cluster close to xi0 = 0 is merged with its mirror image into one cell
    // straddling xi0 = 0.
    const vector<Cluster> pcl = PositiveClusters(pos, w);
    vector<Cluster> cl;
    const bool mergeZero = (2*pcl[0].lo < MERGE_DISTANCE*w);
    for (len_t i = pcl.size(); i-- > (mergeZero ? 1 : 0);)
        cl.push_back({-pcl[i].hi, -pcl[i].lo});
    if (mergeZero)
        cl.push_back({-pcl[0].hi, pcl[0].hi});
    for (len_t i = (mergeZero ? 1 : 0); i < pcl.size(); i++)
        cl.push_back(pcl[i]);

    // Faces [a_j, b_j] = [lo_j - h_j, hi_j + h_j] of the boundary layer
    // cells. The margin h_j is the same on both sides, so that each cell is
    // centred on its boundaries. It is w/2, unless the cell would overlap,
    // or leave a gap narrower than CLOSE_GAP*w to, a neighbouring cell or
    // xi0 = +/-1: then it is changed (to the smallest such value) so that
    // the cell ends exactly midway to the neighbour, or at +/-1, but never
    // so that it overlaps a neighbour or is below CLOSE_GAP*w/2.
    const len_t nc = cl.size();
    const real_t hMin = 0.5*CLOSE_GAP*w;
    vector<real_t> gap(nc+1);       // gap[j]: between cells j-1 and j (or +/-1)
    gap[0] = cl[0].lo + 1;
    gap[nc] = 1 - cl[nc-1].hi;
    for (len_t j = 1; j < nc; j++)
        gap[j] = cl[j].lo - cl[j-1].hi;

    vector<real_t> a(nc), b(nc);
    for (len_t j = 0; j < nc; j++) {
        // Gaps to a neighbour (half of it is available to this cell) or to
        // +/-1 (all of it)
        const real_t gL = (j == 0    ? gap[j]   : 0.5*gap[j]);
        const real_t gR = (j+1 == nc ? gap[j+1] : 0.5*gap[j+1]);
        const real_t closeL = (j == 0    ? 0.5+CLOSE_GAP : 0.5*(1+CLOSE_GAP))*w;
        const real_t closeR = (j+1 == nc ? 0.5+CLOSE_GAP : 0.5*(1+CLOSE_GAP))*w;

        real_t h = 0.5*w;
        if (gL < closeL && gR < closeR)
            h = std::min(gL, gR);
        else if (gL < closeL)
            h = gL;
        else if (gR < closeR)
            h = gR;
        h = std::max(hMin, std::min({h, gL, gR}));

        a[j] = cl[j].lo - h;
        b[j] = cl[j].hi + h;
    }
    // Where the cells could not be made to meet exactly (e.g. three cells
    // close to each other), they meet at the midpoint of the remaining gap
    // or overlap, and a cell close to +/-1 is extended to it
    for (len_t j = 0; j+1 < nc; j++) {
        if (a[j+1] - b[j] < CLOSE_GAP*w)
            a[j+1] = b[j] = 0.5*(b[j] + a[j+1]);
    }
    if (a[0] + 1 < CLOSE_GAP*w)
        a[0] = -1;
    if (1 - b[nc-1] < CLOSE_GAP*w)
        b[nc-1] = 1;

    const real_t tol = 1e-12;
    auto insideLayer = [&a,&b,nc,tol](const real_t x) {
        for (len_t j = 0; j < nc; j++)
            if (x >= a[j]-tol && x <= b[j]+tol)
                return true;
        return false;
    };

    // All faces: boundary layer faces, and the faces of the grid outside
    // the boundary layer cells, which are fixed (xi0 = -1, 0, 1) or movable
    enum kind { LAYER, FIXED, MOVABLE };
    struct Face { real_t x; kind k; };
    vector<Face> f;
    for (len_t j = 0; j < nc; j++) {
        // b_{j-1} = a_j if the two cells meet
        if (j == 0 || a[j] != b[j-1])
            f.push_back({a[j], LAYER});
        f.push_back({b[j], LAYER});
    }
    for (const real_t x : base) {
        if (x == -1 || x == 1) {
            // Kept, unless a boundary layer cell already ends there
            if (x != a[0] && x != b[nc-1])
                f.push_back({x, FIXED});
        } else if (!insideLayer(x))
            f.push_back({x, (x == 0 ? FIXED : MOVABLE)});
    }
    std::sort(f.begin(), f.end(), [](const Face& u, const Face& v) { return u.x < v.x; });

    // Faces of k equal cells in [P, Q]. Each face is computed from the
    // nearer end, so that the faces in [-Q, -P] are exactly the mirror
    // images of those in [P, Q].
    auto equalFaces = [](const real_t P, const real_t Q, const len_t k) {
        vector<real_t> e(k+1);
        for (len_t i = 0; i <= k; i++) {
            if (2*i < k) e[i] = P + (Q-P)*i/k;
            else if (2*i > k) e[i] = Q - (Q-P)*(k-i)/k;
            else e[i] = 0.5*(P+Q);
        }
        return e;
    };
    // Widest cell of the grid from step 1 that overlaps (lo, hi), with the
    // cells cut at +/-xiT if (lo, hi) is in the trapped region
    auto widestBase = [&base,xiT,tol](const real_t lo, const real_t hi) {
        len_t i1 = std::upper_bound(base.begin(), base.end(), lo+tol) - base.begin();
        len_t i2 = std::lower_bound(base.begin(), base.end(), hi-tol) - base.begin();
        i1 = std::max<len_t>(i1, 1);
        i2 = std::min<len_t>(std::max(i2, i1), base.size()-1);
        const bool trapped = (lo >= -xiT-tol && hi <= xiT+tol);
        real_t W = 0;
        for (len_t i = i1; i <= i2; i++) {
            if (trapped)
                W = std::max(W, std::min(base[i], xiT) - std::max(base[i-1], -xiT));
            else
                W = std::max(W, base[i]-base[i-1]);
        }
        return W;
    };
    // Append the inner faces of the fewest equal cells in [P, Q] that are
    // not wider than the cells of the grid from step 1 that they overlap
    vector<real_t> out;
    auto remesh = [&](const real_t P, const real_t Q) {
        for (len_t k = 1;; k++) {
            const vector<real_t> e = equalFaces(P, Q, k);
            bool fits = true;
            for (len_t i = 0; fits && i < k; i++)
                fits = (e[i+1]-e[i] <= widestBase(e[i], e[i+1])*(1+1e-10));
            if (fits) {
                out.insert(out.end(), e.begin()+1, e.end()-1);
                return;
            }
        }
    };

    // 3. Each gap g = [L, x_1, ..., x_m, R] between consecutive layer or
    // fixed faces
    const len_t n = f.size();
    for (len_t s = 0; s+1 < n; ) {
        len_t t = s+1;
        while (f[t].k == MOVABLE)
            t++;
        const len_t m = t-s-1;
        out.push_back(f[s].x);

        if (m > 0) {
            vector<real_t> g;
            for (len_t i = s; i <= t; i++)
                g.push_back(f[i].x);

            // Replace the cells next to the boundary layer cell at L (g[0..2])
            // and/or R (g[m-1..m+1])?
            const bool left = (f[s].k == LAYER && g[1]-g[0] < KEEP_RATIO*(g[2]-g[1]));
            const bool right = (f[t].k == LAYER && g[m+1]-g[m] < KEEP_RATIO*(g[m]-g[m-1]));

            if (left && right && m <= 2)
                remesh(g[0], g[m+1]);
            else {
                len_t i = 1;
                if (left) {
                    remesh(g[0], g[2]);
                    i = 2;
                }
                for (; i <= (right ? m-1 : m); i++)
                    out.push_back(g[i]);
                if (right)
                    remesh(g[m-1], g[m+1]);
            }
        }
        s = t;
    }
    out.push_back(f[n-1].x);

    for (len_t i = 1; i < out.size(); i++)
        if (!(out[i] > out[i-1]))
            throw FVMException(
                "XiBoundaryLayers: Failed to construct the pitch grid: faces %.16e and "
                "%.16e are not increasing.", out[i-1], out[i]
            );

    return out;
}

/**
 * Check whether the faces of the given pitch grid in the trapped region,
 * |xi0| < max(xi0Trapped), are mirror symmetric (to the absolute tolerance
 * 'tol'). In the trapped region, PXiInternalTrapping sets f in each cell
 * with xi0 < 0 by interpolating f at -xi0 between the cells with xi0 > 0.
 * This is exact only if the grid is symmetric there.
 *
 * xi_f:       Faces of the pitch grid (nxi+1 values, increasing).
 * nxi:        Number of pitch cells.
 * xi0Trapped: Trapped-passing boundary at each radius.
 * nr:         Number of radial grid points.
 */
bool XiBoundaryLayers::IsSymmetricInTrappedRegion(
    const real_t *xi_f, const len_t nxi, const real_t *xi0Trapped,
    const len_t nr, const real_t tol
) {
    real_t xiTmax = 0;
    for (len_t ir = 0; ir < nr; ir++)
        xiTmax = std::max(xiTmax, xi0Trapped[ir]);

    for (len_t i = 0; i <= nxi; i++) {
        const real_t x = xi_f[i];
        if (std::abs(x) >= xiTmax)
            continue;

        // Look for the face at -x
        const real_t *it = std::lower_bound(xi_f, xi_f+nxi+1, -x-tol);
        if (it == xi_f+nxi+1 || std::abs(*it + x) > tol)
            return false;
    }

    return true;
}
