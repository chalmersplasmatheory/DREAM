/**
 * Insertion of boundary layer cells around the trapped-passing boundaries
 * into an arbitrary pitch grid. With w the nominal width of these cells and
 * g = MIN_GAP*w:
 *
 * 1. The faces of the given grid in (-xiT, 0), where xiT = max(xi0Trapped),
 *    are replaced by the mirror images of those in (0, xiT). Every step
 *    below is mirror symmetric, so the cells around each -xi0Trapped[ir]
 *    are the mirror images of those around +xi0Trapped[ir]
 *    (PXiInternalTrapping copies f between them).
 *
 * 2. Each boundary +/-xi0Trapped[ir] is placed in the middle of a cell of
 *    width w. Boundaries closer than g share one cell (as long as it spans at
 *    most g). A cell that would overlap a neighbouring cell is narrowed on
 *    both sides, so that it stays centred, but not below g. Cells that still
 *    overlap, or leave a gap narrower than g, meet midway, and a cell closer
 *    than g to xi0 = +/-1 is extended to it. Faces inside these cells are
 *    removed.
 *
 * 3. Next to each boundary layer cell, let d be the distance to the nearest
 *    face of the grid and D the width of the cell on its other side. If
 *    d >= D, the face is kept. Otherwise, the two cells on either side of it
 *    are replaced by the fewest equal cells that are not wider than the cells
 *    of the grid from step 1 that they overlap. (In the trapped region, the
 *    cells containing +/-xiT count only up to +/-xiT, so that both sides are
 *    treated alike.) If the cells replaced at the two ends of a gap between
 *    boundary layer cells overlap, the whole gap is replaced in the same way.
 *
 * Faces at xi0 = -1, 0, 1 are kept, unless they lie inside a boundary layer
 * cell. No cell is wider than the widest cell of the grid from step 1 that 
 * it overlaps except for the boundary layer cell, whose width is set by the 
 * user.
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
    const real_t TOL = 1e-12;

    struct Interval { real_t lo, hi; };
    vector<real_t> InsertIntervals(const vector<real_t>&, real_t, const vector<Interval>&);

    void CheckFaces(const vector<real_t>& xi_f) {
        if (xi_f.size()<2 || xi_f.front()!=-1 || xi_f.back()!=1)
            throw FVMException("XiBoundaryLayers: The pitch grid must span [-1, 1].");
        for (len_t j=1; j<xi_f.size(); j++)
            if (!(xi_f[j]>xi_f[j-1]))
                throw FVMException("XiBoundaryLayers: The pitch grid faces must be increasing.");
    }

    /**
     * Step 1: replace the faces in (-xiT, 0) by the mirror images of those
     * in (0, xiT). A face within round-off of xi0 = 0 (as given by some grid
     * generators) is put exactly at 0, so that it is not doubled.
     */
    vector<real_t> SymmetrizeTrapped(const vector<real_t>& xi_f, const real_t xiT) {
        vector<real_t> base;
        for (real_t x : xi_f) {
            if (std::abs(x) < TOL)
                x = 0;
            if (x <= -xiT || x >= 0)
                base.push_back(x);
            if (x > 0 && x < xiT)
                base.push_back(-x);
        }
        std::sort(base.begin(), base.end());
        base.erase(std::unique(base.begin(), base.end()), base.end());
        return base;
    }

    /**
     * Step 2: the boundary layer cells, in increasing order, for the positive
     * boundaries 'pos' (the negative ones are their mirror images).
     */
    vector<Interval> LayerCells(vector<real_t> pos, const real_t w) {
        const real_t g = XiBoundaryLayers::MIN_GAP*w;

        // Groups of boundaries sharing a cell, on xi0 > 0
        std::sort(pos.begin(), pos.end());
        vector<Interval> grp;
        for (const real_t x : pos) {
            if (!grp.empty() && x - grp.back().lo <= g && x - grp.back().hi < g)
                grp.back().hi = x;
            else
                grp.push_back({x, x});
        }

        // Mirror them to xi0 < 0. A group close to xi0 = 0 is merged with
        // its mirror image into one group straddling xi0 = 0.
        vector<Interval> c;
        const bool mergeZero = (2*grp[0].lo < g);
        for (len_t i = grp.size(); i-- > (mergeZero ? 1 : 0);)
            c.push_back({-grp[i].hi, -grp[i].lo});
        if (mergeZero)
            c.push_back({-grp[0].hi, grp[0].hi});
        for (len_t i = (mergeZero ? 1 : 0); i < grp.size(); i++)
            c.push_back(grp[i]);

        // Cells [lo-h, hi+h], centred on each group, with h = w/2 reduced
        // to half the distance to a neighbouring group, but not below g/2
        const len_t n = c.size();
        vector<Interval> cell(n);
        for (len_t j = 0; j < n; j++) {
            real_t h = 0.5*w;
            if (j > 0)
                h = std::min(h, 0.5*(c[j].lo - c[j-1].hi));
            if (j+1 < n)
                h = std::min(h, 0.5*(c[j+1].lo - c[j].hi));
            h = std::max(h, 0.5*g);
            cell[j] = {c[j].lo - h, c[j].hi + h};
        }

        // Cells that overlap or are closer than g meet midway, and cells
        // closer than g to xi0 = +/-1 end there
        for (len_t j = 0; j+1 < n; j++)
            if (cell[j+1].lo - cell[j].hi < g)
                cell[j+1].lo = cell[j].hi = 0.5*(cell[j].hi + cell[j+1].lo);
        if (cell[0].lo + 1 < g)
            cell[0].lo = -1;
        if (1 - cell[n-1].hi < g)
            cell[n-1].hi = 1;

        return cell;
    }

    /**
     * Faces of k equal cells in [P, Q]. Each face is computed from the
     * nearer end, so that the faces in [-Q, -P] are exactly the mirror
     * images of those in [P, Q].
     */
    vector<real_t> EqualFaces(const real_t P, const real_t Q, const len_t k) {
        vector<real_t> e(k+1);
        for (len_t i = 0; i <= k; i++) {
            if (2*i < k) e[i] = P + (Q-P)*i/k;
            else if (2*i > k) e[i] = Q - (Q-P)*(k-i)/k;
            else e[i] = 0.5*(P+Q);
        }
        return e;
    }

    /**
     * Width of the widest cell of the grid 'base' that overlaps (lo, hi).
     * If (lo, hi) is in the trapped region (-xiT, xiT), the cells are cut
     * at +/-xiT.
     */
    real_t WidestOverlapping(
        const vector<real_t>& base, const real_t xiT, const real_t lo, const real_t hi
    ) {
        len_t i1 = std::upper_bound(base.begin(), base.end(), lo+TOL) - base.begin();
        len_t i2 = std::lower_bound(base.begin(), base.end(), hi-TOL) - base.begin();
        i1 = std::max<len_t>(i1, 1);
        i2 = std::min<len_t>(std::max(i2, i1), base.size()-1);
        const bool trapped = (lo >= -xiT-TOL && hi <= xiT+TOL);

        real_t W = 0;
        for (len_t i = i1; i <= i2; i++) {
            if (trapped)
                W = std::max(W, std::min(base[i], xiT) - std::max(base[i-1], -xiT));
            else
                W = std::max(W, base[i]-base[i-1]);
        }
        return W;
    }

    /**
     * Append to 'out' the inner faces of the fewest equal cells in [P, Q]
     * that are not wider than the cells of 'base' that they overlap.
     */
    void Remesh(
        vector<real_t>& out, const vector<real_t>& base, const real_t xiT,
        const real_t P, const real_t Q
    ) {
        for (len_t k = 1;; k++) {
            const vector<real_t> e = EqualFaces(P, Q, k);
            bool fits = true;
            for (len_t i = 0; fits && i < k; i++)
                fits = (e[i+1]-e[i] <= WidestOverlapping(base, xiT, e[i], e[i+1])*(1+1e-10));
            if (fits) {
                out.insert(out.end(), e.begin()+1, e.end()-1);
                return;
            }
        }
    }
}


/**
 * Insert boundary layer cells into the given pitch grid.
 *
 * xi_f:       Faces of the given pitch grid (increasing, from -1 to 1).
 * xi0Trapped: Trapped-passing boundary at each radius (0 if there is none).
 * nr:         Number of radial grid points.
 * w:          Nominal width of the boundary layer cells.
 *
 * Returns the faces of the new grid.
 */
vector<real_t> XiBoundaryLayers::Insert(
    const vector<real_t>& xi_f, const real_t *xi0Trapped,
    const len_t nr, const real_t w
) {
    CheckFaces(xi_f);
    if (!(w > 0 && w < 1))
        throw FVMException("XiBoundaryLayers: The boundary layer width must be in (0, 1). Given: %e.", w);

    // Positive boundaries (the negative ones are their mirror images)
    vector<real_t> pos;
    for (len_t ir = 0; ir < nr; ir++)
        if (xi0Trapped[ir] > 0 && xi0Trapped[ir] < 1)
            pos.push_back(xi0Trapped[ir]);
    if (pos.empty())
        return xi_f;

    // Steps 1 and 2
    const real_t xiT = *std::max_element(pos.begin(), pos.end());
    const vector<real_t> base = SymmetrizeTrapped(xi_f, xiT);
    const vector<Interval> cell = LayerCells(pos, w);

    return InsertIntervals(base, xiT, cell);
}

/**
 * Use the same gap remeshing with a single fixed face at each boundary.
 * Include r-flux positions if supplied. Keep even very close physical
 * boundaries distinct, and fail if they cannot be resolved.
 */
vector<real_t> XiBoundaryLayers::InsertFaces(
    const vector<real_t>& xi_f, const real_t *centres, len_t nr, const real_t *radial
) {
    CheckFaces(xi_f);

    vector<real_t> pos(centres, centres+nr);
    if (radial)
        pos.insert(pos.end(), radial, radial+nr+1);
    for (real_t T : pos)
        if (!(T>=0 && T<1))
            throw FVMException("XiBoundaryLayers: Invalid trapped-passing face %.16e.",T);
    pos.push_back(0);
    std::sort(pos.begin(), pos.end());
    pos.erase(std::unique(pos.begin(), pos.end()), pos.end());
    if (pos.size()==1)
        return xi_f;

    vector<Interval> faces;
    for (len_t j=1; j<pos.size(); j++) {
        const real_t x = pos[j];
        if (x-pos[j-1] < TOL || 1-x < TOL)
            throw FVMException("XiBoundaryLayers: Cannot resolve distinct trapped-passing faces near %.16e.",x);
    }
    for (len_t j=pos.size()-1; j>0; j--)
        faces.push_back({-pos[j],-pos[j]});
    for (real_t x : pos)
        faces.push_back({x,x});

    const real_t xiT = pos.back();
    const auto base = SymmetrizeTrapped(xi_f, xiT);
    // Keep an already aligned custom grid, including a grid exported
    // from a finer radial mesh. No new gaps have to be remeshed.
    if (std::all_of(faces.begin(), faces.end(), [&](const Interval& f) {
            return std::binary_search(base.begin(), base.end(), f.lo);
        }))
        return base;
    return InsertIntervals(base,xiT,faces);
}

namespace {
vector<real_t> InsertIntervals(
    const vector<real_t>& base, const real_t xiT, const vector<Interval>& cell
) {
    // All faces: those of the boundary layer cells, and those of the grid
    // outside them, which are fixed (xi0 = -1, 0, 1) or movable
    enum kind { LAYER, FIXED, MOVABLE };
    struct Face { real_t x; kind k; };
    vector<Face> f;
    for (len_t j = 0; j < cell.size(); j++) {
        if (j == 0 || cell[j].lo != cell[j-1].hi)   // unless the cells meet
            f.push_back({cell[j].lo, LAYER});
        if (cell[j].lo != cell[j].hi)
            f.push_back({cell[j].hi, LAYER});
    }
    auto insideLayer = [&cell](const real_t x) {
        for (const Interval& c : cell)
            if (x >= c.lo-TOL && x <= c.hi+TOL)
                return true;
        return false;
    };
    for (const real_t x : base)
        if (!insideLayer(x))
            f.push_back({x, (x == -1 || x == 0 || x == 1 ? FIXED : MOVABLE)});
    std::sort(f.begin(), f.end(), [](const Face& u, const Face& v) { return u.x < v.x; });

    // Step 3: each gap [g_0, g_1, ..., g_m, g_{m+1}] between two consecutive
    // layer or fixed faces, with m movable faces in between
    vector<real_t> out;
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

            // Replace the cells next to the boundary layer cell on the left
            // (g_0, g_1, g_2) and/or right (g_{m-1}, g_m, g_{m+1})?
            const bool left = (f[s].k == LAYER && g[1]-g[0] < g[2]-g[1]);
            const bool right = (f[t].k == LAYER && g[m+1]-g[m] < g[m]-g[m-1]);

            if (left && right && m <= 2)    // the replaced cells overlap
                Remesh(out, base, xiT, g[0], g[m+1]);
            else {
                if (left)
                    Remesh(out, base, xiT, g[0], g[2]);
                for (len_t i = (left ? 2 : 1); i <= (right ? m-1 : m); i++)
                    out.push_back(g[i]);
                if (right)
                    Remesh(out, base, xiT, g[m-1], g[m+1]);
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
}

/**
 * Check whether each trapped-passing boundary +/-xi0Trapped[ir] lies in a
 * cell of width at most 1e-3 or at most half as wide as each of its
 * neighbours. A boundary on a face does not count.
 *
 * xi_f:       Faces of the pitch grid (nxi+1 values, increasing).
 * nxi:        Number of pitch cells.
 * xi0Trapped: Trapped-passing boundary at each radius.
 * nr:         Number of radial grid points.
 */
bool XiBoundaryLayers::HasBoundaryLayers(
    const real_t *xi_f, const len_t nxi, const real_t *xi0Trapped, const len_t nr
) {
    for (len_t ir = 0; ir < nr; ir++) {
        const real_t xT = xi0Trapped[ir];
        if (!(xT > 0 && xT < 1))
            continue;

        for (const real_t x : {-xT, xT}) {
            // Cell i = [xi_f[i], xi_f[i+1]] containing x
            const len_t i = std::upper_bound(xi_f, xi_f+nxi+1, x) - xi_f - 1;
            if (i >= nxi || x == xi_f[i])
                return false;

            const real_t dx = xi_f[i+1] - xi_f[i];
            // Manually refined layers may have several narrow cells in a row.
            if (dx <= 1e-3 + TOL)
                continue;

            if (i > 0 && 2*dx > xi_f[i] - xi_f[i-1])
                return false;
            if (i+1 < nxi && 2*dx > xi_f[i+2] - xi_f[i+1])
                return false;
        }
    }

    return true;
}
