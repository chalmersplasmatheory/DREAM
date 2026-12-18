/**
 * Tests for the insertion of trapped-passing boundary layer cells into a
 * custom pitch grid (DREAM::FVM::PXiGrid::XiBoundaryLayers).
 */

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/PXiGrid/XiBoundaryLayers.hpp"
#include "XiBoundaryLayerInsertion.hpp"


using namespace DREAMTESTS::FVM;
using namespace std;

using BL = DREAM::FVM::PXiGrid::XiBoundaryLayers;


namespace {
    // Uniform grid, mirror symmetric bit for bit
    vector<real_t> Uniform(const len_t n) {
        vector<real_t> f(n+1);
        for (len_t i = 0; 2*i <= n; i++) {
            f[i] = -1 + 2.0*i/n;
            f[n-i] = -f[i];
        }
        return f;
    }

    /**
     * Symmetric grid refined towards xi0 = +/-1: cells of width dxi1 at
     * xi0 = +/-1, growing by the factor r up to the width dxiMax, with a
     * face at xi0 = 0.
     */
    vector<real_t> Refined(const real_t dxi1, const real_t r, const real_t dxiMax) {
        vector<real_t> half{1};
        real_t x = 1, w = dxi1;
        while (x - w > 0.5*w) {
            x -= w;
            half.push_back(x);
            w = std::min(w*r, dxiMax);
        }
        vector<real_t> f;
        for (const real_t y : half) f.push_back(-y);
        f.push_back(0);
        for (len_t i = half.size(); i-- > 0;) f.push_back(half[i]);
        return f;
    }

    vector<real_t> Faces(const vector<real_t>& xi_f, const vector<real_t>& xi0T, const real_t w) {
        return BL::Insert(xi_f, xi0T.data(), xi0T.size(), w);
    }

    // The grid made mirror symmetric in the trapped region (step 1 of Insert)
    vector<real_t> Symmetrized(const vector<real_t>& xi_f, const vector<real_t>& xi0T) {
        real_t xiT = 0;
        for (const real_t x : xi0T)
            if (x < 1) xiT = std::max(xiT, x);
        if (xiT <= 0)
            return xi_f;
        vector<real_t> g;
        for (const real_t x : xi_f) {
            if (x <= -xiT || x >= 0) g.push_back(x);
            if (x > 0 && x < xiT) g.push_back(-x);
        }
        std::sort(g.begin(), g.end());
        return g;
    }
}


/**
 * Compare the faces with the expected ones.
 */
bool XiBoundaryLayerInsertion::CheckExact(
    const string& name, const vector<real_t>& xi_f, const vector<real_t>& xi0T,
    const real_t w, const vector<real_t>& expected
) {
    vector<real_t> f = Faces(xi_f, xi0T, w);

    bool same = (f.size() == expected.size());
    for (len_t i = 0; same && i < f.size(); i++)
        same = (std::abs(f[i]-expected[i]) < 1e-12);

    if (!same) {
        string got, exp;
        for (const real_t x : f) got += " " + to_string(x);
        for (const real_t x : expected) exp += " " + to_string(x);
        this->PrintError("%s: got faces%s, expected%s.", name.c_str(), got.c_str(), exp.c_str());
    }
    return same;
}

/**
 * Check general properties of the grid:
 *   - the faces increase strictly from -1 to 1,
 *   - each boundary lies strictly inside a cell of width between
 *     MIN_GAP*w/2 and (1 + 4*MIN_GAP)*w,
 *   - no cell is narrower than min(MIN_GAP*w/2,
 *     half the narrowest cell of xi_f made symmetric in the trapped region),
 *   - no cell other than a boundary layer cell is wider than the widest
 *     cell of that grid that it overlaps,
 *   - the grid is mirror symmetric if xi_f is, and always (exactly) in
 *     the trapped region |xi0| < max(xi0Trapped),
 *   - faces of xi_f far from all boundaries are kept (except in the
 *     trapped region at xi0 < 0, which is mirrored from xi0 > 0),
 *   - a cell next to a boundary layer cell is at least half as wide as the
 *     next cell (for the smooth grids tested here).
 */
bool XiBoundaryLayerInsertion::CheckProperties(
    const vector<real_t>& xi_f, const vector<real_t>& xi0T, const real_t w, const bool symmetric
) {
    const real_t tol = 1e-10;
    vector<real_t> f = Faces(xi_f, xi0T, w);
    const len_t n = f.size();

    if (f.front() != -1 || f.back() != 1) {
        this->PrintError("The grid does not span [-1, 1].");
        return false;
    }

    const vector<real_t> sym = Symmetrized(xi_f, xi0T);
    real_t minBase = 2;
    for (len_t i = 1; i < sym.size(); i++)
        minBase = std::min(minBase, sym[i]-sym[i-1]);
    // Narrowest cells: two boundary layer cells meeting at the midpoint, or
    // a closed gap next to a face at xi0 = 0, and cells split so that they
    // are not wider than the given cells
    const real_t minLayer = 0.5*BL::MIN_GAP*w;
    const real_t minWidth = std::min(minLayer, 0.5*minBase);

    for (len_t i = 1; i < n; i++) {
        if (f[i]-f[i-1] < minWidth*(1-tol)) {
            this->PrintError(
                "Cell [%.10f, %.10f] is narrower than the bound %e (w = %e).",
                f[i-1], f[i], minWidth, w
            );
            return false;
        }
    }

    // Boundary layer cells
    vector<bool> isLayer(n-1, false);
    // Widest cell: a group of boundaries straddling xi0 = 0 (spanning up to
    // 3*MIN_GAP), widened by up to MIN_GAP/2 on each side to meet its
    // neighbours
    const real_t maxLayer = (1 + 4*BL::MIN_GAP)*w;
    for (const real_t xT : xi0T) {
        if (xT <= 0) continue;
        for (const real_t c : {-xT, xT}) {
            len_t j = std::upper_bound(f.begin(), f.end(), c) - f.begin();
            if (j == 0 || j == n || c - f[j-1] <= 0 || f[j] - c <= 0) {
                this->PrintError("The boundary %.10f is on a face.", c);
                return false;
            }
            const real_t dc = f[j]-f[j-1];
            if (dc < minLayer*(1-tol) || dc > maxLayer*(1+tol)) {
                this->PrintError(
                    "The boundary %.10f is in a cell of width %e (w = %e).", c, dc, w
                );
                return false;
            }
            isLayer[j-1] = true;
        }
    }

    // No cell other than a boundary layer cell is wider than the widest
    // given cell that it overlaps
    for (len_t i = 0; i+1 < n; i++) {
        if (isLayer[i]) continue;
        real_t W = 0;
        for (len_t j = 1; j < sym.size(); j++)
            if (sym[j] > f[i]+tol && sym[j-1] < f[i+1]-tol)
                W = std::max(W, sym[j]-sym[j-1]);
        if (f[i+1]-f[i] > W*(1+tol)) {
            this->PrintError(
                "Cell [%.10f, %.10f] is wider than the given cells it overlaps (%e).",
                f[i], f[i+1], W
            );
            return false;
        }
    }

    // Symmetry
    if (symmetric) {
        for (len_t i = 0; i < n; i++) {
            if (f[i] != -f[n-1-i]) {
                this->PrintError("The grid is not mirror symmetric: %.17e != %.17e.", f[i], -f[n-1-i]);
                return false;
            }
        }
    }

    // Mirror symmetry in the trapped region: each face x with |x| < max(xi0T)
    // has its mirror image -x among the faces
    const real_t xTmax = *std::max_element(xi0T.begin(), xi0T.end());
    for (const real_t x : f) {
        if (std::abs(x) < xTmax && !std::binary_search(f.begin(), f.end(), -x)) {
            this->PrintError("The trapped region is not mirror symmetric (%.17e).", x);
            return false;
        }
    }

    // Faces of xi_f far from the boundaries are kept
    real_t xiTmax = 0;
    for (const real_t xT : xi0T)
        xiTmax = std::max(xiTmax, xT);
    real_t maxBase = 0;
    for (len_t i = 1; i < xi_f.size(); i++)
        maxBase = std::max(maxBase, xi_f[i]-xi_f[i-1]);
    for (const real_t x : xi_f) {
        bool far = (x >= 0 || x < -xiTmax);
        for (const real_t xT : xi0T)
            if (xT > 0 && std::min(std::abs(x-xT), std::abs(x+xT)) < maxLayer + 2*maxBase)
                far = false;
        if (far && !std::binary_search(f.begin(), f.end(), x)) {
            this->PrintError("The face %.10f, far from all boundaries, was removed.", x);
            return false;
        }
    }

    // No narrow cell next to a boundary layer cell (except next to a face
    // at xi0 = 0, which is never moved)
    const len_t nc = n-1;
    auto cw = [&f](const len_t k) { return f[k+1]-f[k]; };
    for (len_t j = 0; j < nc; j++) {
        if (!isLayer[j]) continue;
        if (j+2 < nc && !isLayer[j+1] && !isLayer[j+2] && f[j+2] != 0 &&
            cw(j+1) < 0.5*cw(j+2)*(1-tol)) {
            this->PrintError("Narrow cell [%.10f, %.10f] next to a boundary layer.", f[j+1], f[j+2]);
            return false;
        }
        if (j >= 2 && !isLayer[j-1] && !isLayer[j-2] && f[j-1] != 0 &&
            cw(j-1) < 0.5*cw(j-2)*(1-tol)) {
            this->PrintError("Narrow cell [%.10f, %.10f] next to a boundary layer.", f[j-1], f[j]);
            return false;
        }
    }

    return true;
}

/**
 * Without trapped-passing boundaries the grid is unchanged.
 */
bool XiBoundaryLayerInsertion::TestNoBoundaries() {
    const vector<real_t> xi_f = Refined(1e-4, 1.2, 0.05);
    const vector<real_t> zero(10, 0.0);
    vector<real_t> f = Faces(xi_f, zero, 1e-3);
    if (f != xi_f) {
        this->PrintError("The grid was changed although there are no trapped-passing boundaries.");
        return false;
    }
    return true;
}

/**
 * Small cases with known results.
 */
bool XiBoundaryLayerInsertion::TestExact() {
    bool ok = true;
    const vector<real_t> u4 = Uniform(4);       // faces -1, -0.5, 0, 0.5, 1
    const vector<real_t> u20 = Uniform(20);     // spacing 0.1

    // Face 0.6 at d = 0.01 < 0.2 from the cell [0.57, 0.59]: removed, since
    // the cell [0.59, 0.8] is not wider than the given cell [0, 0.6]
    ok &= CheckExact("remove", {-1, -0.8, -0.6, 0, 0.6, 0.8, 1}, {0.58}, 0.02,
        {-1, -0.8, -0.59, -0.57, 0, 0.57, 0.59, 0.8, 1});
    // Face 0.5 at d = 0.05 < 0.5 from the cell [0.35, 0.45]: one cell [0.45, 1]
    // would be wider than 0.5, so it is split into two at 0.725
    ok &= CheckExact("remove, max width", u4, {0.4}, 0.1,
        {-1, -0.725, -0.45, -0.35, 0, 0.35, 0.45, 0.725, 1});
    // Face 0.5 at d = 0.15 < 0.5 from the cell [0.25, 0.35]: moved to
    // (0.35+1)/2 = 0.675
    ok &= CheckExact("equalize coarse", u4, {0.3}, 0.1, {-1, -0.675, -0.35, -0.25, 0, 0.25, 0.35, 0.675, 1});
    // Face 0.5 on the edge of the cell [0.4, 0.5]
    ok &= CheckExact("on edge", u4, {0.45}, 0.1, {-1, -0.5, -0.4, 0, 0.4, 0.5, 1});
    // Cell [0.52, 0.54]: 0.5 is at d = 0.02 < 0.1, and one cell [0.4, 0.52]
    // would be wider than 0.1 (split at 0.46); 0.6 is at d = 0.06 < 0.1
    // (moved to (0.54+0.7)/2 = 0.62)
    auto modified = [&u20](const vector<real_t>& rm, const vector<real_t>& add) {
        vector<real_t> exp;
        for (const real_t x : u20) {
            bool keep = true;
            for (const real_t y : rm) keep &= (std::abs(std::abs(x)-y) > 1e-9);
            if (keep) exp.push_back(x);
        }
        for (const real_t x : add) { exp.push_back(x); exp.push_back(-x); }
        std::sort(exp.begin(), exp.end());
        return exp;
    };
    ok &= CheckExact("equalize", u20, {0.53}, 0.02, modified({0.5, 0.6}, {0.46, 0.52, 0.54, 0.62}));
    // Two faces, 0.3 and 0.4, between the cells around 0.27 and 0.43 (both
    // at d < D from a cell): the gap [0.27005, 0.42995] is split into the
    // fewest equal cells no wider than 0.1, i.e. two. 0.2 and 0.5 are moved
    // to the midpoints of [0.1, 0.26995] and [0.43005, 0.6].
    ok &= CheckExact("two faces between layers", u20, {0.27, 0.43}, 1e-4,
        modified({0.2, 0.3, 0.4, 0.5},
            {0.184975, 0.26995, 0.27005, 0.35, 0.42995, 0.43005, 0.515025}));

    const vector<real_t> b{-1, 0, 1};
    // Overlapping cells are narrowed on both sides, so that each stays
    // centred on its boundary, and meet at the midpoint 0.5025
    ok &= CheckExact("overlap", b, {0.5, 0.505}, 0.01,
        {-1, -0.5075, -0.5025, -0.4975, 0, 0.4975, 0.5025, 0.5075, 1});
    // Boundaries closer than w/2 share one cell
    ok &= CheckExact("merge", b, {0.5, 0.502}, 0.01, {-1, -0.507, -0.495, 0, 0.495, 0.507, 1});
    // The same boundary at two radii
    ok &= CheckExact("duplicate", b, {0.5, 0.5}, 0.01, {-1, -0.505, -0.495, 0, 0.495, 0.505, 1});
    // A gap of 0.004 < w/2 between the cells [0.495, 0.505] and
    // [0.509, 0.519] is closed: they meet at its midpoint 0.507
    ok &= CheckExact("close gap", b, {0.5, 0.514}, 0.01,
        {-1, -0.519, -0.507, -0.495, 0, 0.495, 0.507, 0.519, 1});
    // Three cells close to each other: the cells around 0.5 and 0.506 are
    // narrowed to h = 0.003 on both sides and meet at 0.503, and the cell
    // around 0.506 and the one around 0.5135 (h = 0.00375) meet at the
    // midpoint 0.509375 of the remaining gap [0.509, 0.50975]
    ok &= CheckExact("chain", b, {0.5, 0.506, 0.5135}, 0.01,
        {-1, -0.51725, -0.509375, -0.503, -0.497, 0, 0.497, 0.503, 0.509375, 0.51725, 1});
    // A gap of 0.006 >= w/2 is kept
    ok &= CheckExact("keep gap", b, {0.5, 0.516}, 0.01,
        {-1, -0.521, -0.511, -0.505, -0.495, 0, 0.495, 0.505, 0.511, 0.521, 1});
    // The boundaries +/-0.002 share one cell straddling xi0 = 0
    ok &= CheckExact("straddle 0", b, {0.002}, 0.01, {-1, -0.007, 0.007, 1});
    // The gap of 0.002 between the cells around +/-0.006 is closed: they
    // meet at xi0 = 0
    ok &= CheckExact("meet at 0", b, {0.006}, 0.01, {-1, -0.011, 0, 0.011, 1});
    // Asymmetric grid: the faces -0.2 and -0.1 in the trapped region are
    // replaced by -0.15, the mirror image of 0.15. Then 0.15 (d = 0.1 from
    // [0.25, 0.35], D = 0.15) is moved to 0.125, and likewise -0.15. Below the
    // cell [-0.35, -0.25], -0.6 (d = 0.25, D = 0.4) is moved to -0.675.
    ok &= CheckExact("mirror trapped", {-1, -0.6, -0.2, -0.1, 0, 0.15, 1}, {0.3}, 0.1,
        {-1, -0.675, -0.35, -0.25, -0.125, 0, 0.125, 0.25, 0.35, 1});
    // A face within round-off of xi0 = 0 is put at 0, and not doubled (0.5
    // is moved to 0.675, as in "equalize coarse")
    ok &= CheckExact("round-off at 0", {-1, -0.5, 5.551115123125783e-17, 0.5, 1}, {0.3}, 0.1,
        {-1, -0.675, -0.35, -0.25, 0, 0.25, 0.35, 0.675, 1});
    // The gap of 0.002 to xi0 = 1 is closed: the cell ends at 1
    ok &= CheckExact("close at 1", b, {0.993}, 0.01, {-1, -0.988, 0, 0.988, 1});

    return ok;
}

/**
 * Check the general properties for a range of grids and boundaries.
 */
bool XiBoundaryLayerInsertion::TestProperties() {
    struct Base { vector<real_t> f; bool sym; };
    vector<Base> bases = {
        {Uniform(2), true}, {Uniform(20), true}, {Uniform(101), true}, {Uniform(1000), true},
        {Refined(1e-4, 1.2, 0.05), true}, {Refined(1e-3, 1.05, 0.01), true},
        {Refined(1e-6, 1.5, 0.1), true}
    };
    // A grid refined towards xi0 = +1 only (not symmetric)
    {
        vector<real_t> f = Refined(1e-4, 1.2, 0.02), g;
        for (const real_t x : f) if (x >= 0) g.push_back(x);
        for (const real_t x : Uniform(100)) if (x < 0) g.push_back(x);
        std::sort(g.begin(), g.end());
        bases.push_back({g, false});
    }

    // Trapped-passing boundaries: typical profiles (increasing with radius,
    // xi0T ~ sqrt(2*eps)), a dense set, duplicates and boundaries near 0
    vector<vector<real_t>> sets;
    for (const len_t nr : {1, 5, 20, 100}) {
        vector<real_t> s;
        for (len_t ir = 0; ir < nr; ir++) {
            const real_t eps = 0.3*(ir+0.5)/nr;
            s.push_back(std::sqrt(1 - (1-eps)/(1+eps)));
        }
        sets.push_back(s);
    }
    {
        vector<real_t> s;
        for (len_t i = 0; i < 50; i++) s.push_back(0.4 + 1e-4*i);
        sets.push_back(s);
    }
    sets.push_back({0.3, 0.3, 0.3, 0.6});
    sets.push_back({1e-5, 0.001, 0.0031, 0.2});
    sets.push_back({0.0, 0.5, 0.0, 0.7});

    for (const Base& base : bases)
    for (const vector<real_t>& s : sets)
    for (const real_t w : {1e-5, 1e-4, 1e-3, 1e-2}) {
        if (!CheckProperties(base.f, s, w, base.sym)) {
            this->PrintError(
                "(base grid with " LEN_T_PRINTF_FMT " cells, " LEN_T_PRINTF_FMT
                " boundaries, w = %e)", base.f.size()-1, s.size(), w
            );
            return false;
        }
    }

    return true;
}

/**
 * Check of the detection of boundary layers.
 */
bool XiBoundaryLayerInsertion::TestBoundaryLayerCheck() {
    const real_t xT[] = {0.5, 0};
    const real_t none[] = {0, 0};
    // Uniform grid without boundary layers
    vector<real_t> u;
    for (int i = 0; i <= 20; i++)
        u.push_back(-1 + 0.1*i);
    // The same grid with inserted boundary layers
    const vector<real_t> bl = BL::Insert(u, xT, 2, 1e-3);
    // Manually refined cells with narrow neighbours
    const real_t manual[] = {-1, -0.5003, -0.5002, -0.4999, 0, 0.4999, 0.5002, 0.5003, 1};
    // Boundary layers too wide, compared with the neighbouring cells
    const real_t wide[] = {-1, -0.6, -0.45, -0.4, 0, 0.4, 0.45, 0.6, 1};
    // The boundaries lie on faces
    const real_t onFace[] = {-1, -0.5, 0, 0.5, 1};

    if (BL::HasBoundaryLayers(u.data(), u.size()-1, xT, 2) ||
        !BL::HasBoundaryLayers(bl.data(), bl.size()-1, xT, 2) ||
        !BL::HasBoundaryLayers(manual, 8, xT, 2) ||
        BL::HasBoundaryLayers(wide, 8, xT, 2) ||
        BL::HasBoundaryLayers(onFace, 4, xT, 2) ||
        !BL::HasBoundaryLayers(u.data(), u.size()-1, none, 2)) {
        this->PrintError("Boundary layers are not detected correctly.");
        return false;
    }
    return true;
}

/**
 * Invalid input must be rejected.
 */
bool XiBoundaryLayerInsertion::TestInvalid() {
    auto throws = [](const vector<real_t>& f, const real_t w) {
        const real_t xT = 0.5;
        try { BL::Insert(f, &xT, 1, w); }
        catch (DREAM::FVM::FVMException&) { return true; }
        return false;
    };

    if (!throws({-1, 0, 0.9}, 1e-3) || !throws({-0.9, 0, 1}, 1e-3) ||
        !throws({-1, 0.2, 0.1, 1}, 1e-3) || !throws({1}, 1e-3) ||
        !throws({-1, 0, 1}, 0) || !throws({-1, 0, 1}, -1e-3) || !throws({-1, 0, 1}, 1)) {
        this->PrintError("Invalid input was not rejected.");
        return false;
    }
    if (throws({-1, 0, 1}, 1e-3)) {
        this->PrintError("Valid input was rejected.");
        return false;
    }
    return true;
}

/**
 * Repeated and non-monotone boundaries must give a single shared grid.
 * Check the RR weight on each radial face for a unit pitch-independent
 * radial gradient. The two passing intervals contribute (1-T^2)/2 each.
 */
bool XiBoundaryLayerInsertion::TestFaces() {
    const real_t c[] = {0.35,0.6,0.35}, r[] = {0,0.47,0.6,0.72}, zero[] = {0,0,0};
    const auto base = Uniform(15);
    if (BL::InsertFaces(base,zero,3) != base)
        return false;
    const vector<real_t> aligned = {-1,-0.6,-0.59,-0.35,-0.1,0,0.1,0.35,0.59,0.6,1};
    if (BL::InsertFaces(aligned,c,3) != aligned)
        return false;
    for (bool radial : {false,true}) {
        const auto f = BL::InsertFaces(base,c,3,radial ? r : nullptr);
        for (auto T : c)
            if (!binary_search(f.begin(),f.end(),T) || !binary_search(f.begin(),f.end(),-T))
                return false;
        for (len_t j=1; j<f.size(); j++)
            if (!(f[j]>f[j-1]))
                return false;
        if (!binary_search(f.begin(),f.end(),0))
            return false;
        if (radial) {
            for (auto T : r) {
                real_t plus = 0, minus = 0;
                for (len_t j=1; j<f.size(); j++) {
                    const real_t x = (f[j]+f[j-1])/2, dx = f[j]-f[j-1];
                    if (x>T) plus += x*dx;
                    if (x<-T) minus -= x*dx;
                }
                if (abs(plus-(1-T*T)/2)>1e-14 || abs(plus-minus)>1e-14)
                    return false;
            }
        }
    }
    const real_t close[] = {0.5, 0.5+1e-14};
    try { BL::InsertFaces(base,close,2); }
    catch (DREAM::FVM::FVMException&) { return true; }
    return false;
}

/**
 * Run all tests.
 */
bool XiBoundaryLayerInsertion::Run(bool) {
    bool success = true;

    if (TestNoBoundaries())
        this->PrintOK("The grid is unchanged without trapped-passing boundaries.");
    else success = false;

    if (TestExact())
        this->PrintOK("Small cases give the expected faces.");
    else success = false;

    if (TestProperties())
        this->PrintOK("The grids have the expected properties.");
    else success = false;

    if (TestFaces())
        this->PrintOK("Aligned pitch faces give both signed RR weights.");
    else {
        this->PrintError("Aligned trapped-passing grid test failed.");
        success = false;
    }

    if (TestBoundaryLayerCheck())
        this->PrintOK("Boundary layers are detected correctly.");
    else success = false;

    if (TestInvalid())
        this->PrintOK("Invalid input is rejected.");
    else success = false;

    return success;
}
