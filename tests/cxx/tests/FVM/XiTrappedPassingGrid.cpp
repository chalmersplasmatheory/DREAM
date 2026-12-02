/**
 * Tests for the passing region of the trapped-passing boundary layer pitch
 * grid (XiTrappedPassingBoundaryLayerGridGenerator::PassingRegionFaces()),
 * with and without refinement towards xi0 = 1.
 */

#include <algorithm>
#include <cmath>
#include <vector>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/PXiGrid/XiTrappedPassingBoundaryLayerGridGenerator.hpp"
#include "XiTrappedPassingGrid.hpp"


using namespace DREAMTESTS::FVM;
using namespace std;

using Generator = DREAM::FVM::PXiGrid::XiTrappedPassingBoundaryLayerGridGenerator;


/**
 * Check the faces of a refined passing region:
 *   - the faces start at xi0 = 1, decrease strictly and lie above xiT,
 *   - the first cell has width dxiPassMin,
 *   - the refined cells grow by exactly the factor passGrowth,
 *   - no cell is wider than du = min((1-xiT)/nxiPass, dxiMax), so that no
 *     passing cell is split by the dxiMax criterion in Rebuild(),
 *   - the cell widths never decrease away from xi0 = 1 (including the
 *     last cell, which ends at xiT), and increase by at most a factor
 *     2*passGrowth at the transition to the uniform cells.
 */
bool XiTrappedPassingGrid::CheckFaces(
    const vector<real_t>& faces, const real_t xiT, const len_t nxiPass,
    const real_t dxiPassMin, const real_t passGrowth, const real_t dxiMax,
    const len_t nRefined
) {
    // Faces near xi0 = 1 are represented with an absolute accuracy of
    // ~1e-16, so very narrow cells are compared with an absolute tolerance
    const real_t tol = 1e-9, atol = 1e-15;
    const real_t du = std::min((1-xiT) / nxiPass, dxiMax);

    if (faces.empty() || faces[0] != 1) {
        this->PrintError("Passing region faces do not start at xi0 = 1.");
        return false;
    }

    // Cell widths, from xi0 = 1 down to xiT
    vector<real_t> w;
    for (len_t i = 1; i < faces.size(); i++)
        w.push_back(faces[i-1] - faces[i]);
    w.push_back(faces.back() - xiT);

    for (len_t i = 0; i < w.size(); i++) {
        if (w[i] <= 0) {
            this->PrintError(
                "Non-positive cell width at i = " LEN_T_PRINTF_FMT " (xiT = %.3f, nxiPass = "
                LEN_T_PRINTF_FMT ", dxiPassMin = %e, passGrowth = %.3f).",
                i, xiT, nxiPass, dxiPassMin, passGrowth
            );
            return false;
        } else if (w[i] > du*(1+tol) + atol) {
            this->PrintError(
                "Cell wider than du at i = " LEN_T_PRINTF_FMT ": %e > %e.", i, w[i], du
            );
            return false;
        } else if (std::ceil(w[i] / dxiMax) > 1) {
            // Same criterion as in Rebuild()
            this->PrintError(
                "Cell at i = " LEN_T_PRINTF_FMT " (width %e) would be split by "
                "dxiMax = %e.", i, w[i], dxiMax
            );
            return false;
        } else if (i > 0 && w[i] < w[i-1]*(1-tol) - atol) {
            this->PrintError(
                "Cell widths decrease away from xi0 = 1 at i = " LEN_T_PRINTF_FMT
                ": %e < %e (xiT = %.3f, nxiPass = " LEN_T_PRINTF_FMT ", dxiPassMin = %e, "
                "passGrowth = %.3f).", i, w[i], w[i-1], xiT, nxiPass, dxiPassMin, passGrowth
            );
            return false;
        } else if (i > 0 && w[i] > 2*passGrowth*w[i-1]*(1+tol) + atol) {
            this->PrintError(
                "Cell width increases by more than 2*passGrowth at i = " LEN_T_PRINTF_FMT
                ": %e -> %e.", i, w[i-1], w[i]
            );
            return false;
        }
    }

    if (std::abs(w[0]-dxiPassMin) > tol*dxiPassMin + atol) {
        this->PrintError("The first cell has width %e, expected %e.", w[0], dxiPassMin);
        return false;
    }
    for (len_t i = 1; i < nRefined; i++) {
        if (std::abs(w[i] - passGrowth*w[i-1]) > tol*w[i] + atol) {
            this->PrintError(
                "Refined cells " LEN_T_PRINTF_FMT " and " LEN_T_PRINTF_FMT " have the size "
                "ratio %f, expected %f.", i-1, i, w[i]/w[i-1], passGrowth
            );
            return false;
        }
    }

    return true;
}

/**
 * Without refinement, the faces must be identical (bit for bit) to those
 * of the original implementation, 1 - i*(1-xiT)/nxiPass.
 */
bool XiTrappedPassingGrid::TestUnrefined() {
    const real_t xiTs[] = {0, 0.1, 0.30860670, 0.5, 0.78783860, 0.95};
    const len_t nxiPasses[] = {1, 2, 3, 4, 7, 10, 50, 333, 1000};

    for (const real_t xiT : xiTs) {
        for (const len_t nxiPass : nxiPasses) {
            len_t nRefined = 99;
            // dxiMax is not used without refinement
            vector<real_t> faces = Generator::PassingRegionFaces(xiT, nxiPass, 0, 1.2, 1e-3, &nRefined);

            if (faces.size() != nxiPass || nRefined != 0) {
                this->PrintError(
                    "Unrefined passing region has " LEN_T_PRINTF_FMT " faces and "
                    LEN_T_PRINTF_FMT " refined cells, expected " LEN_T_PRINTF_FMT " and 0 "
                    "(xiT = %.3f).", faces.size(), nRefined, nxiPass, xiT
                );
                return false;
            }
            for (len_t i = 0; i < nxiPass; i++) {
                real_t x = 1 - i*(1-xiT) / nxiPass;
                if (faces[i] != x) {
                    this->PrintError(
                        "Unrefined passing region differs from the original implementation "
                        "at i = " LEN_T_PRINTF_FMT ": %.17e != %.17e (xiT = %.3f, nxiPass = "
                        LEN_T_PRINTF_FMT ").", i, faces[i], x, xiT, nxiPass
                    );
                    return false;
                }
            }
        }
    }

    return true;
}

/**
 * Check the refined passing region for a range of parameters.
 */
bool XiTrappedPassingGrid::TestRefined() {
    const real_t xiTs[] = {0, 0.30860670, 0.78783860, 0.95};
    const len_t nxiPasses[] = {1, 4, 20};
    const real_t dxiPassMins[] = {1e-10, 1e-6, 2e-4, 1e-3, 1e-2};
    const real_t passGrowths[] = {1.05, 1.2, 1.5, 2.0};
    const real_t dxiMaxs[] = {2, 0.1, 0.03, 0.01, 0.005, 1.0/3};

    len_t nChecked = 0;
    for (const real_t xiT : xiTs)
    for (const len_t nxiPass : nxiPasses)
    for (const real_t dxiPassMin : dxiPassMins)
    for (const real_t passGrowth : passGrowths)
    for (const real_t dxiMax : dxiMaxs) {
        const real_t du = std::min((1-xiT) / nxiPass, dxiMax);
        len_t nRefined;
        vector<real_t> faces;

        try {
            faces = Generator::PassingRegionFaces(xiT, nxiPass, dxiPassMin, passGrowth, dxiMax, &nRefined);
        } catch (DREAM::FVM::FVMException&) {
            // At least one cell can always be refined if dxiPassMin <= du/2
            if (dxiPassMin <= du*(1-1e-9)/2) {
                this->PrintError(
                    "Refinement failed although dxiPassMin = %e <= du/2 = %e.",
                    dxiPassMin, du/2
                );
                return false;
            }
            continue;
        }

        if (nRefined == 0) {
            this->PrintError("No refined cells for dxiPassMin = %e, du = %e.", dxiPassMin, du);
            return false;
        }
        if (!CheckFaces(faces, xiT, nxiPass, dxiPassMin, passGrowth, dxiMax, nRefined))
            return false;

        nChecked++;
    }

    if (nChecked == 0) {
        this->PrintError("No refined passing region was checked.");
        return false;
    }

    return true;
}

/**
 * Invalid input must be rejected.
 */
bool XiTrappedPassingGrid::TestInvalid() {
    auto throws = [](auto f) {
        try { f(); }
        catch (DREAM::FVM::FVMException&) { return true; }
        return false;
    };

    // dxiPassMin larger than the unrefined passing cells (du = 0.05)
    if (!throws([]() { Generator::PassingRegionFaces(0.8, 4, 0.06, 1.2); })) {
        this->PrintError("dxiPassMin > du was not rejected.");
        return false;
    }
    // dxiPassMin larger than dxiMax (du = 0.05 > dxiMax = 0.01)
    if (!throws([]() { Generator::PassingRegionFaces(0.8, 4, 0.02, 1.2, 0.01); })) {
        this->PrintError("dxiPassMin > dxiMax was not rejected.");
        return false;
    }
    // Too many refined cells
    if (!throws([]() { Generator::PassingRegionFaces(0.0, 1, 1e-6, 1.0001); })) {
        this->PrintError("An excessive number of refined cells was not rejected.");
        return false;
    }
    // Too small dxiPassMin, negative dxiPassMin and passGrowth <= 1
    if (!throws([]() { Generator g(0.1, 4, 1, 1e-4, 1e-17, 1.2); })) {
        this->PrintError("dxiPassMin = 1e-17 was not rejected.");
        return false;
    }
    if (!throws([]() { Generator g(0.1, 4, 1, 1e-4, -1e-3, 1.2); })) {
        this->PrintError("dxiPassMin < 0 was not rejected.");
        return false;
    }
    if (!throws([]() { Generator g(0.1, 4, 1, 1e-4, 1e-3, 1.0); })) {
        this->PrintError("passGrowth = 1 was not rejected.");
        return false;
    }
    // Valid settings must not throw
    if (throws([]() { Generator g(0.1, 4, 1, 1e-4, 0, 1.2); }) ||
        throws([]() { Generator g(0.1, 4, 1, 1e-4, 1e-3, 1.2); })) {
        this->PrintError("Valid settings were rejected.");
        return false;
    }

    return true;
}

/**
 * Run all tests.
 */
bool XiTrappedPassingGrid::Run(bool) {
    bool success = true;

    if (TestUnrefined())
        this->PrintOK("The unrefined passing region is identical to the original implementation.");
    else
        success = false;

    if (TestRefined())
        this->PrintOK("The refined passing region has the expected cell widths.");
    else
        success = false;

    if (TestInvalid())
        this->PrintOK("Invalid refinement settings are rejected.");
    else
        success = false;

    return success;
}
