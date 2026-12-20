/**
 * Tests for the ADAS rate coefficient interpolation.
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include "ADASRates.hpp"
#include "DREAM/ADAS.hpp"

using namespace DREAMTESTS::_DREAM;


/**
 * Run this test.
 */
bool ADASRates::Run(bool) {
    bool success = true;

    if ((success &= CheckContinuityAtEdges()))
        this->PrintOK("The ADAS rate coefficients are continuous at the table edges.");
    else
        this->PrintError("The ADAS rate coefficients jump at the table edges.");

    return success;
}

/**
 * Check that the rate coefficients are continuous where the density or the
 * temperature leaves the table, i.e. where the interpolation switches to
 * extrapolation. The other coordinate is taken between its grid points,
 * where the bicubic and bilinear interpolations differ.
 */
bool ADASRates::CheckContinuityAtEdges() {
    const len_t NZ = 5;
    const len_t Zs[NZ] = {1, 2, 6, 10, 18};
    // Allowed relative change of the coefficient across an edge
    const real_t TOLERANCE = 1e-6;

    DREAM::ADAS *adas = new DREAM::ADAS();
    bool success = true;

    for (len_t iZ = 0; iZ < NZ; iZ++) {
        const len_t Z = Zs[iZ];
        if (!adas->HasElement(Z))
            continue;

        const len_t NRATES = 5;
        const char *names[NRATES] = {"ACD", "CCD", "SCD", "PLT", "PRB"};
        DREAM::ADASRateInterpolator *rates[NRATES] = {
            adas->GetACD(Z), adas->GetCCD(Z), adas->GetSCD(Z), adas->GetPLT(Z), adas->GetPRB(Z)
        };

        for (len_t ir = 0; ir < NRATES; ir++) {
            real_t jump = 0;
            for (len_t Z0 = 0; Z0 <= Z; Z0++) {
                real_t j = MaxJumpAtEdges(rates[ir], Z0);
                if (j > jump)
                    jump = j;
            }

            if (jump > TOLERANCE) {
                this->PrintError(
                    "Z = " LEN_T_PRINTF_FMT ", %s: the coefficient changes by %.3e "
                    "across a table edge.", Z, names[ir], jump
                );
                success = false;
            }
        }
    }

    delete adas;
    return success;
}

/**
 * Returns the largest relative change of the coefficient for charge state
 * 'Z0' across any of the four table edges (infinity if a value is not
 * finite).
 */
real_t ADASRates::MaxJumpAtEdges(
    DREAM::ADASRateInterpolator *ari, const len_t Z0
) {
    // Step (in log10) to each side of the edge
    const real_t DELTA = 1e-11;

    const len_t nn = ari->GetNn(), nT = ari->GetNT();
    const real_t *logn = ari->GetLogn(), *logT = ari->GetLogT();
    real_t jump = 0;

    auto relchange = [&ari,&Z0](real_t ln1, real_t lT1, real_t ln2, real_t lT2) {
        real_t c1 = ari->Eval(Z0, pow(10, ln1), pow(10, lT1));
        real_t c2 = ari->Eval(Z0, pow(10, ln2), pow(10, lT2));
        // Make non-finite values fail (std::max and '>' would drop a NaN)
        if (!std::isfinite(c1) || !std::isfinite(c2))
            return std::numeric_limits<real_t>::infinity();
        if (c1 == 0 && c2 == 0)
            return (real_t)0;
        return std::abs(c2/c1 - 1);
    };

    // Density edges, with the temperature between its grid points
    for (len_t k = 0; k+1 < nT; k++) {
        const real_t lT = 0.5*(logT[k] + logT[k+1]);
        real_t j1 = relchange(logn[0]+DELTA, lT, logn[0]-DELTA, lT);
        real_t j2 = relchange(logn[nn-1]-DELTA, lT, logn[nn-1]+DELTA, lT);
        jump = std::max(jump, std::max(j1, j2));
    }

    // Temperature edges, with the density between its grid points
    for (len_t k = 0; k+1 < nn; k++) {
        const real_t ln = 0.5*(logn[k] + logn[k+1]);
        real_t j1 = relchange(ln, logT[0]+DELTA, ln, logT[0]-DELTA);
        real_t j2 = relchange(ln, logT[nT-1]-DELTA, ln, logT[nT-1]+DELTA);
        jump = std::max(jump, std::max(j1, j2));
    }

    return jump;
}
