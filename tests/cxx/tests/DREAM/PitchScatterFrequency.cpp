#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include "PitchScatterFrequency.hpp"
#include "DREAM/Constants.hpp"
#include "DREAM/Equations/CoulombLogarithm.hpp"
#include "DREAM/Equations/PitchScatterFrequency.hpp"
#include "DREAM/IonHandler.hpp"
#include "FVM/Grid/EmptyMomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/UnknownQuantityHandler.hpp"

bool DREAMTESTS::_DREAM::PitchScatterFrequency::Run(bool) {
    auto *kinetic = InitializeGridRCylPXi(1, 8, 4, 2, 0, 2);
    std::unique_ptr<DREAM::FVM::RadialGrid> radial(kinetic->GetRadialGrid());
    std::unique_ptr<DREAM::FVM::Grid> grid(kinetic);
    DREAM::FVM::Grid fluid(radial.get(), new DREAM::FVM::EmptyMomentumGrid(radial.get()));
    fluid.Rebuild(0);

    constexpr real_t n = 1e20, theta = 0.2;
    const real_t T = theta * DREAM::Constants::mc2inEV;
    const real_t ni[] = {0, n};
    // IonHandler takes ownership of the charge array.
    const len_t *Z = new len_t[]{1};
    std::vector<std::string> names{"H"}, empty;
    DREAM::FVM::UnknownQuantityHandler u;
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_ION_SPECIES, "", &fluid, 2), ni);
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_N_COLD, "", &fluid), &n);
    const len_t idT = u.InsertUnknown(DREAM::OptionConstants::UQTY_T_COLD, "", &fluid);
    u.SetInitialValue(idT, &T);
    DREAM::IonHandler ions(radial.get(), &u, Z, 1, names, empty, empty);
    ions.Rebuild();

    DREAM::CollisionQuantity::collqty_settings settings{};
    settings.collfreq_mode = DREAM::OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_FULL;
    settings.collfreq_type = DREAM::OptionConstants::COLLQTY_COLLISION_FREQUENCY_TYPE_COMPLETELY_SCREENED;
    settings.lnL_type = DREAM::OptionConstants::COLLQTY_LNLAMBDA_THERMAL;
    const auto type = DREAM::OptionConstants::MOMENTUMGRID_TYPE_PXI;
    DREAM::CoulombLogarithm ee(kinetic, &u, &ions, type, &settings, DREAM::CollisionQuantity::LNLAMBDATYPE_EE);
    DREAM::CoulombLogarithm ei(kinetic, &u, &ions, type, &settings, DREAM::CollisionQuantity::LNLAMBDATYPE_EI);
    DREAM::PitchScatterFrequency nuD(kinetic, &u, &ions, &ei, &ee, type, &settings);
    ee.Rebuild();
    ei.Rebuild();
    nuD.Rebuild();

    // Maxwell-Juttner average of the transverse Beliaev-Budker tensor,
    // Braams & Karney (1987), Eq. (4a). Derivatives use a five-point
    // difference of this independent integral in theta with h = 1e-4.
    const struct { real_t p, M, dMdTheta; } reference[] = {
        {0.2, 0.243612989283091,  -0.498282542023},
        {0.5, 0.536331595021678,  -0.856269005780},
        {1.0, 0.791006063148226,  -0.663090149537}
    };
    const real_t L = ee.evaluateLnLambdaT(0);
    for (const auto &v : reference) {
        // Fully ionized H with a common thermal logarithm adds one ion
        // term. dL/dT = 1/T for both species.
        const real_t pref = n * nuD.evaluatePreFactorAtP(v.p, settings.collfreq_mode);
        const real_t M = nuD.evaluateAtP(0, v.p)/(pref*L) - 1;
        const real_t dMdTheta = (T*nuD.evaluatePartialAtP(0, v.p, idT, 0)/pref - (1+M))/(theta*L);
        if (!(std::abs(M-v.M) < 1e-8 && std::abs(dMdTheta-v.dMdTheta) < 1e-7)) {
            PrintError("At p=%g, M=%.12g and dM/dTheta=%.12g, expected %.12g and %.12g.",
                v.p, M, dMdTheta, v.M, v.dMdTheta);
            return false;
        }
    }
    PrintOK("Thermal electron pitch scattering and its temperature derivative agree with direct quadrature.");
    return true;
}
