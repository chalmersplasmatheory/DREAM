#include <cmath>
#include <string>
#include <vector>
#include "BootstrapCurrent.hpp"
#include "DREAM/Constants.hpp"
#include "DREAM/Equations/BootstrapCurrent.hpp"
#include "FVM/Grid/AnalyticBRadialGridGenerator.hpp"
#include "FVM/Grid/EmptyMomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"

bool DREAMTESTS::_DREAM::BootstrapCurrent::Run(bool) {
    using Generator = DREAM::FVM::AnalyticBRadialGridGenerator;
    const real_t r[] = {0, 0.5, 1}, psi[] = {0, 0.25, 1}, G[] = {2, 2, 2};
    const real_t one[] = {1, 1, 1}, zero[] = {0, 0, 0};
    auto *profiles = new Generator::shape_profiles{
        3, 3, 3, 3, 3, G, r, psi, r, one, r, zero, r, zero, r
    };
    constexpr len_t nr = 3, ir = 1;
    DREAM::FVM::RadialGrid radial(new Generator(nr, 0, 1, 4, 64, profiles));
    DREAM::FVM::Grid grid(&radial, new DREAM::FVM::EmptyMomentumGrid(&radial));
    grid.Rebuild(0);

    // Put carbon first. This distinguishes the main ion charge from
    // the first species, an assumed hydrogen main ion and Zeff.
    // IonHandler takes ownership of the charge array.
    const len_t *Z = new len_t[]{6, 2};
    std::vector<std::string> names{"C", "He"}, empty;
    constexpr real_t nC = 1e18, nHe = 5e19, ne = 6*nC + 2*nHe, T = 1e3;
    real_t n[10*nr] = {}, N[2*nr], W[2*nr], nc[nr], Tc[nr];
    for (len_t i = 0; i < nr; ++i) {
        n[6*nr+i] = N[i] = nC;
        n[9*nr+i] = N[nr+i] = nHe;
        W[i] = 1.5 * nC * T * DREAM::Constants::ec;
        W[nr+i] = 1.5 * nHe * T * DREAM::Constants::ec;
        nc[i] = ne;
        Tc[i] = T;
    }
    DREAM::FVM::UnknownQuantityHandler u;
    const len_t id = u.InsertUnknown(DREAM::OptionConstants::UQTY_ION_SPECIES, "", &grid, 10);
    u.SetInitialValue(id, n);
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_NI_DENS, "", &grid, 2), N);
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_WI_ENER, "", &grid, 2), W);
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_N_COLD, "", &grid), nc);
    u.SetInitialValue(u.InsertUnknown(DREAM::OptionConstants::UQTY_T_COLD, "", &grid), Tc);
    DREAM::IonHandler ions(&radial, &u, Z, 2, names, empty, empty);
    ions.Rebuild();
    DREAM::CollisionQuantity::collqty_settings settings{};
    DREAM::CoulombLogarithm log(&grid, &u, &ions, DREAM::OptionConstants::MOMENTUMGRID_TYPE_PXI,
        &settings, DREAM::CollisionQuantity::LNLAMBDATYPE_EE);
    log.RebuildRadialTerms();
    DREAM::BootstrapCurrent bs(&grid, &u, &ions, &log);
    bs.Rebuild();

    // At Ti = Te the common geometry cancels in the ratio of collisionalities.
    const real_t charge4 = bs.evaluateIonCollisionFrequency(ir) / bs.evaluateElectronCollisionFrequency(ir)
        * (6.921/4.90) * (ne/nHe) * ions.GetZeff(ir) * log.evaluateLnLambdaT(ir)/log.evaluateLnLambdaII(ir);
    if (!(std::abs(charge4 - 16) < 1e-10)) {
        PrintError("Expected Z_i^4 = 16 for helium, got %.12g.", charge4);
        return false;
    }

    // Differentiate in a charge-state density at fixed N_i and W_i.
    const real_t jac = bs.evaluatePartialCoefficientAlpha(ir, id, 6, 0);
    const auto alpha = [&](real_t density) {
        u.GetUnknownData(id)[6*nr+ir] = density;
        ions.Rebuild();
        bs.Rebuild();
        return bs.getCoefficientAlpha(ir);
    };
    const real_t h = 1e-4*nC;
    const real_t plus = alpha(nC+h);
    const real_t minus = alpha(nC-h);
    const real_t fd = (plus-minus)/(2*h);
    if (!(std::abs(jac-fd) < 1e-5*std::abs(fd))) {
        PrintError("Bootstrap alpha derivative %.12g, finite difference %.12g.", jac, fd);
        return false;
    }
    PrintOK("Bootstrap ion collisionality and alpha derivative agree for a He-C mixture.");
    return true;
}
