/**
 * Test for the 'Grid' class in the FVM library.
 */

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <unistd.h>
#include <softlib/SFile.h>
#include "FVM/FVMException.hpp"
#include "FVM/Grid/NumericBRadialGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiCustomGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiUniformGridGenerator.hpp"
#include "UnitTest.hpp"
#include "Grid.hpp"

#include <cmath>
#include <memory>
#include "FVM/Grid/AnalyticBRadialGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PUniformGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGrid.hpp"
#include "FVM/Grid/PXiGrid/PXiMomentumGridGenerator.hpp"
#include "FVM/Grid/PXiGrid/XiCustomGridGenerator.hpp"


using namespace DREAMTESTS::FVM;

/**
 * Check whether a general radial grid can be appropriately
 * constructed.
 */
bool Grid::CheckGridRCylPXi() {
    bool success = true;

    DREAM::FVM::Grid *grid = this->InitializeGridRCylPXi();

    ///////////////////////////////////////////////////////
    // Try to access all elements on the grid. We don't
    // check whether the values are correct, but rather
    // just whether all of them are set. Since we don't
    // make any assumptions about the types of grids, this
    // test will only be able to indicate on basic memory
    // errors.
    ///////////////////////////////////////////////////////
    real_t sr = 0, sp1 = 0, sp2 = 0;
    for (len_t ir = 0; ir < grid->GetNr(); ir++) {
        sr += grid->GetRadialGrid()->GetR(ir)
            + grid->GetRadialGrid()->GetR_f(ir)
            - grid->GetRadialGrid()->GetR_f(ir+1);

        DREAM::FVM::MomentumGrid *mg = grid->GetMomentumGrid(ir);

        for (len_t j = 0; j < mg->GetNp2(); j++) {
            sp2 += mg->GetP2(j) + (mg->GetP2_f(j) + mg->GetP2_f(j+1));

            for (len_t i = 0; i < mg->GetNp1(); i++) {
                sp1 += mg->GetP1(i) + (mg->GetP1_f(i) + mg->GetP1_f(i+1));
            }
        }
    }

    delete grid;

    return success;
}

/**
 * Compare the metric in a cell that straddles zero with the direct pitch
 * integral of the represented trapped orbit.
 */
bool Grid::CheckZeroCrossingPitchCell() {
    using namespace DREAM::FVM;
    static const real_t r[] = {0, 1}, one[] = {1, 1}, zero[] = {0, 0};
    auto *profiles = new AnalyticBRadialGridGenerator::shape_profiles{
        2, 2, 2, 2, 2, one, r, zero, r, one, r, zero, r, zero, r
    };
    auto radial = std::make_unique<RadialGrid>(
        new AnalyticBRadialGridGenerator(1, 0.29, 0.31, 1, 128, profiles)
    );
    const real_t faces[] = {-1, -0.01, 0.02, 1};
    auto *momentum = new PXiGrid::MomentumGridGenerator(
        new PXiGrid::PUniformGridGenerator(1, 0, 2),
        new PXiGrid::XiCustomGridGenerator(faces, 3)
    );
    DREAM::FVM::Grid grid(radial.get(), new PXiGrid::PXiMomentumGrid(momentum, 0, radial.get()));
    grid.Rebuild(0);

    const real_t reference = radial->GetFluxSurfaceAverager()->EvaluateCellAveragedBounceIntegralOverP2(
        0, faces[1], faces[2], FLUXGRIDTYPE_DISTRIBUTION,
        RadialGrid::BA_FUNC_UNITY, nullptr, RadialGrid::BA_PARAM_UNITY
    );
    const real_t metric = grid.GetVpOverP2AtZero(0)[1];
    // The grid uses a linear approximation in pitch for this narrow cell.
    if (!(reference > 0 && std::abs(metric - reference) < 5e-3 * reference)) {
        this->PrintError("Zero-crossing pitch cell metric %.8g, direct average %.8g.", metric, reference);
        return false;
    }
    return true;
}

/**
 * A smooth circular field has V' proportional to xi0 near zero. Loading
 * that field from a table must preserve this scaling across the poloidal join.
 */
bool Grid::CheckDeeplyTrappedVolume() {
    namespace FVM = DREAM::FVM;
    constexpr len_t nTheta = 64, nRadius = 17;
    constexpr double R0 = 4.2;
    std::array<double, nTheta> theta;
    std::array<double, nRadius> psi{};
    std::array<double, nTheta * nRadius> R, Z, Bphi, zero{};
    for (len_t j = 0; j < nTheta; j++) {
        theta[j] = 2 * M_PI * j / nTheta;
        for (len_t i = 0; i < nRadius; i++) {
            const double r = i / double(nRadius - 1);
            const len_t k = j * nRadius + i;
            R[k] = r * std::cos(theta[j]);
            Z[k] = r * std::sin(theta[j]);
            Bphi[k] = R0 / (R0 + R[k]);
        }
    }

    const char *tmpdir = std::getenv("TMPDIR");
    std::string path = tmpdir && *tmpdir ? tmpdir : "/tmp";
    path += "/dream-grid-XXXXXX.h5";
    const int fd = mkstemps(path.data(), 3);
    if (fd < 0) {
        PrintError("Unable to create a temporary LUKE equilibrium.");
        return false;
    }
    close(fd);
    const struct TemporaryFile {
        const std::string &path;
        ~TemporaryFile() { std::remove(path.c_str()); }
    } file{path};

    const std::unique_ptr<SFile> sf(SFile::Create(path, SFILE_MODE_WRITE));
    const sfilesize_t dims[] = {nTheta, nRadius};
    sf->CreateStruct("equil");
    sf->WriteString("equil/id", "circular");
    sf->WriteScalar("equil/Rp", R0);
    sf->WriteScalar("equil/Zp", 0);
    sf->WriteList("equil/psi_apRp", psi.data(), nRadius);
    sf->WriteList("equil/theta", theta.data(), nTheta);
    sf->WriteMultiArray("equil/ptx", R.data(), 2, dims);
    sf->WriteMultiArray("equil/pty", Z.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBx", zero.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBy", zero.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBPHI", Bphi.data(), 2, dims);
    sf->Close();

    const real_t a = 0.00936;
    const real_t faces[] = {-1, -0.4, -a, 0, a, 0.4, 1};
    const len_t firstPositive = 3;
    FVM::RadialGrid radial(new FVM::NumericBRadialGridGenerator(1, 0, 1, path));
    auto *momentum = new FVM::PXiGrid::MomentumGridGenerator(
        new FVM::PXiGrid::PUniformGridGenerator(2, 0, 2),
        new FVM::PXiGrid::XiCustomGridGenerator(faces, 6)
    );
    FVM::Grid grid(&radial, new FVM::PXiGrid::PXiMomentumGrid(momentum, 0, &radial));
    grid.Rebuild(0);

    const real_t ratio = grid.GetVp_f2(0, 0, firstPositive + 1) / grid.GetVp(0, 0, firstPositive);
    if (std::abs(ratio - 2) < 0.01) {
        PrintOK("Deeply trapped face-to-centre volume ratio is %.6f in a tabulated circular field.", ratio);
        return true;
    }
    PrintError("Expected a deeply trapped face-to-centre volume ratio near 2, got %.6f.", ratio);
    return false;
}
/**
 * Write a circular LUKE equilibrium with the outboard midplane, where B is
 * minimal, at theta = -thetaShift. Returns an empty string on failure.
 */
static std::string WriteShiftedCircularLUKE(const std::function<real_t(real_t)> &thetaShift) {
    constexpr len_t nTheta = 64, nRadius = 17;
    constexpr double R0 = 3.0;
    std::array<double, nTheta> theta;
    std::array<double, nRadius> psi{};
    std::array<double, nTheta * nRadius> R, Z, Bx, By, Bphi;
    for (len_t j = 0; j < nTheta; j++) {
        theta[j] = 2 * M_PI * j / nTheta;
        for (len_t i = 0; i < nRadius; i++) {
            const double r = i / double(nRadius - 1);
            const double t = theta[j] + thetaShift(r);
            const len_t k = j * nRadius + i;
            R[k] = r * std::cos(t);
            Z[k] = r * std::sin(t);
            Bphi[k] = R0 / (R0 + R[k]);
            const double Bp = 0.2 * r / (R0 + R[k]);
            Bx[k] = -Bp * std::sin(t);
            By[k] = Bp * std::cos(t);
        }
    }

    const char *tmpdir = std::getenv("TMPDIR");
    std::string path = tmpdir && *tmpdir ? tmpdir : "/tmp";
    path += "/dream-grid-XXXXXX.h5";
    const int fd = mkstemps(path.data(), 3);
    if (fd < 0)
        return "";
    close(fd);

    const std::unique_ptr<SFile> sf(SFile::Create(path, SFILE_MODE_WRITE));
    const sfilesize_t dims[] = {nTheta, nRadius};
    sf->CreateStruct("equil");
    sf->WriteString("equil/id", "shifted circular");
    sf->WriteScalar("equil/Rp", R0);
    sf->WriteScalar("equil/Zp", 0);
    sf->WriteList("equil/psi_apRp", psi.data(), nRadius);
    sf->WriteList("equil/theta", theta.data(), nTheta);
    sf->WriteMultiArray("equil/ptx", R.data(), 2, dims);
    sf->WriteMultiArray("equil/pty", Z.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBx", Bx.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBy", By.data(), 2, dims);
    sf->WriteMultiArray("equil/ptBPHI", Bphi.data(), 2, dims);
    sf->Close();
    return path;
}
static std::string WriteShiftedCircularLUKE(real_t thetaShift) {
    return WriteShiftedCircularLUKE([thetaShift](real_t) { return thetaShift; });
}

/**
 * Moving theta = 0 across the B minimum relabels the same field, so V' and
 * the bounce averages must not change. In one labelling theta_Bmin > theta_Bmax,
 * and trapped orbits are stored with theta_b1 > theta_b2.
 */
bool Grid::CheckWrappedTrappedOrbitVolume() {
    namespace FVM = DREAM::FVM;
    const real_t shift = 0.05;
    const std::string paths[] = {WriteShiftedCircularLUKE(-shift), WriteShiftedCircularLUKE(shift)};
    const struct TemporaryFiles {
        const std::string *paths;
        ~TemporaryFiles() { for (len_t k = 0; k < 2; k++) std::remove(paths[k].c_str()); }
    } files{paths};
    if (paths[0].empty() || paths[1].empty()) {
        PrintError("Unable to create a temporary LUKE equilibrium.");
        return false;
    }

    const len_t nr = 4, nxi = 10;
    {
        std::unique_ptr<FVM::RadialGrid> radial[2];
        std::unique_ptr<FVM::Grid> grid[2];
        for (len_t k = 0; k < 2; k++) {
            radial[k] = std::make_unique<FVM::RadialGrid>(
                new FVM::NumericBRadialGridGenerator(nr, 0, 0.9, paths[k])
            );
            auto *momentum = new FVM::PXiGrid::MomentumGridGenerator(
                new FVM::PXiGrid::PUniformGridGenerator(2, 0, 2),
                new FVM::PXiGrid::XiUniformGridGenerator(nxi)
            );
            grid[k] = std::make_unique<FVM::Grid>(
                radial[k].get(), new FVM::PXiGrid::PXiMomentumGrid(momentum, 0, radial[k].get())
            );
            grid[k]->Rebuild(0);
        }

        // V' and the bounce averages a p-xi grid stores (except {xi}, which
        // vanishes on trapped orbits), on the distribution grid and on the
        // radial, p and xi flux grids. Cells whose trapped flag differs between
        // the labellings (pitch within roundoff of xi0T) are skipped.
        struct Quantity {
            const char *name;
            const real_t *(FVM::Grid::*get)(const len_t) const;
            int face;  // 0: distribution grid, 1: p flux grid, 2: xi flux grid, 3: radial flux grid
        };
        const Quantity quantities[] = {
            {"V'", &FVM::Grid::GetVp, 0}, {"V'_f1", &FVM::Grid::GetVp_f1, 1}, {"V'_f2", &FVM::Grid::GetVp_f2, 2},
            {"V'_fr", &FVM::Grid::GetVp_fr, 3},
            {"{xi^2/B}_f1", &FVM::Grid::GetBA_xi2OverB_f1, 1}, {"{xi^2/B}_f2", &FVM::Grid::GetBA_xi2OverB_f2, 2},
            {"{B^3}_f1", &FVM::Grid::GetBA_B3_f1, 1}, {"{B^3}_f2", &FVM::Grid::GetBA_B3_f2, 2}
        };
        const len_t np = 2;
        for (const Quantity &q : quantities)
            for (len_t ir = 0; ir < nr + (q.face == 3); ir++) {
                const real_t *a = ((*grid[0]).*q.get)(ir), *b = ((*grid[1]).*q.get)(ir);
                const len_t n1 = np + (q.face == 1), n2 = nxi + (q.face == 2);
                real_t scale = 0;
                for (len_t k = 0; k < n1*n2; k++)
                    scale = std::max(scale, std::abs(a[k]));
                for (len_t j = 0; j < n2; j++)
                    for (len_t i = 0; i < n1; i++) {
                        auto trapped = [&](const FVM::Grid &g) {
                            switch (q.face) {
                                case 0: return g.IsTrapped(ir, i, j);
                                case 1: return g.IsTrapped_f1(ir, i, j);
                                case 2: return g.IsTrapped_f2(ir, i, j);
                                default: return g.IsTrapped_fr(ir, i, j);
                            }
                        };
                        if (trapped(*grid[0]) != trapped(*grid[1]))
                            continue;
                        const real_t ref = a[j*n1 + i], wrapped = b[j*n1 + i];
                        // Bounce points are found to 1e-7*(1+|theta|), so the two labellings
                        // differ by about N*delta/W ~ 30*7e-7/0.3 ~ 7e-5 for N = 30 trapped
                        // quadrature points and orbit widths W above 0.3.
                        if (std::abs(wrapped - ref) > 1e-4 * scale) {
                            PrintError(
                                "%s at ir = " LEN_T_PRINTF_FMT ", i = " LEN_T_PRINTF_FMT
                                ", j = " LEN_T_PRINTF_FMT " changes from %.8g to %.8g when theta = 0 moves across B_min.",
                                q.name, ir, i, j, ref, wrapped
                            );
                            return false;
                        }
                    }
            }
    }

    PrintOK("V' and bounce averages do not depend on where theta = 0 lies relative to B_min.");
    return true;
}

/**
 * The stored B_min and B_max must bound B on every flux surface, also when
 * the extrema lie close to theta = 0 and pi, the edges of the half planes
 * that the extremum search covers.
 */
bool Grid::CheckFieldExtremaNearHalfPlaneEdge() {
    namespace FVM = DREAM::FVM;
    // B_min lies at theta = -shift and B_max at pi - shift. In the last case
    // the shift changes sign between neighbouring tabulated surfaces, so the
    // angle interpolated from them and the extremum lie on opposite sides of
    // theta = 0 and pi on some surfaces.
    const struct {
        const char *name;
        len_t nr;
        std::function<real_t(real_t)> shift;
    } cases[] = {
        {"-0.03", 4, [](real_t) { return 0.03; }},
        {"-0.01", 4, [](real_t) { return 0.01; }},
        {"0.01", 4, [](real_t) { return -0.01; }},
        {"0.03", 4, [](real_t) { return -0.03; }},
        {"0.1 tanh((r - 0.4)/0.05)", 20, [](real_t r) { return -0.1 * std::tanh((r - 0.4) / 0.05); }}
    };
    for (const auto &c : cases) {
        const std::string path = WriteShiftedCircularLUKE(c.shift);
        const struct TemporaryFile {
            const std::string &path;
            ~TemporaryFile() { std::remove(path.c_str()); }
        } file{path};
        if (path.empty()) {
            PrintError("Unable to create a temporary LUKE equilibrium.");
            return false;
        }

        const len_t nr = c.nr, ntheta = 20000;
        auto *generator = new FVM::NumericBRadialGridGenerator(nr, 0, 0.9, path);
        FVM::RadialGrid radial(generator);
        auto *momentum = new FVM::PXiGrid::MomentumGridGenerator(
            new FVM::PXiGrid::PUniformGridGenerator(2, 0, 2),
            new FVM::PXiGrid::XiUniformGridGenerator(10)
        );
        FVM::Grid grid(&radial, new FVM::PXiGrid::PXiMomentumGrid(momentum, 0, &radial));
        try {
            grid.Rebuild(0);
        } catch (const FVM::FVMException &ex) {
            // A B_min above the true minimum gives B/B_min < 1 on the orbit
            PrintError("B_min at theta = %s: grid construction failed: %s", c.name, ex.what());
            return false;
        }

        for (len_t ir = 0; ir < nr; ir++) {
            real_t Bmin = std::numeric_limits<real_t>::max(), Bmax = 0;
            for (len_t it = 0; it < ntheta; it++) {
                const real_t B = generator->BAtTheta(ir, 2 * M_PI * it / ntheta);
                Bmin = std::min(Bmin, B);
                Bmax = std::max(Bmax, B);
            }
            const real_t tol = 1e-10 * Bmin;
            if (radial.GetBmin(ir) > Bmin + tol || radial.GetBmax(ir) < Bmax - tol) {
                PrintError(
                    "B_min at theta = %s, ir = " LEN_T_PRINTF_FMT ": stored Bmin = %.12g, Bmax = %.12g,"
                    " but B ranges from %.12g to %.12g on the flux surface.",
                    c.name, ir, radial.GetBmin(ir), radial.GetBmax(ir), Bmin, Bmax
                );
                return false;
            }
        }
    }

    PrintOK("The stored B extrema bound B also next to theta = 0 and pi.");
    return true;
}

/**
 * DREAM takes the minor radius of each flux surface from ptx at theta
 * index 0, so it must increase from surface to surface. A file where
 * theta = 0 points inboard, fully or partly, must be rejected with an
 * error that says so.
 */
bool Grid::CheckRadialCoordinateFromOutboardPoint() {
    namespace FVM = DREAM::FVM;
    // theta = 0 lies at the angle 'shift' from the outboard midplane. In the
    // last case it turns from inboard to outboard with radius, so r first
    // decreases and then increases.
    const struct {
        const char *name;
        std::function<real_t(real_t)> shift;
    } cases[] = {
        {"2", [](real_t) { return 2.0; }},
        {"pi", [](real_t) { return M_PI; }},
        {"pi (1 - r)", [](real_t r) { return M_PI * (1 - r); }}
    };
    for (const auto &c : cases) {
        const std::string path = WriteShiftedCircularLUKE(c.shift);
        const struct TemporaryFile {
            const std::string &path;
            ~TemporaryFile() { std::remove(path.c_str()); }
        } file{path};
        if (path.empty()) {
            PrintError("Unable to create a temporary LUKE equilibrium.");
            return false;
        }

        bool rejected = false;
        try {
            FVM::RadialGrid radial(new FVM::NumericBRadialGridGenerator(4, 0, 0.9, path));
            auto *momentum = new FVM::PXiGrid::MomentumGridGenerator(
                new FVM::PXiGrid::PUniformGridGenerator(2, 0, 2),
                new FVM::PXiGrid::XiUniformGridGenerator(4)
            );
            FVM::Grid grid(&radial, new FVM::PXiGrid::PXiMomentumGrid(momentum, 0, &radial));
            grid.Rebuild(0);
        } catch (const FVM::FVMException &ex) {
            rejected = std::string(ex.what()).find("must increase") != std::string::npos;
            if (!rejected) {
                PrintError("theta = 0 at %s rad from outboard: unexpected error: %s", c.name, ex.what());
                return false;
            }
        }
        if (!rejected) {
            PrintError("A LUKE file with theta = 0 at %s rad from outboard was accepted.", c.name);
            return false;
        }
    }

    PrintOK("LUKE files whose r at theta = 0 does not increase are rejected.");
    return true;
}

/**
 * Run all Grid tests.
 * Returns 'true' if all tests passed. 'false' otherwise.
 */
bool Grid::Run(bool) {
    bool success = true;
    
    // Construct a general grid (where each radius has its
    // own momentum grid)
    if (CheckGridRCylPXi())
        this->PrintOK("Successfully constructed a cylindrical r-grid, with p/xi momentum grid.");
    else {
        success = false;
        this->PrintError("Failed to construct a cylindrical r-grid with p/xi momentum grid.");
    }

    if (CheckZeroCrossingPitchCell())
        this->PrintOK("The zero-crossing pitch cell metric agrees with the direct average.");
    else
        success = false;

    if (!CheckDeeplyTrappedVolume())
        success = false;

    if (!CheckWrappedTrappedOrbitVolume())
        success = false;

    if (!CheckFieldExtremaNearHalfPlaneEdge())
        success = false;

    if (!CheckRadialCoordinateFromOutboardPoint())
        success = false;

    // TODO
    // - Multiple radii, one momentum grid
    // - One radius, full momentum grid
    
    return success;
}
