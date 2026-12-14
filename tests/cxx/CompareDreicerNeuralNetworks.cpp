/**
 * Tool for comparing the original Dreicer neural network
 * ('DreicerNeuralNetwork', Hesslow et al, JPP 85 (2019)) with the extended
 * Dreicer neural network ('DreicerNeuralNetworkExtended').
 *
 * Random plasmas consisting of either pure (fully ionized) deuterium, or
 * deuterium and neon or argon (at a random charge state) are generated, and
 * only samples for which both networks should be valid and accurate are kept:
 *
 *   - T and E/E_D are within the range of validity of both networks
 *     (T in [1 eV, 10 keV], E/E_D in [0.015, 0.03]),
 *   - all network inputs are within MAX_STD standard deviations of the
 *     mean of the training data of both networks (StandardScaler values),
 *   - at least one of the networks gives a runaway rate of at least
 *     MIN_RATE (smaller rates are physically irrelevant).
 *
 * NOTE: The composition inputs of a pure deuterium plasma (Zeff = 1,
 * Zeff0 = 0, Z0/Z = 1, Z*Z0 = 1, nfree/ntot = 1) are more than MAX_STD
 * standard deviations from the mean of the training data of both networks
 * (in particular Z0/Z), since both were trained mostly on plasmas with
 * impurities. For pure deuterium samples, only nfree, E/E_D and T are
 * therefore checked against the training data.
 *
 * For each sample, the runaway rates given by both networks and by the
 * Connor-Hastie formula (with and without corrections) are evaluated using
 * the same DREAM classes as are used in simulations. The networks are said
 * to disagree if the ratio between their rates exceeds TOLERANCE.
 *
 * Two files are written:
 *
 *   <prefix>_all.csv          All compared samples, sorted by the ratio
 *                             (rate extended / rate original), from the
 *                             smallest to the largest ratio.
 *   <prefix>_disagree.csv     Samples for which the networks disagree,
 *                             sorted with the largest disagreement first,
 *                             i.e. by |log(rate extended / rate original)|
 *                             (so that e.g. ratios of 4 and 1/4 count as
 *                             equally large disagreements).
 *
 * All quantities in the files are in physical units (not standardized).
 *
 * Usage:
 *
 *   compare_dreicer_nn [N_SAMPLES [SEED [OUTPUT_PREFIX]]]
 *
 * N_SAMPLES:     Number of samples to compare (default: 1000).
 * SEED:          Seed for the random number generator (default: 1).
 * OUTPUT_PREFIX: Prefix of output files (default: 'dreicer_nn_comparison').
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>
#include "DREAM/Init.h"
#include "DREAM/IonHandler.hpp"
#include "DREAM/Constants.hpp"
#include "DREAM/Equations/ConnorHastie.hpp"
#include "DREAM/Equations/DreicerNeuralNetwork.hpp"
#include "DREAM/Equations/DreicerNeuralNetworkExtended.hpp"
#include "DREAM/Equations/RunawayFluid.hpp"
#include "DREAM/Settings/OptionConstants.hpp"
#include "FVM/Grid/Grid.hpp"
#include "FVM/Grid/CylindricalRadialGridGenerator.hpp"
#include "FVM/Grid/EmptyMomentumGrid.hpp"
#include "FVM/Grid/RadialGrid.hpp"
#include "FVM/Interpolator1D.hpp"
#include "FVM/UnknownQuantityHandler.hpp"

using namespace std;

// The networks disagree if the ratio between their rates exceeds this value
const real_t TOLERANCE = 1.2;
// Samples where both networks give a smaller rate (m^-3 s^-1) are skipped
const real_t MIN_RATE = 1e10;
// Maximum number of standard deviations from the mean of the training data
const real_t MAX_STD = 2;
// Range of E/E_D. Below 0.015 the networks are extrapolated (if enabled)
const real_t EED_MIN = DREAM::DreicerNeuralNetworkExtended::EED_EXTRAPOLATION;
const real_t EED_MAX = DREAM::DreicerNeuralNetworkExtended::EED_MAX;
// Range of temperatures (eV)
const real_t T_MIN = DREAM::DreicerNeuralNetworkExtended::T_MIN;
const real_t T_MAX = DREAM::DreicerNeuralNetworkExtended::T_MAX;
// Number of samples evaluated together (one per radial grid point)
const len_t BATCH_SIZE = 500;
// Magnetic field strength (does not affect the Dreicer rates)
const real_t B0 = 5;

// Normalization of the network inputs, in the order
//   Zeff, Zeff0, Z0/Z, Z*Z0, log(nfree), nfree/ntot, E/E_D, log(T/mc^2)
// The original network uses the natural logarithm, and the extended network
// uses the base-2 logarithm. These are copies of the (private) values in
// 'src/Equations/DreicerNeuralNetwork.cpp' and
// 'src/Equations/DreicerNeuralNetworkExtended.cpp' and must be kept in sync.
const real_t ORIGINAL_MEAN[8] = {7.1561340244, 9.20374749346, 0.105979895644, 7.08910012241, 47.8203654981, 0.536347788327, 0.0699809427188, -9.4087288982};
const real_t ORIGINAL_STD[8]  = {4.96121897262, 5.58308339503, 0.195384621847, 4.98281996514, 2.45185472351, 0.304090526425, 0.0345813696948, 2.28862902169};
const real_t EXTENDED_MEAN[8] = {2.10810774e+01, 2.82017521e+01, 7.38071567e-02, 2.10983857e+01, 7.69522879e+01, 5.43177210e-01, 2.03586074e-02, -1.33561196e+01};
const real_t EXTENDED_STD[8]  = {1.80374041e+01, 2.22031619e+01, 1.78512595e-01, 1.79763317e+01, 6.82267261e+00, 2.81902166e-01, 5.45041698e-03, 3.32066381e+00};

// Ion species: deuterium, neon and argon
const len_t N_IONS = 3;
const len_t Z_IONS[N_IONS] = {1, 10, 18};
// Index of the impurity species for pure deuterium samples (no impurity)
const len_t PURE_D = 0;

/**
 * Definition of a random plasma, and the results of the comparison.
 */
struct Sample {
    // Plasma definition
    len_t iImpurity;    // Index of impurity species in 'Z_IONS' (or PURE_D)
    len_t Z0;           // Charge state of impurity
    real_t nD;          // Deuterium density (fully ionized; m^-3)
    real_t nImp;        // Impurity density (m^-3)
    real_t T;           // Electron temperature (eV)
    real_t EED;         // Electric field, normalized to the Dreicer field

    // Derived quantities (network inputs; not standardized)
    real_t E, ED, Zeff, Zeff0, Z0_Z, Z0Z, nfree, nfree_ntot, tauEE;

    // Runaway rates (m^-3 s^-1)
    real_t rateOriginal, rateExtended, rateCH, rateCHnocorr;
    real_t ratio;       // rateExtended / rateOriginal
};


/**
 * Returns 'true' if all inputs are within 'MAX_STD' standard deviations
 * of the mean of the training data. If 'onlyPlasmaParameters' is 'true',
 * only log(nfree), E/E_D and log(T/mc^2) are checked (and not the inputs
 * describing the plasma composition).
 */
bool WithinTrainingData(
    const real_t input[8], const real_t mean[8], const real_t std[8],
    const bool onlyPlasmaParameters=false
) {
    for (len_t i = 0; i < 8; i++) {
        if (onlyPlasmaParameters && i != 4 && i != 6 && i != 7)
            continue;
        if (!(fabs(input[i]-mean[i])/std[i] <= MAX_STD))
            return false;
    }
    return true;
}

/**
 * Generate a random plasma.
 */
Sample RandomSample(mt19937_64& rng) {
    uniform_real_distribution<real_t> U(0, 1);
    Sample s;

    // Pure deuterium, deuterium + neon or deuterium + argon
    // (each with probability 1/3)
    s.iImpurity = min((len_t)(3*U(rng)), (len_t)2);
    s.nD        = pow(10, 19 + 2*U(rng));

    if (s.iImpurity == PURE_D) {
        s.Z0    = 0;
        s.nImp  = 0;
    } else {
        s.Z0    = min((len_t)(U(rng) * (Z_IONS[s.iImpurity]+1)), Z_IONS[s.iImpurity]);
        // The networks' training data are dominated by impurities
        // (the original network has <Z0/Z> = 0.1), so the impurity
        // density is sampled in [0.03, 10] x nD
        s.nImp  = s.nD * pow(10, -1.5 + 2.5*U(rng));
    }
    s.T         = T_MIN * pow(T_MAX/T_MIN, U(rng));
    s.EED       = EED_MIN + (EED_MAX-EED_MIN)*U(rng);

    return s;
}

/**
 * Evaluate the runaway rates for the given samples, using the same DREAM
 * classes as in a simulation. Each sample is placed at its own radial grid
 * point.
 */
void EvaluateSamples(vector<Sample>& samples) {
    const len_t nr = samples.size();

    // Grid
    auto *rg = new DREAM::FVM::RadialGrid(new DREAM::FVM::CylindricalRadialGridGenerator(nr, B0));
    auto *grid = new DREAM::FVM::Grid(rg, new DREAM::FVM::EmptyMomentumGrid(rg));
    grid->Rebuild(0);

    // Unknowns
    len_t nZ0 = 0;
    for (len_t i = 0; i < N_IONS; i++)
        nZ0 += Z_IONS[i] + 1;

    auto *uqh = new DREAM::FVM::UnknownQuantityHandler();
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_ION_SPECIES, "0", grid, nZ0);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_N_COLD,  "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_N_HOT,   "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_N_RE,    "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_N_TOT,   "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_T_COLD,  "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_F_HOT,   "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_E_FIELD, "0", grid);
    uqh->InsertUnknown(DREAM::OptionConstants::UQTY_J_TOT,   "0", grid);

    vector<real_t> nions(nZ0*nr, 0.0), ncold(nr), ntot(nr), T(nr), zero(nr, 0.0), E(nr, 1.0);
    for (len_t ir = 0; ir < nr; ir++) {
        const Sample& s = samples[ir];
        len_t offset = 0;
        for (len_t iIon = 0; iIon < N_IONS; iIon++) {
            for (len_t Z0 = 0; Z0 <= Z_IONS[iIon]; Z0++, offset++) {
                real_t ni = 0;
                if (iIon == 0 && Z0 == 1)
                    ni = s.nD;
                else if (s.iImpurity != PURE_D && iIon == s.iImpurity && Z0 == s.Z0)
                    ni = s.nImp;

                nions[offset*nr + ir] = ni;
                ncold[ir] += Z0*ni;
                ntot[ir]  += Z_IONS[iIon]*ni;
            }
        }
        T[ir] = s.T;
    }

    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_ION_SPECIES, nions.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_N_COLD, ncold.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_N_HOT, zero.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_N_RE, zero.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_N_TOT, ntot.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_T_COLD, T.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_F_HOT, zero.data());
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_J_TOT, zero.data());
    // (placeholder; the electric field is passed explicitly to the rate functions)
    uqh->SetInitialValue(DREAM::OptionConstants::UQTY_E_FIELD, E.data());

    // Ions
    vector<string> names(N_IONS, ""), tritiumNames(0), hydrogenNames(0);
    auto *ions = new DREAM::IonHandler(rg, uqh, Z_IONS, N_IONS, names, tritiumNames, hydrogenNames);
    ions->Rebuild();

    // Collision quantities and RunawayFluid (same settings as in the
    // RunawayFluid unit test)
    auto *cqPc = new DREAM::CollisionQuantity::collqty_settings;
    auto *cqEc = new DREAM::CollisionQuantity::collqty_settings;
    cqPc->collfreq_type = cqEc->collfreq_type = DREAM::OptionConstants::COLLQTY_COLLISION_FREQUENCY_TYPE_PARTIALLY_SCREENED;
    cqPc->collfreq_mode = cqEc->collfreq_mode = DREAM::OptionConstants::COLLQTY_COLLISION_FREQUENCY_MODE_SUPERTHERMAL;
    cqPc->lnL_type      = cqEc->lnL_type      = DREAM::OptionConstants::COLLQTY_LNLAMBDA_ENERGY_DEPENDENT;
    cqPc->pstar_mode    = cqEc->pstar_mode    = DREAM::OptionConstants::COLLQTY_PSTAR_MODE_COLLISIONLESS;
    cqPc->bremsstrahlung_mode = DREAM::OptionConstants::EQTERM_BREMSSTRAHLUNG_MODE_NEGLECT;
    cqEc->bremsstrahlung_mode = DREAM::OptionConstants::EQTERM_BREMSSTRAHLUNG_MODE_STOPPING_POWER;

    auto gridtype = DREAM::OptionConstants::MOMENTUMGRID_TYPE_PXI;
    auto *lnLEE = new DREAM::CoulombLogarithm(grid, uqh, ions, gridtype, cqPc, DREAM::CollisionQuantity::LNLAMBDATYPE_EE);
    auto *lnLEI = new DREAM::CoulombLogarithm(grid, uqh, ions, gridtype, cqPc, DREAM::CollisionQuantity::LNLAMBDATYPE_EI);
    auto *nuS   = new DREAM::SlowingDownFrequency(grid, uqh, ions, lnLEE, lnLEI, gridtype, cqPc);
    auto *nuD   = new DREAM::PitchScatterFrequency(grid, uqh, ions, lnLEI, lnLEE, gridtype, cqPc);
    auto *distRE = new DREAM::AnalyticDistributionRE(
        rg, uqh, nuD, cqEc, DREAM::AnalyticDistributionRE::RE_PITCH_DIST_FULL,
        100*sqrt(numeric_limits<real_t>::epsilon())
    );

    real_t comptonFlux = 0.0, comptonFlux_t = 0.0;
    auto *comptonFlux_i = new DREAM::FVM::Interpolator1D(
        1, 1, &comptonFlux_t, &comptonFlux, DREAM::FVM::Interpolator1D::INTERP_NEAREST, false
    );

    const bool extrapolateDreicer = true;   // (default in DREAM; not used for E/E_D >= 0.015)
    auto *REFluid = new DREAM::RunawayFluid(
        grid, uqh, nuS, nuD, lnLEE, extrapolateDreicer, lnLEI, ions, distRE, cqPc, cqEc,
        DREAM::OptionConstants::CONDUCTIVITY_MODE_BRAAMS, DREAM::OptionConstants::EQTERM_DREICER_MODE_NONE,
        DREAM::OptionConstants::COLLQTY_ECEFF_MODE_FULL, DREAM::OptionConstants::EQTERM_AVALANCHE_MODE_FLUID,
        DREAM::OptionConstants::EQTERM_COMPTON_MODE_NEGLECT, comptonFlux_i,
        5.8844190260298, 1.2, 0.8, 0.0
    );
    REFluid->Rebuild(0);

    // Dreicer rate models
    DREAM::DreicerNeuralNetwork nnOriginal(REFluid);
    DREAM::DreicerNeuralNetworkExtended nnExtended(REFluid);
    DREAM::ConnorHastie ch(REFluid), chNoCorr(REFluid);
    ch.IncludeCorrections(true);
    chNoCorr.IncludeCorrections(false);

    for (len_t ir = 0; ir < nr; ir++) {
        Sample& s = samples[ir];

        s.ED         = REFluid->GetDreicerElectricField(ir);
        s.E          = s.EED * s.ED;
        s.tauEE      = REFluid->GetElectronCollisionTimeThermal(ir);
        s.nfree      = ions->GetFreeElectronDensityFromQuasiNeutrality(ir);
        s.nfree_ntot = s.nfree / ntot[ir];
        s.Zeff       = ions->GetZeff(ir);
        s.Zeff0      = ions->evaluateZeff0(ir);
        s.Z0_Z       = ions->evaluateZ0_Z(ir);
        s.Z0Z        = ions->evaluateZ0Z(ir);

        s.rateOriginal = nnOriginal.RunawayRate(ir, s.E, ntot[ir], s.T);
        s.rateExtended = nnExtended.RunawayRate(ir, s.E, ntot[ir], s.T);
        s.rateCH       = ch.RunawayRate(ir, s.E, s.nfree, s.Zeff);
        s.rateCHnocorr = chNoCorr.RunawayRate(ir, s.E, s.nfree, s.Zeff);
        s.ratio        = s.rateExtended / s.rateOriginal;
    }

    // (cleaned up in the same way as in the RunawayFluid unit test)
    delete REFluid;
    delete uqh;
}

/**
 * Returns 'true' if the given sample is in the range where
 * both networks should be valid and accurate.
 */
bool IsValidSample(const Sample& s) {
    const real_t mc2 = DREAM::Constants::mc2inEV;
    const real_t inOriginal[8] = {s.Zeff, s.Zeff0, s.Z0_Z, s.Z0Z, log(s.nfree),  s.nfree_ntot, s.EED, log(s.T/mc2)};
    const real_t inExtended[8] = {s.Zeff, s.Zeff0, s.Z0_Z, s.Z0Z, log2(s.nfree), s.nfree_ntot, s.EED, log2(s.T/mc2)};

    const bool pureD = (s.iImpurity == PURE_D);
    return (
        WithinTrainingData(inOriginal, ORIGINAL_MEAN, ORIGINAL_STD, pureD) &&
        WithinTrainingData(inExtended, EXTENDED_MEAN, EXTENDED_STD, pureD)
    );
}

/**
 * Write the given samples to a CSV file.
 */
void WriteCSV(const string& filename, const vector<Sample>& samples) {
    const char *impurityNames[N_IONS] = {"none (pure D)", "Ne", "Ar"};
    FILE *f = fopen(filename.c_str(), "w");
    if (f == nullptr) {
        fprintf(stderr, "ERROR: Unable to open '%s' for writing.\n", filename.c_str());
        exit(1);
    }

    fprintf(f,
        "impurity,Z0,nD [m^-3],nImpurity [m^-3],T [eV],E [V/m],ED [V/m],E/ED,"
        "Zeff,Zeff0,Z0/Z,Z*Z0,nfree [m^-3],nfree/ntot,tauEE [s],"
        "rate original [m^-3 s^-1],rate extended [m^-3 s^-1],"
        "rate Connor-Hastie [m^-3 s^-1],rate Connor-Hastie no corr. [m^-3 s^-1],"
        "extended/original\n"
    );
    for (const Sample& s : samples)
        fprintf(f,
            "%s," LEN_T_PRINTF_FMT ",%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
            "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
            "%.6e,%.6e,%.6e,%.6e,%.6e\n",
            impurityNames[s.iImpurity], s.Z0, s.nD, s.nImp, s.T, s.E, s.ED, s.EED,
            s.Zeff, s.Zeff0, s.Z0_Z, s.Z0Z, s.nfree, s.nfree_ntot, s.tauEE,
            s.rateOriginal, s.rateExtended, s.rateCH, s.rateCHnocorr, s.ratio
        );

    fclose(f);
}

/**
 * Returns the given percentile of the given (sorted) values.
 */
real_t Percentile(const vector<real_t>& sorted, const real_t p) {
    if (sorted.empty()) return NAN;
    len_t i = (len_t)round(p/100.0 * (sorted.size()-1));
    return sorted[i];
}

/**
 * Print statistics for the ratio between the networks for
 * the samples for which 'select' returns true.
 */
template<typename F>
void PrintStatistics(const char *label, const vector<Sample>& samples, F select) {
    vector<real_t> r;
    len_t nAgree = 0;
    for (const Sample& s : samples) {
        if (!select(s)) continue;
        r.push_back(s.ratio);
        if (s.ratio <= TOLERANCE && s.ratio >= 1/TOLERANCE)
            nAgree++;
    }

    if (r.empty()) {
        printf("  %-22s %6d samples\n", label, 0);
        return;
    }

    sort(r.begin(), r.end());
    printf(
        "  %-22s %6zu samples   agree: %5.1f%%   extended/original: "
        "median %8.3g   10-90%%: %8.3g - %8.3g\n",
        label, r.size(), 100.0*nAgree/r.size(),
        Percentile(r, 50), Percentile(r, 10), Percentile(r, 90)
    );
}


int main(int argc, char *argv[]) {
    const len_t nSamples = (argc > 1 ? (len_t)atol(argv[1]) : 1000);
    const unsigned long seed = (argc > 2 ? strtoul(argv[2], nullptr, 10) : 1);
    const string prefix = (argc > 3 ? argv[3] : "dreicer_nn_comparison");

    dream_initialize();

    mt19937_64 rng(seed);
    vector<Sample> compared;
    len_t nGenerated = 0, nValid = 0, nSmall = 0;

    // Generate and evaluate samples in batches, until enough
    // valid samples have been found
    while (compared.size() < nSamples) {
        if (nGenerated > 1000*nSamples) {
            fprintf(stderr, "WARNING: Too few valid samples found. Stopping.\n");
            break;
        }

        vector<Sample> batch(BATCH_SIZE);
        for (auto& s : batch)
            s = RandomSample(rng);
        nGenerated += BATCH_SIZE;

        EvaluateSamples(batch);

        for (const Sample& s : batch) {
            if (!IsValidSample(s))
                continue;
            nValid++;

            if (s.rateOriginal < MIN_RATE && s.rateExtended < MIN_RATE) {
                nSmall++;
                continue;
            }

            if (compared.size() < nSamples)
                compared.push_back(s);
        }
    }

    // Samples for which the networks disagree, largest disagreement first
    vector<Sample> disagree;
    for (const Sample& s : compared)
        if (!(s.ratio <= TOLERANCE && s.ratio >= 1/TOLERANCE))
            disagree.push_back(s);

    sort(disagree.begin(), disagree.end(), [](const Sample& a, const Sample& b) {
        return fabs(log(a.ratio)) > fabs(log(b.ratio));
    });

    // All samples, from the smallest to the largest ratio
    sort(compared.begin(), compared.end(), [](const Sample& a, const Sample& b) {
        return a.ratio < b.ratio;
    });

    WriteCSV(prefix + "_all.csv", compared);
    WriteCSV(prefix + "_disagree.csv", disagree);

    // Summary
    printf("\nCOMPARISON OF ORIGINAL AND EXTENDED DREICER NEURAL NETWORKS\n\n");
    printf("Generated samples:                        " LEN_T_PRINTF_FMT "\n", nGenerated);
    printf("  within both networks' training data:    " LEN_T_PRINTF_FMT "\n", nValid);
    printf("  skipped (both rates < %.0e m^-3 s^-1):   " LEN_T_PRINTF_FMT "\n", MIN_RATE, nSmall);
    printf("  compared:                               %zu\n", compared.size());
    printf("Networks disagree (ratio > %.2f):         %zu (%.1f%%)\n\n",
        TOLERANCE, disagree.size(), compared.empty() ? 0.0 : 100.0*disagree.size()/compared.size());

    PrintStatistics("All samples", compared, [](const Sample&) { return true; });
    PrintStatistics("Pure D (*)", compared, [](const Sample& s) { return s.iImpurity == PURE_D; });
    PrintStatistics("Neon", compared, [](const Sample& s) { return s.iImpurity == 1; });
    PrintStatistics("Argon", compared, [](const Sample& s) { return s.iImpurity == 2; });
    PrintStatistics("T < 10 eV", compared, [](const Sample& s) { return s.T < 10; });
    PrintStatistics("T = 10-100 eV", compared, [](const Sample& s) { return s.T >= 10 && s.T < 100; });
    PrintStatistics("T = 100-1000 eV", compared, [](const Sample& s) { return s.T >= 100 && s.T < 1000; });
    PrintStatistics("T > 1 keV", compared, [](const Sample& s) { return s.T >= 1000; });
    PrintStatistics("E/ED = 0.015-0.020", compared, [](const Sample& s) { return s.EED < 0.02; });
    PrintStatistics("E/ED = 0.020-0.025", compared, [](const Sample& s) { return s.EED >= 0.02 && s.EED < 0.025; });
    PrintStatistics("E/ED = 0.025-0.030", compared, [](const Sample& s) { return s.EED >= 0.025; });

    printf("\n(*) The composition of a pure D plasma is outside the training data of both networks.\n");
    printf("\nWrote all compared samples to '%s_all.csv'.\n", prefix.c_str());
    printf("Wrote samples where the networks disagree to '%s_disagree.csv'.\n", prefix.c_str());

    dream_finalize();

    return 0;
}
