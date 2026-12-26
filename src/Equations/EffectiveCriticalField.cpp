/**
 * Calculates the effective critical electric field
 * Settings parameters: 
 * - collQtySettings->collfreq_type (completely screened or not)
 * - Eceff_mode: 
 *  COLLQTY_ECEFF_MODE_EC_TOT      // Gives Ectot including all bound electrons (or Ec_free if no impurities/complete screening)
 *  COLLQTY_ECEFF_MODE_CYLINDRICAL // Sets Eceff using the Hesslow formula ignoring trapping effects.
 *  COLLQTY_ECEFF_MODE_SIMPLE      // An approximate numerical calculation with a simplified account of trapping effects
 *  COLLQTY_ECEFF_MODE_FULL        // Full 'Lehtinen theory' expression.
 * 
 * 
 */
#include "DREAM/DREAMException.hpp"
#include <gsl/gsl_errno.h>
#include "FVM/GSLException.hpp"
#include "DREAM/Equations/EffectiveCriticalField.hpp"

#include <algorithm>
#include <cmath>

using namespace DREAM;

/**
 * Constructor.
 */
EffectiveCriticalField::EffectiveCriticalField(ParametersForEceff *par, AnalyticDistributionRE *analyticRE)
    : Eceff_mode(par->Eceff_mode), collSettingsForEc(par->collSettingsForEc), 
    rGrid(par->rGrid), nuS(par->nuS), nuD(par->nuD), ions(par->ions), lnLambda(par->lnLambda)
{
	// If we need to do bounce averages we should make sure that
	// the magnetic field has exactly one min/max on each field line.
    if (Eceff_mode == OptionConstants::COLLQTY_ECEFF_MODE_FULL) {
		if (rGrid->HasMagneticFieldMultipleOptima())
			throw DREAMException(
				"Cannot use the 'FULL' Eceff model in magnetic fields "
				"with multiple minima/maxima along field lines."
			);
	}

    nr = rGrid->GetNr();
    this->fdfsolve = gsl_root_fdfsolver_alloc(gsl_root_fdfsolver_secant);

    gsl_parameters.nuS = par->nuS;
    gsl_parameters.fmin = par->fmin;
    gsl_parameters.collSettingsForEc = par->collSettingsForEc;
    gsl_parameters.analyticDist = analyticRE;

    real_t synchrotronPrefactor = Constants::ec * Constants::ec * Constants::ec * Constants::ec 
                / ( 6.0 * M_PI * Constants::eps0 * Constants::me * Constants::me * Constants::me
                * Constants::c * Constants::c * Constants::c);
    AveragedSynchrotronTerm = new REPitchDistributionAveragedBACoeff(
        rGrid, analyticRE, &(FVM::RadialGrid::BA_FUNC_B_CUBED), nullptr, 
        FVM::RadialGrid::BA_PARAM_B_CUBED, [](real_t xi0){return 1.0-xi0*xi0;},
        [synchrotronPrefactor,this](len_t ir, real_t p){
            return -p*sqrt(1+p*p)*synchrotronPrefactor*rGrid->GetBmin(ir)*rGrid->GetBmin(ir);
    });
    AveragedEFieldTerm = new REPitchDistributionAveragedBACoeff(
        rGrid, analyticRE, &(FVM::RadialGrid::BA_FUNC_XI), nullptr, 
        FVM::RadialGrid::BA_PARAM_XI, [](real_t xi0){return xi0;},
        [this](len_t ir, real_t){
            return Constants::ec  / (Constants::me * Constants::c) 
                * sqrt(rGrid->GetFSA_B2(ir)) / rGrid->GetFSA_B(ir);
    });
    gsl_parameters.EFieldTerm = AveragedEFieldTerm;
    gsl_parameters.SynchrotronTerm = AveragedSynchrotronTerm;
}

/**
 * Destructor
 */
EffectiveCriticalField::~EffectiveCriticalField(){ 
    DeallocateQuantities();
    delete AveragedEFieldTerm;
    delete AveragedSynchrotronTerm; 
    gsl_root_fdfsolver_free(fdfsolve);
}

/**
 * Deallocator
 */
void EffectiveCriticalField::DeallocateQuantities(){
    if(ECRIT_ECEFFOVERECTOT_PREV != nullptr){
        delete [] ECRIT_ECEFFOVERECTOT_PREV;
        delete [] ECRIT_POPTIMUM_PREV;
    }
}

/** 
 * To be called when the grid has been rebuilt; 
 * will reallocate memory for and calculates 
 * grid-dependent quantities
 */
bool EffectiveCriticalField::GridRebuilt(){
    DeallocateQuantities();
    nr = rGrid->GetNr();
    ECRIT_ECEFFOVERECTOT_PREV = new real_t[nr];
    ECRIT_POPTIMUM_PREV = new real_t[nr];
    // Initial guess: Eceff/Ectot \approx 1.0
    // with a corresponding critical momentum at p=10mc  
    for(len_t ir=0; ir<nr; ir++){ 
        ECRIT_ECEFFOVERECTOT_PREV[ir] = ECEFFOVERECTOT_INITGUESS;
        ECRIT_POPTIMUM_PREV[ir] = POPTIMUM_INITGUESS;
    }

    gsl_parameters.Eterm = 0;
    gsl_parameters.p_ex_lo = 0;
    gsl_parameters.p_ex_up = 0; 


    if ((Eceff_mode == OptionConstants::COLLQTY_ECEFF_MODE_SIMPLE) || (Eceff_mode == OptionConstants::COLLQTY_ECEFF_MODE_FULL)){
        AveragedEFieldTerm->GridRebuilt();
        AveragedSynchrotronTerm->GridRebuilt();
    }
    return true;
}

namespace {
    using Params = EffectiveCriticalField::UContributionParams;
    constexpr real_t MIN_TRIAL_P = 0.1, MAX_MOMENTUM = 1000;

    // Fit over +/-0.4% in p. Limit each move to about a factor two.
    constexpr real_t LOG_P_SPACING = 0.004, MAX_LOG_P_STEP = 0.7;

    // At fixed p, the collision frequencies are independent of E and
    // GetAatP is linear in E. Only the two pitch averages change.
    struct MomentumBalance {
        const Params &q;
        const real_t p, drag, A;

        MomentumBalance(const Params &q, real_t p, real_t field)
            : q(q), p(p), drag(p*q.nuS->evaluateAtP(q.ir, p, q.collSettingsForEc)),
              A(q.analyticDist->GetAatP(q.ir, p, q.collSettingsForEc, &field)) {}

        real_t Electric(real_t E, real_t pitch) const {
            return E*q.EFieldTerm->EvaluateREPitchDistAverage(q.ir, p, &pitch);
        }

        real_t Synchrotron(real_t pitch) const {
            return q.SynchrotronTerm->EvaluateREPitchDistAverage(q.ir, p, &pitch);
        }
    };

    // Find the positive zero of U(p,E) by secant iteration in log(E).
    // The log ratio stays well scaled even for a poor initial field.
    bool BalanceField(const Params &q, real_t p, real_t &E, bool *radiationDominated = nullptr) {
        const MomentumBalance b(q, p, 1);
        if (!(b.drag > 0 && b.A > 0 && std::isfinite(b.A)))
            return false;

        real_t x = std::log(E), prevX = 0, prevF = 0;
        for (int i = 0; i < 12; ++i) {
            const real_t A = b.A*E;
            const real_t gain = b.Electric(E, A);
            const real_t loss = b.drag - b.Synchrotron(A);
            if (!(gain > 0 && loss > 0))
                return false;
            const real_t f = std::log(gain/loss);
            if (std::abs(f) < 1e-11) {
                // Check for competing minima when synchrotron losses
                // account for more than 75% of the momentum loss.
                if (radiationDominated)
                    *radiationDominated = loss > 4*b.drag;
                return true;
            }
            if (!std::isfinite(f) || (i && f == prevF))
                return false;

            // Unit slope for the first step, i.e. rescale E by loss/gain.
            const real_t dx = i ? f*(x-prevX)/(f-prevF) : f;
            prevX = x;
            prevF = f;
            x -= dx;
            E = std::exp(x);
            if (!(E > 0 && std::isfinite(E)))
                return false;
        }
        return false;
    }

    // When synchrotron losses dominate, the interpolated pitch averages
    // can give several nearby extrema. Check for positive acceleration
    // elsewhere at the proposed threshold before accepting a local minimum.
    real_t CheckNearbyMomenta(Params &q, real_t p, real_t E) {
        q.Eterm = E;
        real_t best = p, minF = 0;
        // Sample both sides, doubling the log-distance every two probes
        // to resolve narrow as well as widely separated minima.
        for (real_t d = 2*LOG_P_SPACING; d < MAX_LOG_P_STEP; d *= std::sqrt(2.0)) {
            for (real_t offset : {-d, d}) {
                const real_t trial = p*std::exp(offset);
                if (trial <= MIN_TRIAL_P || trial >= MAX_MOMENTUM)
                    continue;
                const real_t f = EffectiveCriticalField::UAtPFunc(trial, &q);
                if (f < minF) {
                    minF = f;
                    best = trial;
                }
            }
        }
        return best;
    }

    // If U increases through zero at E=E0(p), the first field for which
    // any p accelerates is min_p E0(p). Fit a parabola in log(p), using
    // the sign of the slope to safeguard the step if the fit is poor.
    bool FindBalanceMinimum(Params &q, real_t p, real_t E) {
        constexpr real_t h = LOG_P_SPACING, maxStep = MAX_LOG_P_STEP;
        const real_t ratio = std::exp(h);
        real_t lo = MIN_TRIAL_P, hi = MAX_MOMENTUM;
        bool checked = false;

        for (int i = 0; i < 20; ++i) {
            if (!(p > lo && p < hi && p*ratio < MAX_MOMENTUM && E > 0 && std::isfinite(E)))
                return false;
            bool radiative;
            if (!BalanceField(q, p, E, &radiative))
                return false;
            real_t left = E, right = E;
            if (!BalanceField(q, p/ratio, left) || !BalanceField(q, p*ratio, right))
                return false;

            const real_t curvature = (left-E) + (right-E);
            const real_t step = curvature > 0 ? 0.5*h*(left-right)/curvature
                                               : (left > right ? maxStep : -maxStep);
            if (std::abs(step) <= h) {
                const real_t minimum = E - 0.5*curvature*(step/h)*(step/h);
                if (!(minimum > 0 && std::isfinite(minimum)))
                    return false;
                if (radiative && !checked) {
                    checked = true;
                    const real_t better = CheckNearbyMomenta(q, p, minimum);
                    if (better != p) {
                        // Keep the new search near the better sample. An
                        // unrestricted step can jump back to the first minimum.
                        const real_t width = std::exp(0.5*std::abs(std::log(better/p)));
                        lo = std::max(MIN_TRIAL_P, better/width);
                        hi = std::min(MAX_MOMENTUM, better*width);
                        p = better;
                        continue;
                    }
                }
                q.p_optimum = p*std::exp(step);
                q.Eterm = minimum;
                return true;
            }

            if (left < right)
                hi = p;
            else
                lo = p;
            p *= std::exp(std::clamp(step, -maxStep, maxStep));
            if (p <= lo || p >= hi)
                p = std::sqrt(lo*hi);
        }
        return false;
    }
}

/**
 * Calculates and stores the effective critical field for runaway generation.
 * The calculation is based on Eq (21) in Hesslow et al, PPCF 60, 074010 (2018)
 * but has been generalized to account for inhomogeneous magnetic fields. The
 * method implemented here is outlined in DREAM/doc/notes/theory.
 * Essentially, the critical effective electric field is defined as the E
 * for which the maximum (with respect to p) of U(p) equals 0. Here, U
 * is the net momentum advection term averaged over an analytic pitch
 * angle distribution.
 */
void EffectiveCriticalField::CalculateEffectiveCriticalField(const real_t *Ec_tot, const real_t *Ec_free, real_t *effectiveCriticalField){
    switch (Eceff_mode)
    {
        case OptionConstants::COLLQTY_ECEFF_MODE_EC_TOT : { // or COLLQTY_ECEFF_MODE_NOSCREENING to be consistent with 
                                                            // for example GetConnorHastieField_NOSCREENING?
            if(collSettingsForEc->collfreq_type==OptionConstants::COLLQTY_COLLISION_FREQUENCY_TYPE_COMPLETELY_SCREENED)
                for(len_t ir=0; ir<nr; ir++)
                    effectiveCriticalField[ir] = Ec_free[ir];
            else
                for(len_t ir=0; ir<nr; ir++)
                    effectiveCriticalField[ir] = Ec_tot[ir]; 
        } 
        break;
        case OptionConstants::COLLQTY_ECEFF_MODE_CYLINDRICAL : 
            for(len_t ir=0; ir<nr; ir++)
                effectiveCriticalField[ir] = CalculateEceffPPCFPaper(ir);
        break;
        case OptionConstants::COLLQTY_ECEFF_MODE_SIMPLE : 
            [[fallthrough]];
        case OptionConstants::COLLQTY_ECEFF_MODE_FULL : {  
            gsl_function_fdf UExtremumFunc;
            for (len_t ir=0; ir<nr; ir++){
                gsl_parameters.ir = ir;
                const real_t p = ECRIT_POPTIMUM_PREV[ir];
                const real_t ratio = ECRIT_ECEFFOVERECTOT_PREV[ir];
                const bool warm = p != POPTIMUM_INITGUESS || ratio != ECEFFOVERECTOT_INITGUESS;

                // If a rejected step left a poor guess, retry from the defaults.
                if ((warm && FindBalanceMinimum(gsl_parameters, p, ratio*Ec_tot[ir])) ||
                    FindBalanceMinimum(gsl_parameters, POPTIMUM_INITGUESS, ECEFFOVERECTOT_INITGUESS*Ec_tot[ir])) {
                    effectiveCriticalField[ir] = gsl_parameters.Eterm;
                    ECRIT_ECEFFOVERECTOT_PREV[ir] = gsl_parameters.Eterm/Ec_tot[ir];
                    ECRIT_POPTIMUM_PREV[ir] = gsl_parameters.p_optimum;
                    continue;
                }

                // Fall back to the original nested search with the initial guesses intact.
                // it was found empirically that with a 4% margin, typical simulations
                // will seldom end up outside of the interval
                gsl_parameters.p_ex_lo = 0.98 * ECRIT_POPTIMUM_PREV[ir];
                gsl_parameters.p_ex_up = 1.02 * ECRIT_POPTIMUM_PREV[ir];

                UExtremumFunc.f = &(FindUExtremumAtE);
                UExtremumFunc.df = &(FindUExtremumAtE_df);
                UExtremumFunc.fdf = &(FindUExtremumAtE_fdf);
                UExtremumFunc.params = &gsl_parameters; 

                real_t E_root = ECRIT_ECEFFOVERECTOT_PREV[ir] * Ec_tot[ir];
                try {
                    RunawayFluid::FindRoot_fdf(E_root, UExtremumFunc,fdfsolve, 2e-3, 0);
                } catch (FVM::GSLException&) {
                    // The previous solution, used as initial guess, can be far
                    // from the current one, e.g. if it was obtained for an
                    // unphysical Newton iterate in a time step which was then
                    // retried. Start again from the default initial guess.
                    gsl_parameters.p_ex_lo = 0.98 * POPTIMUM_INITGUESS;
                    gsl_parameters.p_ex_up = 1.02 * POPTIMUM_INITGUESS;
                    E_root = ECEFFOVERECTOT_INITGUESS * Ec_tot[ir];
                    RunawayFluid::FindRoot_fdf(E_root, UExtremumFunc,fdfsolve, 2e-3, 0);
                }
                effectiveCriticalField[ir] = E_root;

                ECRIT_ECEFFOVERECTOT_PREV[ir] = effectiveCriticalField[ir]/Ec_tot[ir];
                ECRIT_POPTIMUM_PREV[ir] = gsl_parameters.p_optimum;
            }
        }
        break;
        default :
            break;
    }
}

/**
 * Calculates the effective critical field using Eqs (23)-(24) in Hesslow et al, PPCF 60, 074010 (2018),
 * which is also the formula published on GitHub.
 */
real_t EffectiveCriticalField::CalculateEceffPPCFPaper(len_t ir){
    real_t  lnLambdaC = lnLambda->GetLnLambdaC(ir);
    real_t  ne_free = ions->GetFreeElectronDensityFromQuasiNeutrality(ir); 
    real_t  ne_tot = ions->GetFreePlusBoundElectronDensity(ir);
    real_t  Zeff = ions->GetZeff(ir); 
    real_t  Zfulleff = 0; 
    real_t  Ne2_nj = 0;
    real_t  Ne_nj = 0; 

    // Depending on settings, Ectot can be with the thermal value so we re-calculate here just in case.
    // I think it should always be lnLc here. 
    real_t Ec_free_lnLambdaC = ne_free * lnLambdaC * 
        4*M_PI *Constants::r0*Constants::r0 *Constants::me * Constants::c*Constants::c / Constants::ec; 

    len_t ionOffset = 0;
    len_t Z;
    real_t nj_Over_ne_free;
    for (len_t iz = 0; iz < ions->GetNZ(); iz++){ 
        Z = ions->GetZ(iz);
        for (len_t Z0 = 0; Z0 <= Z; Z0++, ionOffset++){ 
            nj_Over_ne_free = ions->GetIonDensity(ir, iz, Z0) / ne_free;
            Zfulleff += Z*Z*nj_Over_ne_free;
            Ne2_nj += (Z-Z0)*(Z-Z0)*nj_Over_ne_free;
            Ne_nj += (Z-Z0)*nj_Over_ne_free;
        }
    }
    
    real_t nuD0 = (1 + Zeff) - 2.0/3.0 * Ne2_nj /lnLambdaC;
    real_t nuD1 = Zfulleff/lnLambdaC;
    real_t nuS0 = 1;
    real_t nuS1 = (1 + 3.0 * Ne_nj)/(2*lnLambdaC);
    ionOffset = 0;
    for (len_t iz = 0; iz < ions->GetNZ(); iz++){ 
        Z = ions->GetZ(iz);
        for (len_t Z0 = 0; Z0 < Z; Z0++, ionOffset++){ // exclude Z0=Z since they are not partially ionized
            real_t ajBar = nuD->GetIonEffectiveSizeAj(iz, Z0);
            real_t IjBar = nuS->GetMeanExcitationEnergy(iz, Z0);
            nj_Over_ne_free = ions->GetIonDensity(ir, iz, Z0) /  ne_free;
            nuD0 += (Z*Z - Z0*Z0) * log(ajBar) * nj_Over_ne_free / lnLambdaC;
            nuS0 += (Z-Z0) * (-log(IjBar)-1) * nj_Over_ne_free / lnLambdaC;
        }
    }
    // synchrotron radiation term
    real_t B2 = rGrid->GetFSA_B2(ir) * rGrid->GetBmin(ir) * rGrid->GetBmin(ir); 
    real_t tauRadInv =  B2/(ne_free/1e20)/(15.44*lnLambdaC);
    
    // bremsstrahlung term
    real_t bremsprefactor = Constants::alpha * Zfulleff/lnLambdaC;
    // partially ionized expression based on an approximate bremsstrahlung formula used in the paper, but we later found out that 
    // the introduced error in the approximation was larger than the screening effects.
    // Keep this here for now for comparison (agrees to at least the first five decimals with Matlab scripts)
    // real_t phib1 = bremsprefactor*0.35;
    // real_t phib2 = bremsprefactor*0.20;

    // non-screened limit. The stopping-power comes from Kock&Motz: \sum_i p*c*ni * [4BN(b)] 
    real_t phib1 = bremsprefactor*(M_LN2-1/3)/M_PI;
    real_t phib2 = bremsprefactor/M_PI;

    real_t Eceff = ne_tot/ne_free; // Eceff0
    real_t delta = 0;
    real_t pc0 = nuD0/(2*nuS1);

    auto calcEceff = [&] () { Eceff =  nuS0 + nuS1 *( (1+nuD1/nuD0)*log(pc0) + sqrt(2*delta+1)); };
    auto calcDelta = [&] () { delta = (nuD0/(nuS1*nuS1)) * (nuD0*tauRadInv/Eceff+phib1+phib2*log(pc0)); };

    calcDelta(); // delta0
    calcEceff(); // Eceff1
    calcDelta(); // delta1
    calcEceff(); // Eceff
    return Ec_free_lnLambdaC * Eceff;
}

/**
 * Returns the minimum of the acceleration function -U (with respect to p) at a given Eterm 
 */
real_t EffectiveCriticalField::FindUExtremumAtE(real_t Eterm, void *par){
    struct UContributionParams *params = (struct UContributionParams *) par;
    params->Eterm = Eterm;
    gsl_min_fminimizer *gsl_fmin = params->fmin;
    real_t 
        p_ex_guess, p_ex_lo, p_ex_up,
        F_ex_guess, F_ex_lo, F_ex_up; // function values

    gsl_function F;
    F.function = &(UAtPFunc);
    F.params = params;
    real_t p_upper_threshold = MAX_MOMENTUM; // larger momenta are not physically relevant in our scenarios
    FindPExInterval(
        p_ex_guess, p_ex_lo, p_ex_up,
        F_ex_guess, F_ex_lo, F_ex_up,
        p_upper_threshold,params
    );

    // If the extremum is at a larger momentum than p_upper_threshold (or doesn't exist at all), 
    // we will define Eceff as the value where U(p_upper_threshold) = 0. 
    if(p_ex_up > p_upper_threshold){
        // Start the next search from the threshold too, rather than from the
        // momentum of an earlier minimization (for another field, or in
        // another radial cell)
        params->p_optimum = p_upper_threshold;
        return UAtPFunc(p_upper_threshold,params);
    }

    gsl_min_fminimizer_set_with_values(
        gsl_fmin, &F, 
        p_ex_guess, F_ex_guess, 
        p_ex_lo, F_ex_lo, 
        p_ex_up, F_ex_up
    );

    int status;
    real_t rel_error = 1e-3, abs_error=0;
    len_t max_iter = 30;
    for (len_t iteration = 0; iteration < max_iter; iteration++ ){
        status     = gsl_min_fminimizer_iterate(gsl_fmin);
        p_ex_guess = gsl_min_fminimizer_x_minimum(gsl_fmin);
        p_ex_lo    = gsl_min_fminimizer_x_lower(gsl_fmin);
        p_ex_up    = gsl_min_fminimizer_x_upper(gsl_fmin);
        status     = gsl_root_test_interval(p_ex_lo, p_ex_up, abs_error, rel_error);

        if (status == GSL_SUCCESS)
            break;
    }
    params->p_optimum = p_ex_guess;
    real_t minimumFValue = gsl_min_fminimizer_f_minimum(gsl_fmin);
    return minimumFValue;
}
/**
 * Returns a finite-difference differentiation of the 'FindUExtremumAtE' function
 */
real_t EffectiveCriticalField::FindUExtremumAtE_df(real_t Eterm, void *par){
    real_t h = 0.01*Eterm;
    return (FindUExtremumAtE(Eterm+0.5*h,par) - FindUExtremumAtE(Eterm-0.5*h,par))/h;
}
/**
 * Stores a finite-difference differentiation of the 'FindUExtremumAtE' function
 * as 'df' and the function value 'FindUExtremumAtE' as 'f'
 */
void EffectiveCriticalField::FindUExtremumAtE_fdf(real_t Eterm, void *par, real_t *f, real_t *df){
    real_t h = 0.01*Eterm;
    *f = FindUExtremumAtE(Eterm,par);
    *df = (*f-FindUExtremumAtE(Eterm-h,par)) / h;
}

/**
 * Finds an interval p \in [p_ex_lower, p_ex_upper] in which a minimum of -U(p) exists.  
 */
void EffectiveCriticalField::FindPExInterval(
    real_t &p_ex_guess, real_t &p_ex_lower, real_t &p_ex_upper, 
    real_t &F_ex_guess, real_t &F_ex_lower, real_t &F_ex_upper, 
    real_t p_upper_threshold, UContributionParams *params
){
    p_ex_lower = params->p_ex_lo;
    p_ex_upper = params->p_ex_up;
    p_ex_guess = sqrt(p_ex_lower * p_ex_upper);
    F_ex_lower = UAtPFunc(p_ex_lower,params);
    F_ex_upper = UAtPFunc(p_ex_upper,params);
    F_ex_guess = UAtPFunc(p_ex_guess,params);
    
    if( (F_ex_guess < F_ex_upper) && (F_ex_guess < F_ex_lower) ) // at least one minimum exists on the interval
        return;
    else if ( F_ex_guess > F_ex_lower) // Minimum located at p<p_ex_guess
        while(F_ex_guess > F_ex_lower){
            p_ex_upper = p_ex_guess;
            F_ex_upper = F_ex_guess;
            p_ex_guess = p_ex_lower;
            F_ex_guess = F_ex_lower;
            p_ex_lower /= 1.2;
            F_ex_lower = UAtPFunc(p_ex_lower,params);
        }
    else // Minimum at p>p_ex_guess
        while( (F_ex_guess > F_ex_upper) && (p_ex_upper < p_upper_threshold)){
            p_ex_lower = p_ex_guess;
            F_ex_lower = F_ex_guess;
            p_ex_guess = p_ex_upper;
            F_ex_guess = F_ex_upper;
            p_ex_upper *= 1.2;
            F_ex_upper = UAtPFunc(p_ex_upper,params);
        }
}

/**
 * U(r,p) is the pitch-angle averaged momentum-advection coefficient,
 * U = < {A^p}f > / <f>,
 * where <...> = int ... d(xi0).
 * The calculation is documented under doc/notes/theory.pdf in 
 * Section 2 (under the heading 'Bounce-averaged effective field') 
 */

/**
 * Evaluates -U(p) at given Eterm.
 */
real_t EffectiveCriticalField::UAtPFunc(real_t p, void *par){
    const auto &q = *static_cast<UContributionParams*>(par);
    const real_t E = std::abs(q.Eterm);
    const MomentumBalance b(q, p, E);
    return -(b.Electric(E, b.A) - b.drag + b.Synchrotron(b.A));
}
