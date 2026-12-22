/**
 * The 'AdaptiveMHDLikeTransportTerm' is an abstract class which can be used
 * for the implementation of transport processes which are induced by MHD.
 */

#include <cmath>
#include "DREAM/Equations/AdaptiveMHDLikeTransportTerm.hpp"
#include "DREAM/IO.hpp"
#include "DREAM/Settings/OptionConstants.hpp"


using namespace DREAM;


/**
 * Constructor.
 */
AdaptiveMHDLikeTransportTerm::AdaptiveMHDLikeTransportTerm(
	FVM::Grid *grid, FVM::UnknownQuantityHandler *uqh,
	const real_t grad_j_tot_max, bool gradient_normalized,
	const real_t suppression_level,	bool localized
) : grid(grid), uqh(uqh),
	grad_j_tot_max(grad_j_tot_max),
	gradient_normalized(gradient_normalized),
	suppression_level(suppression_level),
	localized(localized),
	id_j_tot(uqh->GetUnknownID(OptionConstants::UQTY_J_TOT)) {
	
	const len_t nr = grid->GetNr();
	this->mask = new real_t[nr];
	for (len_t ir = 0; ir < nr; ir++)
		this->mask[ir] = 0;

	this->stateHist = new StepHistory(N_STATE_HISTORY, 1+nr);
}


/*
 * Destructor.
 */
AdaptiveMHDLikeTransportTerm::~AdaptiveMHDLikeTransportTerm() {
	delete [] this->mask;
	delete this->stateHist;
}


/**
 * Check if the transport should be enabled. This routine returns
 * true from when the current density gradient exceeds the threshold
 * value, until the gradient has been sufficiently reduced.
 */
bool AdaptiveMHDLikeTransportTerm::CheckTransportEnabled(const real_t t) {
	// Start from the state of the solution the time step starts from.
	// Without a stored state (first step of a simulation), the current
	// state is that state.
	const real_t tStart = this->uqh->GetUnknownDataPreviousTime(this->id_j_tot);
	if (!RestoreState(tStart)) {
		// Only expected before the first time step
		if (stateHist->Count() > 0 && !warnedMissingState) {
			DREAM::IO::PrintWarning(
				"Adaptive MHD-like transport: no on/off state kept for the "
				"solution at t = %.6e s. Continuing with the current state.", tStart
			);
			warnedMissingState = true;
		}
		StoreState(tStart, tStart);
	}

	if (this->gradient_normalized) {
		const real_t *j_tot = this->uqh->GetUnknownDataPrevious(this->id_j_tot);
		const real_t *dr = grid->GetRadialGrid()->GetDr();
		const real_t a = grid->GetRadialGrid()->GetMinorRadius();
		this->javg = 0;
		for (len_t ir = 0; ir < grid->GetNr(); ir++)
			this->javg += j_tot[ir] * dr[ir];

		this->javg /= a;
	}

	if (this->transport_enabled) {
		// Disable transport?
		// (we disable transport when the current gradient has been
		// reduced to 10% of the threshold value)
		if (this->IsCurrentGradientSuppressed())
			this->transport_enabled = IsCurrentGradientExceeded();
	} else {
		// Enable transport
		this->transport_enabled = IsCurrentGradientExceeded();
		this->transport_enabled_t = t;
	}

	// Keep the state used in this time step (not when the terms are
	// evaluated without a time step)
	if (t > tStart)
		StoreState(tStart, t);

	return this->transport_enabled;
}


/**
 * Restore the on/off state and mask of the time step which ended at time
 * 't' (the step whose solution the adaptive time stepper kept, if several
 * steps ended at 't'). Returns false if no state is kept for that time.
 */
bool AdaptiveMHDLikeTransportTerm::RestoreState(const real_t t) {
	const real_t *s = stateHist->FindEnd(t);
	if (s == nullptr)
		return false;

	const len_t nr = this->grid->GetNr();
	this->transport_enabled = (s[0] != 0);
	for (len_t ir = 0; ir < nr; ir++)
		this->mask[ir] = s[1+ir];

	return true;
}


/**
 * Keep the current on/off state and mask as the state of the time step
 * from 'tStart' to 'tEnd'.
 */
void AdaptiveMHDLikeTransportTerm::StoreState(const real_t tStart, const real_t tEnd) {
	const len_t nr = this->grid->GetNr();
	real_t *s = stateHist->Store(tStart, tEnd);
	s[0] = this->transport_enabled ? 1 : 0;
	for (len_t ir = 0; ir < nr; ir++)
		s[1+ir] = this->mask[ir];
}


/**
 * Called by the adaptive time stepper: the solution kept at time 'tEnd'
 * is that of the step from 'tStart', whose state is used by the steps
 * from 'tEnd'.
 */
void AdaptiveMHDLikeTransportTerm::UseStepState(const real_t tStart, const real_t tEnd) {
	stateHist->MarkKept(tStart, tEnd);
}


/**
 * Returns 'false' if the on/off state or mask of the second half step and
 * of the single step of a checked step differ: the transport then switched
 * at a time which differs between the two, and their solutions are not
 * extrapolated.
 */
bool AdaptiveMHDLikeTransportTerm::AllowExtrapolation(const CheckedStep &step) {
	const real_t *s1 = stateHist->Find(step.tHalf, step.tEnd);
	const real_t *s2 = stateHist->Find(step.tStart, step.tEnd);
	if (s1 == nullptr || s2 == nullptr)
		return true;

	const len_t nr = this->grid->GetNr();
	for (len_t i = 0; i < 1+nr; i++)
		if (s1[i] != s2[i])
			return false;

	return true;
}


/**
 * Checks whether the current density gradient is
 * exceeded anywhere on the grid.
 */
/**
 * Checks whether the current density gradient is
 * exceeded anywhere on the grid.
 */
bool AdaptiveMHDLikeTransportTerm::IsCurrentGradientExceeded() {
    const len_t nr = this->grid->GetNr();
    bool exceeded = false;

    if (this->localized) {
        // Localized behavior: mask is updated for points exceeding the threshold and their neighbors
        for (len_t ir = 0; ir < nr; ir++) {
            bool e = this->IsCurrentGradientExceeded(ir);
            if (e) {
                exceeded = true;
                this->mask[ir] = 1;
                if (ir > 0) this->mask[ir - 1] = 1;
                if (ir < nr - 1) this->mask[ir + 1] = 1;
            } else {
                this->mask[ir] = 0;
            }
        }
    } else {
        // Global behavior: mask is set to 1 everywhere if any point exceeds the threshold
        for (len_t ir = 0; ir < nr; ir++) {
            if (this->IsCurrentGradientExceeded(ir)) {
                exceeded = true;
                break; // Exit early once an exceedance is found
            }
        }

        // Update the mask globally
        for (len_t ir = 0; ir < nr; ir++) {
            this->mask[ir] = exceeded ? 1 : 0;
        }
    }

    return exceeded;
}



/**
 * Checks whether the current density gradient is
 * exceeded in the specified radial grid point.
 *
 * ir: Radial grid point to check current density gradient in.
 */
bool AdaptiveMHDLikeTransportTerm::IsCurrentGradientExceeded(const len_t ir) {
	real_t gradj = this->GetCurrentGradient(ir);
	return (std::abs(gradj) >= this->grad_j_tot_max);
}


/**
 * Checks whether the current density gradient has been
 * fully suppressed.
 */
bool AdaptiveMHDLikeTransportTerm::IsCurrentGradientSuppressed() {
	const len_t nr = this->grid->GetNr();
	bool suppressed = true;

	for (len_t ir = 0; ir < nr; ir++)
		suppressed = suppressed && this->IsCurrentGradientSuppressed(ir);
	
	return suppressed;
}


/**
 * Check if the current density gradient has been suppressed.
 */
bool AdaptiveMHDLikeTransportTerm::IsCurrentGradientSuppressed(const len_t ir) {
	real_t gradj = this->GetCurrentGradient(ir);
	return (std::abs(gradj) <= this->grad_j_tot_max*this->suppression_level);
}


real_t AdaptiveMHDLikeTransportTerm::GetCurrentGradient(const len_t ir) {
	const real_t *j_tot = this->uqh->GetUnknownDataPrevious(this->id_j_tot);
	const real_t *dr_f = this->grid->GetRadialGrid()->GetDr_f();

	// Calculate backward derivatives, except at ir = 0
	real_t gradj;
	if (ir == 0)
		gradj = (j_tot[1]-j_tot[0]) / dr_f[0];
	else
		gradj = (j_tot[ir]-j_tot[ir-1]) / dr_f[ir-1];
	
	if (this->gradient_normalized) {
		const real_t a = this->grid->GetRadialGrid()->GetMinorRadius();
		gradj *= a / this->javg;
	}
	
	return gradj;
}


