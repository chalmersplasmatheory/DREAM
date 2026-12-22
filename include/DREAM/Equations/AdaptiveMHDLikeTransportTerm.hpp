#ifndef _DREAM_EQUATIONS_ADAPTIVE_MHD_LIKE_TRANSPORT_TERM_HPP
#define _DREAM_EQUATIONS_ADAPTIVE_MHD_LIKE_TRANSPORT_TERM_HPP

#include "FVM/Equation/EquationTerm.hpp"
#include "DREAM/StepHistory.hpp"
#include "DREAM/StepStateHolder.hpp"


namespace DREAM {
	class AdaptiveMHDLikeTransportTerm : public StepStateHolder {
	protected:
		FVM::Grid *grid;
		FVM::UnknownQuantityHandler *uqh;

		// Maximum current density gradient
		real_t grad_j_tot_max;
		bool gradient_normalized = false;
		real_t suppression_level = 0.9;

		bool transport_enabled = false;
		real_t transport_enabled_t = 0;
		bool localized = false;

		len_t id_j_tot;

		real_t javg = 0;
		real_t *mask = nullptr;

		// On/off state (first value) and mask used in the most recent time
		// steps, so that a step starts from the state of the step which
		// ended at the solution it starts from
		static const len_t N_STATE_HISTORY = 6;
		StepHistory *stateHist = nullptr;
		bool warnedMissingState = false;

		bool RestoreState(const real_t);
		void StoreState(const real_t, const real_t);

		bool IsCurrentGradientExceeded(const len_t);
		bool IsCurrentGradientSuppressed(const len_t);
	public:
		AdaptiveMHDLikeTransportTerm(
			FVM::Grid*, FVM::UnknownQuantityHandler*,
			const real_t, bool, const real_t, bool
		);
		virtual ~AdaptiveMHDLikeTransportTerm();

		bool CheckTransportEnabled(const real_t);

		virtual void UseStepState(const real_t, const real_t) override;
		virtual bool AllowExtrapolation(const CheckedStep&) override;

		bool IsCurrentGradientExceeded();
		bool IsCurrentGradientSuppressed();
		real_t GetCurrentGradient(const len_t);
		const real_t *GetMask() { return this->mask; }
	};
}

#endif/*_DREAM_EQUATIONS_ADAPTIVE_MHD_LIKE_TRANSPORT_TERM_HPP*/
