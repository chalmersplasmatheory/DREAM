#ifndef _DREAM_EQUATIONS_DREICER_NEURAL_NETWORK_EXTENDED_HPP
#define _DREAM_EQUATIONS_DREICER_NEURAL_NETWORK_EXTENDED_HPP

namespace DREAM { class DreicerNeuralNetworkExtended; }

#include "DREAM/Equations/RunawayFluid.hpp"
#include "FVM/config.h"

namespace DREAM {
    class DreicerNeuralNetworkExtended {
    public:
        // Network architecture
        static constexpr len_t N_INPUT  = 8;
        static constexpr len_t N_LAYER1 = 669;
        static constexpr len_t N_LAYER2 = 697;
        static constexpr len_t N_LAYER3 = 1989;
        static constexpr len_t N_LAYER4 = 1044;
        static constexpr len_t N_LAYER5 = 63;
        static constexpr len_t N_OUTPUT = 1;
        // Size of the largest layer (for work arrays)
        static constexpr len_t N_LAYER_MAX = N_LAYER3;

        // Range of validity (range covered by the training data)
        static constexpr real_t T_MIN   = 1;        // Minimum temperature (eV)
        static constexpr real_t T_MAX   = 10e3;     // Maximum temperature (eV)
        static constexpr real_t EED_MIN = 0.01;     // Minimum E/E_D
        static constexpr real_t EED_MAX = 0.03;     // Maximum E/E_D

        // Below this value of E/E_D, the runaway rate is extrapolated
        // (if enabled; see 'NNFix()')
        static constexpr real_t EED_EXTRAPOLATION = 0.015;

    private:
        RunawayFluid *REFluid;

        // DATA
        static const real_t input_std[N_INPUT], input_mean[N_INPUT];

        // Weights and biases. These are stored as single-precision
        // floats (as in the trained network) and are defined in a
        // source file which is generated from the binary weight files
        // in 'tools/dreicer_nn_extended/' when DREAM is built (see the
        // script 'tools/get_dreicer_nn_extended.py').
        static const float b1[N_LAYER1], b2[N_LAYER2], b3[N_LAYER3],
                           b4[N_LAYER4], b5[N_LAYER5], b6[N_OUTPUT];
        static const float W1[N_INPUT*N_LAYER1], W2[N_LAYER1*N_LAYER2],
                           W3[N_LAYER2*N_LAYER3], W4[N_LAYER3*N_LAYER4],
                           W5[N_LAYER4*N_LAYER5], W6[N_LAYER5*N_OUTPUT];

        void nn_layer(
            const len_t, const len_t,
            const float*, const real_t*,
            const float*, real_t*, bool applyTransferFunction=true
        );

        void GetInputParameters(
            const len_t, const real_t, const real_t,
            real_t&, real_t&, real_t&, real_t&, real_t&,
            real_t&, real_t&, real_t&, real_t&
        );
        bool ExtrapolationCoefficients(
            const real_t, const real_t, const real_t,
            const real_t, const real_t, const real_t,
            const real_t, real_t&, real_t&
        );

    public:
        DreicerNeuralNetworkExtended(RunawayFluid*);

        real_t RunawayRate(const len_t, const real_t, const real_t, const real_t);
        real_t RunawayRate_derived_params(
            const real_t, const real_t, const real_t,
            const real_t, const real_t, const real_t,
            const real_t, const real_t
        );
        real_t NNFix(
            const real_t EDD, const real_t log2Theta,
            const real_t Zeff, const real_t Zeff0, const real_t Z0Z,
            const real_t Z0_Z, const real_t log2Nfree, const real_t nfree_ntot,
            const real_t nfree, const real_t tauEE, bool dreicerfix);

        bool IsApplicable(const real_t);
        bool IsApplicableEED(const real_t);
        bool IsApplicable(const len_t, const real_t, const real_t, const real_t);
    };
}

#endif/*_DREAM_EQUATIONS_DREICER_NEURAL_NETWORK_EXTENDED_HPP*/
