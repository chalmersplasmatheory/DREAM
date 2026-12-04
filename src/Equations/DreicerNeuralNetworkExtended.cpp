/**
 * Implementation of a larger neural network for evaluating the Dreicer
 * runaway rate, which is also applicable to plasmas containing tungsten.
 *
 * The implementation follows that of the original (smaller) Dreicer neural
 * network in 'DreicerNeuralNetwork.cpp', with the following differences:
 *
 *   - The network has five hidden layers (669, 697, 1989, 1044 and 63
 *     neurons) with ReLU activation, followed by a linear output layer.
 *   - The weights are stored in Keras ordering, i.e. W[j*nout + i] connects
 *     input 'j' to output 'i' (the transpose of the old network's layout).
 *   - The weights are too many to be written out in this file. Instead, they
 *     are stored as binary files in 'tools/dreicer_nn_extended/' and converted to
 *     a C++ source file by 'tools/get_dreicer_nn_extended.py' when DREAM is built.
 *   - The inputs are normalized using a StandardScaler, i.e.
 *       x_normalized = (x - mean) / std.
 *   - The network output is y = -log2(rate), so that rate = 2^(-y).
 */

#include <cmath>
#include "DREAM/Equations/DreicerNeuralNetworkExtended.hpp"
#include "FVM/config.h"

using namespace DREAM;

/**
 * DATA FOR NEURAL NETWORK
 */
// Input normalization (StandardScaler 'mean_' and 'scale_')
const real_t DreicerNeuralNetworkExtended::input_mean[N_INPUT] = {2.10810774e+01, 2.82017521e+01, 7.38071567e-02, 2.10983857e+01, 7.69522879e+01, 5.43177210e-01, 2.03586074e-02, -1.33561196e+01};
const real_t DreicerNeuralNetworkExtended::input_std[N_INPUT]  = {1.80374041e+01, 2.22031619e+01, 1.78512595e-01, 1.79763317e+01, 6.82267261e+00, 2.81902166e-01, 5.45041698e-03, 3.32066381e+00};

// (weights and biases are defined in the generated file
// 'DreicerNeuralNetworkExtendedWeights.cpp')


/**
 * Constructor.
 */
DreicerNeuralNetworkExtended::DreicerNeuralNetworkExtended(RunawayFluid *rf)
    : REFluid(rf) {}


/**
 * Returns 'true' if the neural network can be applied to the
 * given temperature. The network is only trained on a certain
 * temperature range and can give ridiculous results if evaluated
 * outside of the range. While the runaway rate concept is not
 * sensible outside of this range, the Connor-Hastie formula
 * may give less nonsensical values outside the range of
 * validity of this neural network.
 *
 * The network is applicable for T in [T_MIN, T_MAX] = [1,10e3] eV.
 *
 * T: Electron temperature.
 */
bool DreicerNeuralNetworkExtended::IsApplicable(const real_t T) {
    return (T <= T_MAX && T >= T_MIN);
}

/**
 * Returns 'true' if the neural network can be applied to the given
 * electric field (normalized to the Dreicer field). The network was
 * trained on a narrow range of E/E_D, [EED_MIN, EED_MAX] = [0.01, 0.03],
 * and can give ridiculous results outside of this range.
 *
 * Electric fields below EED_MIN are accepted if the extrapolation for
 * small E/E_D is enabled (see 'NNFix()'), since the network is then only
 * evaluated at E/E_D values inside the range of validity.
 *
 * EED: Electric field, normalized to the Dreicer field (absolute value).
 */
bool DreicerNeuralNetworkExtended::IsApplicableEED(const real_t EED) {
    if (EED > EED_MAX)
        return false;
    else if (EED < EED_MIN)
        return REFluid->GetExtrapolateDreicer();
    else
        return true;
}

/**
 * Returns 'true' if the neural network can be applied for both
 * the given temperature and the given electric field.
 *
 * ir: Radial index for which to evaluate the runaway rate.
 * E:  Electric field strength.
 * T:  Electron temperature.
 */
bool DreicerNeuralNetworkExtended::IsApplicable(
    const len_t ir, const real_t E, const real_t T
) {
    return (
        IsApplicable(T) &&
        IsApplicableEED(fabs(E) / REFluid->GetDreicerElectricField(ir))
    );
}

/**
 * Evaluate the runaway rate.
 *
 * ir:   Radial index for which to evaluate the runaway rate.
 * E:    Electric field strength.
 * ntot: Total electron density.
 * T:    Electron temperature.
 */
real_t DreicerNeuralNetworkExtended::RunawayRate(
    const len_t ir, const real_t E, const real_t ntot, const real_t T
) {
    IonHandler *ions = REFluid->GetIonHandler();

    real_t nfree     = ions->GetFreeElectronDensityFromQuasiNeutrality(ir);
    real_t ED        = REFluid->GetDreicerElectricField(ir);
    real_t tauEE     = REFluid->GetElectronCollisionTimeThermal(ir);

    real_t Zeff      = ions->GetZeff(ir);
    real_t Zeff0     = ions->evaluateZeff0(ir);
    real_t Z0Z       = ions->evaluateZ0Z(ir);
    real_t Z0_Z      = ions->evaluateZ0_Z(ir);
    real_t log2Nfree = log2(nfree);
    real_t free_tot  = nfree / ntot;
    real_t log2Theta = log2(T/Constants::mc2inEV);
    bool dreicerfix  = REFluid->GetExtrapolateDreicer();

    return NNFix(fabs(E)/ED, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, free_tot, nfree, tauEE, dreicerfix);
}

/**
*Extrapolating the result from the NN such that it can be used for small E/ED(The
*NN has not been trained for those values). Parameters are explained in the
*RunawayRate_derived_params function.
*use_fix :  If enabled the return value will be an extrapolation of the form
*exp(a * x^b)
*/
real_t DreicerNeuralNetworkExtended::NNFix(
    const real_t EDD, const real_t log2Theta, const real_t Zeff,
    const real_t Zeff0, const real_t Z0Z, const real_t Z0_Z, const real_t log2Nfree,
    const real_t nfree_ntot, const real_t nfree, const real_t tauEE, bool dreicerfix
) {
    real_t boundary = 0.015;
    if(dreicerfix && EDD < boundary){
        real_t epsilon = std::numeric_limits<double>::epsilon();
        real_t dE = sqrt(epsilon)*boundary;

        real_t gamma = 4.0/(3.0*M_SQRTPI) * RunawayRate_derived_params(
            boundary, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, nfree_ntot);
        real_t gamma_high = 4.0/(3.0*M_SQRTPI) * RunawayRate_derived_params(
            boundary+dE, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, nfree_ntot);
        real_t gamma_low = 4.0/(3.0*M_SQRTPI) * RunawayRate_derived_params(
            boundary-dE, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, nfree_ntot);

        real_t A = log(gamma);
        real_t B = (gamma_high - gamma_low)/(2*dE);

        real_t b = B/A * boundary/gamma;
        real_t a = A/(pow(boundary, b));
        if (EDD==0)
            return 0;
        else{
            real_t rr = (nfree/tauEE)*exp(a * pow(EDD, b));
            return rr;
        }
    }
    else{
        real_t rr = RunawayRate_derived_params(
        EDD, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
        log2Nfree, nfree_ntot);
        return 4.0/(3.0*M_SQRTPI)*(nfree/tauEE) * rr;
    }
}

/**
 * Inner function for evaluating neural network, taking a number of
 * "derived" parameters as input.
 *
 * EED:        Electric field, normalized to the Dreicer field.
 * log2Theta:  Base-2 logarithm of electron temperature, divided by mc^2.
 * Zeff:       Effective plasma charge (sum_i( n_i*Z_i0^2 ) / nfree)
 * Zeff0:      sum_i( n_i*(Z_i^2 - Z_i0^2) ) / ntot
 * ZZ0:        sum_i( n_i*Z_i*Z_i0 ) / ntot
 * Z0_Z:       sum_i( n_i*Z_i0/Z_i ) / ntot
 * log2Nfree:  Base-2 logarithm of free electron density.
 * nfree_ntot: Free electron density divided by total electron density.
 */
real_t DreicerNeuralNetworkExtended::RunawayRate_derived_params(
    const real_t EED, const real_t log2Theta, const real_t Zeff,
    const real_t Zeff0, const real_t ZZ0, const real_t Z0_Z,
    const real_t log2Nfree, const real_t nfree_ntot
) {
    real_t input[N_INPUT] = {Zeff, Zeff0, Z0_Z, ZZ0, log2Nfree, nfree_ntot, EED, log2Theta};
    real_t x1[N_LAYER_MAX], x2[N_LAYER_MAX], y;

    // Normalize input
    for (len_t i = 0; i < N_INPUT; i++)
        input[i] = (input[i] - input_mean[i]) / input_std[i];

    nn_layer(N_INPUT,  N_LAYER1, W1, input, b1, x1);
    nn_layer(N_LAYER1, N_LAYER2, W2, x1, b2, x2);
    nn_layer(N_LAYER2, N_LAYER3, W3, x2, b3, x1);
    nn_layer(N_LAYER3, N_LAYER4, W4, x1, b4, x2);
    nn_layer(N_LAYER4, N_LAYER5, W5, x2, b5, x1);
    nn_layer(N_LAYER5, N_OUTPUT, W6, x1, b6, &y, false);

    // Denormalize output (the network was trained on y = -log2(rate))
    return exp2(-y);
}

/**
 * Evaluate one layer of the neural network. The network is
 * evaluated according to
 *
 *   out[i] = ReLU( sum_j W_ji*x_j + b_i ),
 *
 * where ReLU(v) = max(0, v). The weight matrix is stored
 * row-major with one row per input, i.e. W_ji = W[j*nout + i]
 * (this is the ordering used by Keras).
 *
 * nin:   Number of inputs to the layer (rows in weight matrix).
 * nout:  Number of outputs from the layer (columns in weight matrix,
 *        elements in bias vector).
 * W:     Weight matrix.
 * x:     Input vector.
 * b:     Bias vector.
 * out:   Output vector (must NOT be the same as 'x').
 * a..n:  If 'true', applies the transfer function 'ReLU()' to the
 *        transformed input. This should not be done in the final
 *        stage of the neural network.
 */
void DreicerNeuralNetworkExtended::nn_layer(
    const len_t nin, const len_t nout,
    const float *W, const real_t *x,
    const float *b, real_t *out,
    bool applyTransferFunction
) {
    for (len_t i = 0; i < nout; i++)
        out[i] = b[i];

    for (len_t j = 0; j < nin; j++) {
        const real_t xj = x[j];
        // Many inputs are exactly zero after the ReLU of the
        // previous layer, and can then be skipped
        if (xj == 0)
            continue;

        const float *Wj = W + j*nout;
        for (len_t i = 0; i < nout; i++)
            out[i] += Wj[i] * xj;
    }

    if (applyTransferFunction) {
        // (written so that NaN values are propagated and not hidden)
        for (len_t i = 0; i < nout; i++)
            if (out[i] < 0)
                out[i] = 0;
    }
}

