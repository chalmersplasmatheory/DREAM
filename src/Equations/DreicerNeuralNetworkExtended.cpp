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
 *   - The network output is y = -log2(rate), so that rate = 2^(-y). Here,
 *     'rate' is the Dreicer runaway rate normalized to nfree/tauEE, where
 *     tauEE is the thermal electron-electron collision time (i.e. the
 *     runaway rate dnRE/dt obtained from a kinetic DREAM simulation,
 *     multiplied by tauEE/nfree). Unlike for the original network, there
 *     is therefore no factor 4/(3*sqrt(pi)) in the denormalization.
 */

#include <cmath>
#include <limits>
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
 * Returns 'true' if the given electric field (normalized to the
 * Dreicer field) is within the range of E/E_D covered by the training
 * data, [EED_MIN, EED_MAX] = [0.01, 0.03]. The network can give
 * ridiculous results outside of this range.
 *
 * (The comparisons are written so that 'false' is returned if EED is NaN)
 *
 * EED: Electric field, normalized to the Dreicer field (absolute value).
 */
bool DreicerNeuralNetworkExtended::IsApplicableEED(const real_t EED) {
    return (EED >= EED_MIN && EED <= EED_MAX);
}

/**
 * Returns 'true' if the neural network can be used to evaluate the
 * runaway rate for the given plasma parameters. This is the case if
 *
 *   - the temperature is within the range of validity (see 'IsApplicable(T)'),
 *   - E/E_D is within the range of validity (see 'IsApplicableEED()'), or
 *     E/E_D < EED_EXTRAPOLATION, extrapolation for small E/E_D is enabled
 *     and the extrapolation is well-behaved (see 'ExtrapolationCoefficients()').
 *
 * Otherwise, the Connor-Hastie formula should be used instead.
 *
 * ir:   Radial index for which to evaluate the runaway rate.
 * E:    Electric field strength.
 * ntot: Total electron density.
 * T:    Electron temperature.
 */
bool DreicerNeuralNetworkExtended::IsApplicable(
    const len_t ir, const real_t E, const real_t ntot, const real_t T
) {
    if (!IsApplicable(T))
        return false;

    const real_t EED = fabs(E) / REFluid->GetDreicerElectricField(ir);

    // Too strong electric field (or NaN)
    if (!(EED <= EED_MAX))
        return false;

    // Weak electric field, for which the runaway rate is extrapolated
    if (REFluid->GetExtrapolateDreicer() && EED < EED_EXTRAPOLATION) {
        real_t log2Theta, Zeff, Zeff0, Z0Z, Z0_Z, log2Nfree, nfree_ntot, nfree, tauEE, a, b;
        GetInputParameters(
            ir, ntot, T, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, nfree_ntot, nfree, tauEE
        );

        return ExtrapolationCoefficients(
            log2Theta, Zeff, Zeff0, Z0Z, Z0_Z, log2Nfree, nfree_ntot, a, b
        );
    }

    return IsApplicableEED(EED);
}

/**
 * Evaluate the input parameters of the neural network (except E/E_D)
 * at the given radius.
 *
 * ir:   Radial index for which to evaluate the parameters.
 * ntot: Total electron density.
 * T:    Electron temperature.
 *
 * (other parameters are outputs; see 'RunawayRate_derived_params()',
 * as well as 'nfree' (free electron density) and 'tauEE' (thermal
 * electron-electron collision time))
 */
void DreicerNeuralNetworkExtended::GetInputParameters(
    const len_t ir, const real_t ntot, const real_t T,
    real_t &log2Theta, real_t &Zeff, real_t &Zeff0, real_t &Z0Z, real_t &Z0_Z,
    real_t &log2Nfree, real_t &nfree_ntot, real_t &nfree, real_t &tauEE
) {
    IonHandler *ions = REFluid->GetIonHandler();

    nfree      = ions->GetFreeElectronDensityFromQuasiNeutrality(ir);
    tauEE      = REFluid->GetElectronCollisionTimeThermal(ir);

    Zeff       = ions->GetZeff(ir);
    Zeff0      = ions->evaluateZeff0(ir);
    Z0Z        = ions->evaluateZ0Z(ir);
    Z0_Z       = ions->evaluateZ0_Z(ir);
    log2Nfree  = log2(nfree);
    nfree_ntot = nfree / ntot;
    log2Theta  = log2(T/Constants::mc2inEV);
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
    real_t log2Theta, Zeff, Zeff0, Z0Z, Z0_Z, log2Nfree, free_tot, nfree, tauEE;
    GetInputParameters(
        ir, ntot, T, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
        log2Nfree, free_tot, nfree, tauEE
    );

    real_t ED        = REFluid->GetDreicerElectricField(ir);
    bool dreicerfix  = REFluid->GetExtrapolateDreicer();

    return NNFix(fabs(E)/ED, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
            log2Nfree, free_tot, nfree, tauEE, dreicerfix);
}

/**
 * Calculate the coefficients 'a' and 'b' of the extrapolation
 *
 *   gamma(E/E_D) = (nfree/tauEE) * exp(a * (E/E_D)^b),
 *
 * used for small E/E_D (see 'NNFix()'). The coefficients are chosen so
 * that the extrapolation and its derivative match the neural network at
 * E/E_D = EED_EXTRAPOLATION.
 *
 * The extrapolation is only well-behaved (i.e. gamma -> 0 as E/E_D -> 0)
 * if the runaway rate at the boundary is smaller than nfree/tauEE and
 * increases with E/E_D (so that a < 0 and b < 0). This is not always the
 * case for this network (e.g. at temperatures of several keV), and the
 * function then returns 'false', in which case the extrapolation must
 * not be used.
 *
 * Parameters are explained in the 'RunawayRate_derived_params()' function.
 * a, b: (output) Extrapolation coefficients.
 *
 * RETURNS 'true' if the extrapolation is well-behaved.
 */
bool DreicerNeuralNetworkExtended::ExtrapolationCoefficients(
    const real_t log2Theta, const real_t Zeff, const real_t Zeff0,
    const real_t Z0Z, const real_t Z0_Z, const real_t log2Nfree,
    const real_t nfree_ntot, real_t &a, real_t &b
) {
    const real_t boundary = EED_EXTRAPOLATION;
    real_t epsilon = std::numeric_limits<double>::epsilon();
    real_t dE = sqrt(epsilon)*boundary;

    real_t gamma = RunawayRate_derived_params(
        boundary, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
        log2Nfree, nfree_ntot);
    real_t gamma_high = RunawayRate_derived_params(
        boundary+dE, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
        log2Nfree, nfree_ntot);
    real_t gamma_low = RunawayRate_derived_params(
        boundary-dE, log2Theta, Zeff, Zeff0, Z0Z, Z0_Z,
        log2Nfree, nfree_ntot);

    real_t A = log(gamma);
    real_t B = (gamma_high - gamma_low)/(2*dE);

    b = B/A * boundary/gamma;
    a = A/(pow(boundary, b));

    // (written so that 'false' is returned if A or B is NaN)
    return (A < 0 && B > 0);
}

/**
*Extrapolating the result from the NN such that it can be used for small E/ED(The
*NN has not been trained for those values). Parameters are explained in the
*RunawayRate_derived_params function.
*use_fix :  If enabled the return value will be an extrapolation of the form
*exp(a * x^b)
*
* NOTE: If the extrapolation is not well-behaved (see 'ExtrapolationCoefficients()'),
* the neural network is evaluated directly instead. Callers should check
* 'IsApplicable()' first, and use the Connor-Hastie formula in that case.
*/
real_t DreicerNeuralNetworkExtended::NNFix(
    const real_t EDD, const real_t log2Theta, const real_t Zeff,
    const real_t Zeff0, const real_t Z0Z, const real_t Z0_Z, const real_t log2Nfree,
    const real_t nfree_ntot, const real_t nfree, const real_t tauEE, bool dreicerfix
) {
    real_t a, b;
    if (dreicerfix && EDD < EED_EXTRAPOLATION && ExtrapolationCoefficients(
            log2Theta, Zeff, Zeff0, Z0Z, Z0_Z, log2Nfree, nfree_ntot, a, b)) {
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
        return (nfree/tauEE) * rr;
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

