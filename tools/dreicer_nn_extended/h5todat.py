#!/usr/bin/env python3
#
# Convert the weights of the extended Dreicer neural network from a Keras weights
# file (HDF5) to the binary files 'W1.dat', 'B1.dat', ..., 'W6.dat', 'B6.dat'
# used when building DREAM (see 'tools/get_dreicer_nn_extended.py').
#
# Usage:
#
#   ./h5todat.py dreicer.weights.h5 [output directory]
#
# The output directory defaults to the directory containing this script.
#

import h5py
import numpy as np
import pathlib
import sys


# Names of the dense layers in the Keras weights file, in order
LAYERNAMES = ['dense', 'dense_1', 'dense_2', 'dense_3', 'dense_4', 'dense_5']
# Number of neurons in each layer of the network (input layer first)
LAYERS = [8, 669, 697, 1989, 1044, 63, 1]


def main(argv):
    if len(argv) not in [1, 2]:
        print("Usage: h5todat.py WEIGHTSFILE [OUTPUTDIR]")
        return 1

    h5file = argv[0]
    outdir = pathlib.Path(argv[1]) if len(argv) == 2 else pathlib.Path(__file__).parent
    outdir.mkdir(parents=True, exist_ok=True)

    with h5py.File(h5file, 'r') as f:
        for n, name in enumerate(LAYERNAMES, start=1):
            W = f[f'layers/{name}/vars/0'][()]
            b = f[f'layers/{name}/vars/1'][()]

            if W.shape != (LAYERS[n-1], LAYERS[n]):
                raise Exception(f"Layer '{name}': Unexpected shape of weight matrix: {W.shape}.")
            if b.shape != (LAYERS[n],):
                raise Exception(f"Layer '{name}': Unexpected shape of bias vector: {b.shape}.")

            np.ascontiguousarray(W, dtype='<f4').tofile(outdir / f'W{n}.dat')
            np.ascontiguousarray(b, dtype='<f4').tofile(outdir / f'B{n}.dat')

            print(f"Layer {n} ({name}): {W.shape[0]} x {W.shape[1]} weights, {b.size} biases")

    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))


