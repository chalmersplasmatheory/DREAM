# EQDSK TO LUKE CONVERSION
#
# This test writes an exact Solov'ev equilibrium with an up-down
# asymmetric term as a G-EQDSK file, converts it to a LUKE equilibrium
# with tools/eqget (EQDSK), and checks the result against the analytic
# input:
#
#   - the axis written to the file is the magnetic axis,
#   - every traced point lies on its flux level,
#   - the flux in psi_apRp equals the exact flux along the outboard ray,
#   - the same file in COCOS 11, and with the sign of the plasma current
#     reversed, gives the same geometry and flux,
#   - theta runs counter-clockwise from the outboard midplane,
#   - with override_psilim, for either current direction and a flux that
#     is nonzero on the axis, the last surface lies inside the boundary
#     given in the file.
#
# The magnetic axis in the file header is 1 cm off the true axis in every
# case, so the O-point search has to find it for both current directions.

import numpy as np
import pathlib
import sys
import tempfile

import dreamtests


EQGET = pathlib.Path(__file__).resolve().parents[3] / 'tools' / 'eqget'
R0, A, KAPPA, B0, TILT = 1.7, 0.5, 1.3, 2.0, 0.2
MU0 = 4e-7*np.pi
# psi = K*((R^2-R0^2)^2/(4 R0^2) + Z^2/kappa^2 + tilt*Z*(R^2-R0^2)/R0)
# solves Grad-Shafranov with constant p' and FF'; the tilt term is a
# homogeneous solution that makes it up-down asymmetric. Flux per radian.
K = 0.3/A**2
PPRIME = -2*K/(MU0*R0**2)
FFPRIME = -2*K/KAPPA**2


def psiExact(R, Z):
    return K*((R**2-R0**2)**2/(4*R0**2) + Z**2/KAPPA**2 + TILT*Z*(R**2-R0**2)/R0)


PSI_EDGE = psiExact(R0+A, 0)


def writeGEQDSK(filename, cocos=1, sign=1, zaxis=0, offset=0, n=129):
    """
    Write the equilibrium as a G-EQDSK file. 'sign' reverses the plasma
    current, 'zaxis' offsets the magnetic axis given in the header, and
    'offset' is added to the flux everywhere.
    """
    scale = sign*(2*np.pi if cocos >= 11 else 1)
    rleft, rdim, zdim = R0-1.0, 2.0, 2.0
    R = np.linspace(rleft, rleft+rdim, n)
    Z = np.linspace(-zdim/2, zdim/2, n)
    RR, ZZ = np.meshgrid(R, Z, indexing='ij')

    psin = np.linspace(0, 1, n)
    th = np.linspace(0, 2*np.pi, 41)
    rbdry, zbdry = R0 + A*np.cos(th), A*KAPPA*np.sin(th)
    rlim = np.array([rleft+0.05, rleft+rdim-0.05, rleft+rdim-0.05, rleft+0.05, rleft+0.05])
    zlim = np.array([-0.95, -0.95, 0.95, 0.95, -0.95])

    def block(values):
        values = np.ravel(values)
        s = ''.join(f'{v:16.9E}' + ('\n' if i % 5 == 4 else '') for i, v in enumerate(values))
        return s + ('\n' if values.size % 5 else '')

    with open(filename, 'w') as f:
        f.write(f"{'SOLOVEV':48s}{3:4d}{n:4d}{n:4d}\n")
        f.write(block([rdim, zdim, R0, rleft, 0]))
        f.write(block([R0, zaxis, scale*offset, scale*(PSI_EDGE+offset), B0]))
        f.write(block([1e6, scale*offset, 0, R0, 0]))
        f.write(block([zaxis, 0, scale*(PSI_EDGE+offset), 0, 0]))
        f.write(block(np.sqrt((R0*B0)**2 + 2*FFPRIME*PSI_EDGE*psin)))   # F = R B_phi
        f.write(block(1e5 + PPRIME*PSI_EDGE*(psin-1)))                  # p
        f.write(block(np.full(n, FFPRIME/scale)))                         # FF'
        f.write(block(np.full(n, PPRIME/scale)))                          # p'
        f.write(block(scale*(psiExact(RR, ZZ)+offset).T))
        f.write(block(1 + 2*psin))                                        # q
        f.write(f'{rbdry.size:5d}{rlim.size:5d}\n')
        f.write(block(np.column_stack([rbdry, zbdry])))
        f.write(block(np.column_stack([rlim, zlim])))


def run(args):
    """
    Run the test.
    """
    # eqget shows a figure when it fails to trace a flux surface
    import matplotlib
    matplotlib.use('Agg')
    if str(EQGET) not in sys.path:
        sys.path.insert(0, str(EQGET))
    from EQDSK import EQDSK

    npsi, ntheta = 40, 64
    psi_n = np.linspace(0, 1, npsi+1)[1:]
    cases = {
        'COCOS 1': dict(cocos=1),
        'COCOS 11': dict(cocos=11),
        'reversed current': dict(cocos=1, sign=-1),
        # The flux is far from zero on the axis, so the boundary is only
        # moved inwards if the shift follows psi_bdry-psi_axis.
        'override psilim': dict(cocos=1, offset=-2*PSI_EDGE, override=True),
        'override psilim, reversed current': dict(cocos=1, sign=-1, offset=-2*PSI_EDGE, override=True)
    }
    success = True
    luke = {}
    with tempfile.TemporaryDirectory() as tmp:
        gfile = str(pathlib.Path(tmp) / 'solovev.geqdsk')
        for name, kw in cases.items():
            override = kw.pop('override', False)
            writeGEQDSK(gfile, zaxis=0.01, **kw)
            try:
                eq = EQDSK(gfile, cocos=kw['cocos'], override_psilim=override, plot_on_error=False)
                luke[name] = eq.get_LUKE(npsi=npsi, ntheta=ntheta)
                th = np.linspace(0, 2*np.pi, ntheta)
                R, Z = eq.get_flux_surface(0.5, theta=th)
                if R.shape != th.shape or Z.shape != th.shape:
                    dreamtests.print_error(f"{name}: get_flux_surface returns shapes {R.shape}, {Z.shape} for theta of shape {th.shape}.")
                    success = False
            except Exception as ex:
                dreamtests.print_error(f"{name}: conversion failed: {ex}")
                success = False

    # The bicubic spline of psi has an error of order h^4, 1e-9 in psi_n on
    # this grid; G-EQDSK stores 10 significant digits. Both flux checks
    # below carry this error.
    TOLERANCE = 1e-8
    for name, eq in luke.items():
        sign = cases[name].get('sign', 1)
        offset = cases[name].get('offset', 0)
        R, Z = eq['ptx'] + eq['Rp'][0], eq['pty'] + eq['Zp'][0]
        psi_traced = psiExact(R, Z)/PSI_EDGE
        if 'override' in name:
            # psi_n is normalised to the shifted boundary: each surface is
            # on one level, and the last one inside the file boundary.
            err = np.amax(np.ptp(psi_traced, axis=0))
            if np.amax(psi_traced) >= 1:
                dreamtests.print_error(f"{name}: the last surface reaches psi/psi_edge = {np.amax(psi_traced):.6f}, outside the boundary.")
                success = False
        else:
            err = np.amax(np.abs(psi_traced - psi_n[None,:]))
        if err > TOLERANCE:
            dreamtests.print_error(f"{name}: traced points are off their flux level by up to {err:.2e} in psi_n.")
            success = False

        # The O-point search stops at a gradient of psi of 1e-5 (the default
        # of scipy.optimize.minimize), and the smallest curvature of psi at
        # the axis is 1.2, so the axis is found to about 1e-5. Allow ten
        # times that.
        Rp, Zp = eq['Rp'][0], eq['Zp'][0]
        if np.hypot(Rp-R0, Zp) > 1e-4:
            dreamtests.print_error(f"{name}: the axis (Rp, Zp) = ({Rp:.6f}, {Zp:.6f}) is not the magnetic axis ({R0}, 0).")
            success = False

        if np.amax(np.abs(eq['pty'][0,:])) > 1e-10 or np.any(eq['ptx'][0,:] <= 0):
            dreamtests.print_error(f"{name}: theta = 0 is not the outboard point at the height of the axis.")
            success = False

        # DREAM's theta runs counter-clockwise from the outboard midplane:
        # points with 0 < theta < pi lie above the axis, the rest below.
        sinth = np.sin(eq['theta'])
        side = np.abs(sinth) > 1e-12
        if np.any(np.sign(eq['pty'][side,:]) != np.sign(sinth[side])[:,None]):
            dreamtests.print_error(f"{name}: theta does not run counter-clockwise from the outboard midplane.")
            success = False

        # DREAM reads psi = psi_apRp/ptx[last, theta=0] = 2 pi psi/Rp at
        # r = ptx[:, theta=0], along the outboard ray from the axis.
        r = eq['ptx'][0,:]
        psi = sign*eq['psi_apRp'].ravel()/eq['ptx'][0,-1]*Rp/(2*np.pi)
        err = np.amax(np.abs(psi - offset - psiExact(Rp+r, Zp+0*r)))/abs(PSI_EDGE)
        if err > TOLERANCE:
            dreamtests.print_error(f"{name}: the flux in psi_apRp differs from the exact flux by up to {err:.2e} of psi_edge.")
            success = False

    if success:
        dreamtests.print_ok("An asymmetric Solov'ev G-EQDSK file converts to LUKE consistently with its analytic input.")

    return success
