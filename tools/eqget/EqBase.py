# 
# Class for loading and working with a magnetic equilibrium stored in a
# GEQDSK file.
#
# Written by: Mathias Hoppe, 2022
#

import h5py
try:
    from matplotlib._contour import QuadContourGenerator
    def ContourGenerator(x, y, z):
        return QuadContourGenerator(x, y, z, None, True, 0)
except ModuleNotFoundError:
    import contourpy
    def ContourGenerator(x, y, z):
        return contourpy.contour_generator(x, y, z)

import matplotlib.pyplot as plt
import numpy as np
import re
from scipy.constants import mu_0
from scipy.interpolate import InterpolatedUnivariateSpline, RectBivariateSpline
import scipy.optimize


class EqBase:
    

    def __init__(self):
        """
        Constructor.
        """
        pass


    def _next_value(self, fh):
        """
        Load the next value from the text stream 'fh'.
        """
        pattern = re.compile(r"[ +\-]?\d+(?:\.\d+(?:[Ee][\+\-]\d\d)?)?")

        for line in fh:
            matches = pattern.findall(line)
            for m in matches:
                if "." in m:
                    yield float(m)
                else:
                    yield int(m)


    def cocos(self, nbr=None):
        """
        Returns COCOS factors given a COCOS number.

        Based on "cocos.m" in CHEASEGui, part of the CRPP Toolbox.
        """
        cocos = {}

        if nbr is None:
            nbr = self.cocos_number

        cocos['exp_Bp'] = 1 if nbr >= 11 else 0
        
        if nbr in [1, 11]:
            cocos['sigma_Bp'] = +1
            cocos['sigma_RphiZ'] = +1
            cocos['sigma_rhothetaphi'] = +1
            cocos['sigma_q_pos'] = +1
            cocos['sign_pprime_pos'] = -1
        elif nbr in [2, 12]:
            cocos['sigma_Bp'] = +1
            cocos['sigma_RphiZ'] = -1
            cocos['sigma_rhothetaphi'] = +1
            cocos['sigma_q_pos'] = +1
            cocos['sign_pprime_pos'] = -1
        elif nbr in [3, 13]:
            cocos['sigma_Bp'] = -1
            cocos['sigma_RphiZ'] = +1
            cocos['sigma_rhothetaphi'] = -1
            cocos['sigma_q_pos'] = -1
            cocos['sign_pprime_pos'] = +1
        elif nbr in [4, 14]:
            cocos['sigma_Bp'] = -1
            cocos['sigma_RphiZ'] = -1
            cocos['sigma_rhothetaphi'] = -1
            cocos['sigma_q_pos'] = -1
            cocos['sign_pprime_pos'] = +1
        elif nbr in [5, 15]:
            cocos['sigma_Bp'] = +1
            cocos['sigma_RphiZ'] = +1
            cocos['sigma_rhothetaphi'] = -1
            cocos['sigma_q_pos'] = -1
            cocos['sign_pprime_pos'] = -1
        elif nbr in [6, 16]:
            cocos['sigma_Bp'] = +1
            cocos['sigma_RphiZ'] = -1
            cocos['sigma_rhothetaphi'] = -1
            cocos['sigma_q_pos'] = -1
            cocos['sign_pprime_pos'] = -1
        elif nbr in [7, 17]:
            cocos['sigma_Bp'] = -1
            cocos['sigma_RphiZ'] = +1
            cocos['sigma_rhothetaphi'] = +1
            cocos['sigma_q_pos'] = +1
            cocos['sign_pprime_pos'] = +1
        elif nbr in [8, 18]:
            cocos['sigma_Bp'] = -1
            cocos['sigma_RphiZ'] = -1
            cocos['sigma_rhothetaphi'] = +1
            cocos['sigma_q_pos'] = +1
            cocos['sign_pprime_pos'] = +1
        else:
            raise ValueError(f"Invalid COCOS number specified: {nbr}.")

        cocos['sign_theta_clockwise'] = cocos['sigma_RphiZ']*cocos['sigma_rhothetaphi']
        return cocos


    def get_flux_surface(self, psi_n, theta=None, closedContourTol = 1e-6):
        """
        Trace the flux surface for the given normalized psi.
        """
        vertices = self.contour_generator.create_contour(psi_n)

        if type(vertices) == tuple:
            vertices = vertices[0]

        iClosedContour = None
        for i in range(len(vertices)):
            if len(vertices[i].shape)==2:
                if np.sqrt((vertices[i][0,0]-vertices[i][-1,0])**2 + (vertices[i][0,1]-vertices[i][-1,1])**2)<closedContourTol:
                    if np.amin(vertices[i][:,0]) < self.opoint[0] and np.amax(vertices[i][:,0]) > self.opoint[0] and np.amin(vertices[i][:,1]) < self.opoint[1] and np.amax(vertices[i][:,1]) > self.opoint[1]:
                        iClosedContour = i

        if iClosedContour is not None:
            R, Z = vertices[iClosedContour][:,0], vertices[iClosedContour][:,1]
        else:
            plotted = False
            for i in range(len(vertices)):
                if len(vertices[i].shape)==2:
                    plt.plot(vertices[i][:,0], vertices[i][:,1])
                    plotted = True

            plt.plot(*self.opoint, 'r.')

            msg = f'No closed flux surface was found for psi_n={psi_n}'
            if plotted:
                plt.title(msg)
                plt.show()
            raise ValueError(msg)

        if theta is not None:
            # Geometric angle about (R0, Z0), from +Z towards +R. Unwrap it,
            # since the contour can start anywhere, also across the jump of
            # arctan2 below the axis, and run in either direction.
            _theta = np.unwrap(np.arctan2(R-self.R0, Z-self.Z0))
            if _theta[-1] < _theta[0]:
                _theta, R, Z = _theta[::-1], R[::-1], Z[::-1]
            if not np.isclose(_theta[-1]-_theta[0], 2*np.pi):
                raise ValueError(f'The flux surface psi_n={psi_n} does not encircle (R0, Z0) once.')

            # The contour finding routine may give the same point more than
            # once, or two points a roundoff apart where the level equals a
            # grid value. A surface that is not star-shaped about (R0, Z0)
            # cannot be described by this angle.
            dtheta = np.diff(_theta)
            tol = 1e-12
            if np.any(dtheta < -tol):
                raise ValueError(f'The flux surface psi_n={psi_n} is not star-shaped about (R0, Z0).')
            keep = np.concatenate(([True], dtheta > tol))
            _theta, R, Z = _theta[keep], R[keep], Z[keep]

            # The contour is linear in psi_n between grid nodes and lies
            # off the level by up to a few 1e-3. Start from its minor
            # radius, linear in the angle, and move each point along its
            # ray from (R0, Z0) onto the level of the psi spline.
            # DREAM's theta runs counter-clockwise from the outboard
            # midplane, and t is the angle of _theta, from +Z towards +R.
            t = np.pi/2 - theta
            s, c = np.sin(t), np.cos(t)
            r = np.interp(t, _theta, np.hypot(R-self.R0, Z-self.Z0), period=2*np.pi)
            dpsi = self.psi_bdry - self.psi_axis
            # psi_n carries the roundoff of psi, which exceeds 1e-12 when
            # |psi| is large compared to dpsi.
            tol = max(1e-12, 16*np.finfo(float).eps*max(abs(self.psi_axis), abs(self.psi_bdry))/abs(dpsi))
            for _ in range(60):
                R, Z = self.R0 + r*s, self.Z0 + r*c
                f = (self.psi(R, Z, grid=False)-self.psi_axis)/dpsi - psi_n
                if np.amax(np.abs(f)) < tol:
                    break
                df = (self.psi(R, Z, dx=1, grid=False)*s + self.psi(R, Z, dy=1, grid=False)*c)/dpsi
                r = r - f/df
            else:
                raise ValueError(f'The flux surface psi_n={psi_n} could not be placed on its level.')

        return R, Z


    def parametrize_equilibrium(self, psi_n=None, npsi=40):
        """
        Calculates the magnetic equilibrum parameters used by the
        analytical magnetic field in DREAM for a range of flux surfaces.

        :param psi_n: List of normalized poloidal flux for which to calculate the parameters.
        :param npsi:  Number of psi points to calculate parameters for (uniformly spaced between (0, 1]).
        """
        if psi_n is None:
            psi_n = np.linspace(0, 1, npsi+1)[1:]

        radius, psi, kappa, delta, Delta, GOverR0, R, Z = [], [], [], [], [], [], [], []
        for p in psi_n:
            params = self._get_eq_parameters(p)

            radius.append(params['r_minor'])
            psi.append(params['psi'])
            kappa.append(params['kappa'])
            delta.append(params['delta'])
            Delta.append(params['Delta'])
            GOverR0.append(params['GOverR0'])
            R.append(params['R'])
            Z.append(params['Z'])

        radius = np.array(radius)
        psi = np.array(psi) * 2*np.pi / self.R0
        kappa = np.array(kappa)
        delta = np.array(delta)
        Delta = np.array(Delta)
        GOverR0 = np.array(GOverR0)

        return {
            'R0': self.R0,
            'r': radius,
            'psi': psi,
            'kappa': kappa,
            'delta': delta,
            'Delta': Delta,
            'GOverR0': GOverR0
        }


    def _get_eq_parameters(self, psi_n):
        """
        Calculates the magnetic equilibrium parameters used by the
        analytical magnetic field in DREAM for a *SINGLE* flux surface.
        """
        R, Z = self.get_flux_surface(psi_n)

        rho = self.rho(psi_n)
        r_minor = rho * self.a_minor
        Zind = np.argmax(abs(Z))

        R_upper = R[Zind]
        drho_dpsi = self.rho.derivative()(psi_n)
        R0 = self.R0
        R_major = self.R_major(psi_n)

        # Shaping parameters
        psi = self.psi(R[0], Z[0])[0,0]
        kappa = (max(Z)-min(Z)) / (2*r_minor)
        delta = (R_major - R_upper) / r_minor
        #Delta = self.R_major.derivative()(psi_n) / drho_dpsi / self.a_minor
        Delta = (max(R)+min(R))/2 - R0
        GOverR0 = self.f_psi(psi_n) / R0

        return {
            'r_minor': r_minor,
            'psi': psi,
            'kappa': kappa,
            'delta': delta,
            'Delta': Delta,
            'GOverR0': GOverR0,
            'R': R,
            'Z': Z
        }


    def get_Bpol_coeff(self):
        """
        Return the COCOS conversion coefficient for the poloidal
        magnetic field.
        """
        cocos = self.cocos()
        coeff = cocos['sigma_RphiZ']*cocos['sigma_Bp']/(2*np.pi)**cocos['exp_Bp']
        return coeff
        

    def get_Br(self, R, Z):
        """
        Return the radial magnetic field component on the given (R,Z) grid.
        """
        coeff = self.get_Bpol_coeff()
        Br = coeff/R * self.psi(R, Z, dy=1, grid=False)
        return Br


    def get_Bz(self, R, Z):
        """
        Return the vertical magnetic field component on the given (R,Z) grid.
        """
        coeff = self.get_Bpol_coeff()
        Bz = -coeff/R * self.psi(R, Z, dx=1, grid=False)
        return Bz


    def get_Btor(self, R, Z):
        """
        Return the toroidal magnetic field component on the given (R,Z) grid.
        """
        psi = self.psi(R, Z, grid=False)
        psi_n = (psi - self.psi_axis) / (self.psi_bdry - self.psi_axis)

        f  = self.f_psi(psi_n)
        Btor = f / R

        return Btor


    def get_RZ_of_Bmin(self, psi_n):
        """
        Returns the (R, Z) coordinates of the point with B=B_min along the
        given flux surface.
        """
        R, Z = self.get_flux_surface(psi_n)

        Br = self.get_Br(R, Z)
        Bz = self.get_Bz(R, Z)
        Bt = self.get_Btor(R, Z)

        B = np.sqrt(Br**2 + Bz**2 + Bt**2)

        i = np.argmin(B)
        return R[i], Z[i]


    def getBOfTheta(self, psi_n):
        """
        Evaluates the magnetic field strength along the specified flux
        surface as a function of poloidal angle.
        """
        R, Z = self.get_flux_surface(psi_n)
        B = self.getB(R, Z)
        theta = np.arctan2(Z-self.Z0, R-self.R0)

        return theta, B


    def getB(self, R, Z):
        """
        Evaluates the magnetic field strength in the specified (R, Z) point(s).
        """
        Br = self.get_Br(R, Z)
        Bz = self.get_Bz(R, Z)
        Bt = self.get_Btor(R, Z)

        B = np.sqrt(Br**2 + Bz**2 + Bt**2)

        return B

    
    def get_Jtor(self, R, Z):
        """
        Evaluates the toroidal plasma current density in the given
        (R, Z) point(s). [units: A/m^2]
        """
        psi = self.psi(R, Z, grid=False)
        psi_n = (psi - self.psi_axis) / (self.psi_bdry - self.psi_axis)

        pp  = self.p_prime(psi_n)
        ff  = self.f_psi(psi_n)
        ffp = self.ff_prime(psi_n)

        cocos = self.cocos()
        eBp = cocos['exp_Bp']
        sBp = cocos['sigma_Bp']
        fac = sBp/(2*np.pi)**eBp

        return ((fac*R)*pp + ffp/(mu_0*R*fac)) 


    def get_Jpar(self, R, Z):
        """
        Evaluates the parallel plasma current density in the given (R, Z)
        point(s). [units: A/m^2].
        """
        psi = self.psi(R, Z, grid=False)
        psi_n = (psi - self.psi_axis) / (self.psi_bdry - self.psi_axis)

        pp  = self.p_prime(psi_n)
        ff  = self.f_psi(psi_n)
        ffp = self.ff_prime(psi_n)
        B   = self.getB(R, Z)

        cocos = self.cocos()
        eBp   = cocos['exp_Bp']
        sBp   = cocos['sigma_Bp']
        fac   = sBp/(2*np.pi)**eBp

        return (fac*pp*ff/B + ffp*B/(ff*mu_0*fac))


    def get_J_at_Bmin(self, psi_n, jfunc):
        """
        Evaluate the toroidal plasma current density at B=Bmin on the
        specified flux surface.

        :param psi_n: Normalized poloidal flux of surface to evaluate Jtor for.
        :param jfunc: Function to use to evaluate current density.
        """
        if not np.isscalar(psi_n):
            p = [psi_n]
        else:
            p = psi_n

        J = []
        BT_B = []
        for psi in psi_n:
            R, Z = self.get_RZ_of_Bmin(psi)
            Jf = jfunc(R, Z).flatten()[0]
            J.append(Jf)

        if np.isscalar(psi_n):
            return J[0]
        else:
            return np.array(J)


    def get_Jtor_at_Bmin(self, psi_n):
        """
        Evaluate the toroidal current density at B=B_min.
        """
        return self.get_J_at_Bmin(psi_n, jfunc=self.get_Jtor)


    def get_Jpar_at_Bmin(self, psi_n):
        """
        Evaluate the parallel current density at B=B_min.
        """
        return self.get_J_at_Bmin(psi_n, jfunc=self.get_Jpar)


    def get_r(self, psi_n):
        """
        Get the minor radius coordinate of the given flux surface.
        """
        return self.rho(psi_n)*self.a_minor


    def get_r_distance(self, psi_n):
        """
        Get the distance from the magnetic axis to the given flux surface along
        the Z=Z0 line.
        """
        psi_n = np.asarray(psi_n)
        scalar_input = psi_n.ndim == 0
        orig_shape = psi_n.shape
        psi_n = np.atleast_1d(psi_n).ravel()

        r_dist = np.empty(psi_n.size)
        for i, p in enumerate(psi_n):
            R, _ = self.get_flux_surface(p, theta=0)
            r_dist[i] = R - self.R0

        r_dist = r_dist.reshape(orig_shape)
        return r_dist.item() if scalar_input else r_dist


    def get_rho_tor(self, psi_n):
        """
        Get the normalized toroidal flux coordinate corresponding to the
        given normalized poloidal flux points.
        """
        psi_n = np.asarray(psi_n)
        scalar_input = psi_n.ndim == 0
        orig_shape = psi_n.shape
        psi_n = np.atleast_1d(psi_n).ravel()

        Qint = self.q.antiderivative()
        PHI = Qint(1.0) - Qint(0.0)
        Phi = Qint(psi_n) - Qint(0.0)
        rho_tor = np.sqrt(Phi/PHI).reshape(orig_shape)

        return rho_tor.item() if scalar_input else rho_tor


    def process_data(self, data, override_psilim=False, plot_on_error=True):
        """
        Load data from the given EQDSK dictionary.
        """
        self.nr = data['nx']
        self.nz = data['ny']
        self.cocos_number = data['cocos']

        psi = data['psi']
        self.bcentr = data['bcentr']
        self.psi_axis = data['psiaxis']
        self.psi_bdry = data['psiedge']

        psi_n = np.linspace(0, 1, self.nr)

        self.f_psi    = InterpolatedUnivariateSpline(psi_n, data["fpol"])
        self.ff_prime = InterpolatedUnivariateSpline(psi_n, data["ffprime"])
        self.q        = InterpolatedUnivariateSpline(psi_n, data["q"])
        self.pressure = InterpolatedUnivariateSpline(psi_n, data["p"])
        self.p_prime  = InterpolatedUnivariateSpline(psi_n, data["pprime"])

        self.R0 = data['raxis']
        self.Z0 = data['zaxis']
        self.R = np.linspace(data["rleft"], data["rleft"]+data["rboxlen"], self.nr)
        self.Z = np.linspace(data["zmid"]-data["zboxlen"]/2, data["zmid"]+data["zboxlen"]/2, self.nz)

        self.psi = RectBivariateSpline(self.R, self.Z, psi)

        if 'rlim' in  data and 'zlim' in data:
            self.rlim = data['rlim']
            self.zlim = data['zlim']
        else:
            self.rlim = []
            self.zlim = []

        if 'rplas' in data and 'zplas' in data:
            self.rplas = data['rplas']
            self.zplas = data['zplas']
        else:
            self.rplas = []
            self.zplas = []

        # Locate O-point. The axis given in the file can be off, and the
        # flux surfaces are traced and written about (R0, Z0).
        self.opoint = self.find_o_point()
        self.R0, self.Z0 = float(self.opoint[0]), float(self.opoint[1])

        if override_psilim:
            self.psi_axis = float(self.psi(*self.opoint, grid=False))
            if override_psilim == True:
                eps = 2e-4 * np.sign(self.psi_bdry - self.psi_axis)
            else:
                eps = override_psilim * np.sign(self.psi_bdry - self.psi_axis)

            self.psi_bdry = float(self.psi(self.rplas[0], self.zplas[0], grid=False)) - eps

        # Set up contour generator
        psi2d = np.transpose(self.psi(self.R, self.Z))
        psin2d = (psi2d - self.psi_axis) / (self.psi_bdry - self.psi_axis)
        R, Z = np.meshgrid(self.R, self.Z)
        self.psin2d = psin2d
        self.contour_generator = ContourGenerator(R, Z, psin2d)

        rho = np.zeros(psi_n.shape)
        R_major = np.zeros(psi_n.shape)

        try:
            for i, i_psiN in enumerate(psi_n[1:]):
                surface_R, surface_Z = self.get_flux_surface(psi_n=i_psiN)

                rho[i+1] = (max(surface_R)-min(surface_R)) / 2
                R_major[i+1] = (max(surface_R)+min(surface_R)) / 2
        except Exception as ex:
            if plot_on_error:
                self.plot_psi()
            print(f"Failed to locate flux surfaces: {ex}.")
            plt.show()
            raise ex

        self.lcfs_R = surface_R
        self.lcfs_Z = surface_Z

        self.a_minor = rho[-1]

        rho = rho / rho[-1]

        # The surface psi_n = 0 is the magnetic axis
        R_major[0] = self.R0

        self.rho = InterpolatedUnivariateSpline(psi_n, rho)
        self.R_major = InterpolatedUnivariateSpline(psi_n, R_major)


    def plot_psi(self, ax=None, normalized=False, bdry=True, wall=True, opoint=True):
        """
        Make a contour plot of the poloidal flux.
        """
        psi2d = np.transpose(self.psi(self.R, self.Z))
        psi_bdry = self.psi_bdry
        if normalized:
            psi2d = (psi2d - self.psi_axis) / (self.psi_bdry - self.psi_axis)
            psi_bdry = 1

        R, Z = np.meshgrid(self.R, self.Z)

        fig = None
        if ax is None:
            fig, ax = plt.subplots(1, 1, figsize=(6, 8))
        else:
            fig = ax.figure

        cntrs = ax.contourf(R, Z, psi2d, levels=20)
        if bdry:
            ax.contour(R, Z, psi2d, levels=[psi_bdry], colors='w')
            try:
                surface_R, surface_Z = self.get_flux_surface(psi_n=1)
                ax.plot(surface_R, surface_Z, 'r--', label='Calculated bdry')
            except: pass

        if wall and len(self.rlim)>0:
            ax.plot(self.rlim, self.zlim, 'k', linewidth=2)

        if opoint:
            ax.plot(self.R0, self.Z0, 'wo', label='Magnetic axis')
            ax.plot(*self.opoint, 'rx', label='Calculated axis')

        if opoint or bdry:
            ax.legend(draggable=True)
        ax.axis('equal')
        fig.colorbar(cntrs, ax=ax, label=r'$\psi(r)$ (Wb)')

        return ax


    def plot_flux_surfaces(self, ax=None, nr=10, ntheta=200, fit=True, *args, **kwargs):
        """
        Plot the flux surfaces of this magnetic equilibrium.

        :param ax:       Matplotlib Axes object to use for drawing.
        :param nr:       Number of flux surfaces to plot.
        :param ntheta:   Number of poloidal angles to plot (for contour fit).
        :param fit:      If ``True``, plots the DREAM parameter fit surfaces instead of the actual flux surfaces.
        :param *args:    Arguments for ``ax.plot()``.
        :param **kwargs: Keyword arguments for ``ax.plot()``.
        """
        fig = None
        if ax is None:
            fig, ax = plt.subplots()
        else:
            fig = ax.figure

        if fit:
            theta = np.linspace(0, 2*np.pi, ntheta)
            p = self.parametrize_equilibrium(npsi=nr)

            for i in range(p['r'].size):
                R = p['R0'] + p['Delta'][i] + p['r'][i]*np.cos(theta + p['delta'][i]*np.sin(theta))
                Z = p['r'][i]*p['kappa'][i]*np.sin(theta)

                ax.plot(R, Z, *args, **kwargs)
            ax.axis('equal')
        else:
            psi_n = np.linspace(0, 1, nr+1)[1:]
            for p in psi_n:
                R, Z = self.get_flux_surface(p)
                ax.plot(R, Z, *args, **kwargs)
            ax.axis('equal')

        if len(self.rlim) > 0:
            ax.plot(self.rlim, self.zlim, 'k', linewidth=2)
        if len(self.rplas) > 0:
            ax.plot(self.rplas, self.zplas, 'b', linewidth=2)

        ax.plot(self.R0, self.Z0, 'rd', linewidth=2)

        return ax


    def get_LUKE(self, npsi=80, ntheta=90):
        """
        Returns equilibrium data in the LUKE equilibrium format.
        """
        theta = np.linspace(0, 2*np.pi, ntheta)
        psi_n = np.linspace(0, 1, npsi+1)[1:]

        Rp, Zp = self.R0, self.Z0

        ptx = np.zeros((psi_n.size, ntheta))
        pty = np.zeros((psi_n.size, ntheta))
        for i in range(npsi):
            ptx[i,:], pty[i,:] = self.get_flux_surface(psi_n[i], theta=theta)

        # DREAM divides psi_apRp by the outboard minor radius of the last
        # surface (ptx at theta = 0) and expects 2*pi*psi/Rp, with psi the
        # poloidal flux per radian, taken where ptx is (COCOS >= 11 stores
        # the total flux)
        psi = self.psi(ptx[:,0], pty[:,0], grid=False)
        psi /= (2*np.pi)**self.cocos()['exp_Bp']
        psi_apRp = 2*np.pi * psi * (ptx[-1,0]-Rp) / Rp

        ptBx = self.get_Br(ptx, pty)
        ptBy = self.get_Bz(ptx, pty)
        ptBPHI = self.get_Btor(ptx, pty)

        return {
            'id': 'GEQDSK data',
            'Rp': np.array([Rp]), 'Zp': np.array([Zp]),
            'psi_apRp': psi_apRp,
            'theta': theta,
            'ptx': ptx.T-Rp, 'pty': pty.T-Zp,
            'ptBx': ptBx.T, 'ptBy': ptBy.T, 'ptBPHI': ptBPHI.T
        }


    def find_o_point(self):
        """
        Locate the (R, Z) coordinates of the O-point.
        """
        # psi has its extremum on the axis: a minimum if it rises towards the
        # boundary, a maximum otherwise. The direction depends on the sign
        # of the plasma current, not only on the COCOS convention.
        # Normalised, so that the stopping tolerance of the minimiser does
        # not depend on the size of psi.
        dpsi = self.psi_bdry - self.psi_axis
        if dpsi == 0:
            raise ValueError('psi_axis equals psi_bdry, so the O-point cannot be located.')
        s = 1/dpsi

        if tuple(int(v) for v in scipy.__version__.split('.')[:2]) >= (1, 9):
            def jac(x):
                dpsi_dx = self.psi.partial_derivative(1, 0)
                dpsi_dy = self.psi.partial_derivative(0, 1)

                return s*np.array([dpsi_dx(*x), dpsi_dy(*x)]).flatten()
        else:
            jac = None

        res = scipy.optimize.minimize(lambda x : self.psi(*x)*s, x0=(self.R0, self.Z0), jac=jac)

        if res.success:
            return res.x
        else:
            raise Exception(f"Unable to locate O-point: {res.message}.")


    def get_SOFT(self, nr=80, nz=90, find_maxis=True):
        """
        Returns equilibrium data in the SOFT equilibrium format.
        """
        if len(self.rplas) == 0 or len(self.rlim) == 0:
            raise Exception("Generation of SOFT equilibrium requires a wall and plasma boundary to be specified.")

        rmin = min(np.amin(self.rlim), np.amin(self.rplas))
        rmax = max(np.amax(self.rlim), np.amax(self.rplas))
        zmin = min(np.amin(self.zlim), np.amin(self.zplas))
        zmax = max(np.amax(self.zlim), np.amax(self.zplas))

        r, z = np.linspace(rmin, rmax, nr), np.linspace(zmin, zmax, nz)
        R, Z = np.meshgrid(r, z)

        verBr = self.get_Br(R[0,:], Z[0,:])
        verBz = self.get_Bz(R[0,:], Z[0,:])
        verBphi = self.get_Btor(R[0,:], Z[0,:])

        raxis, zaxis = self.opoint

        return {
            'name': 'EQDSK',
            'desc': 'EQDSK',
            'cocos': self.cocos_number,
            'maxis': np.array([raxis, zaxis]),
            'Br': self.get_Br(R, Z),
            'Bz': self.get_Bz(R, Z),
            'Bphi': self.get_Btor(R, Z),
            'Psi': self.psi(r, z),
            'verBr': verBr,
            'verBz': verBz,
            'verBphi': verBphi,
            'separatrix': np.array([self.rplas, self.zplas]),
            'wall': np.array([self.rlim, self.zlim]),
            'r': r, 'z': z,
        }


    def save_eq_parameters(self, filename, nr=40):
        """
        Save the DREAM analytical equilibrium parameters corresponding to this
        GEQDSK file to an HDF5 file named ``filename``.
        """
        params = self.parametrize_equilibrium(npsi=nr)

        with h5py.File(filename, 'w') as f:
            f['r'] = params['r']
            f['Delta'] = params['Delta']
            f['delta'] = params['delta']
            f['GOverR0'] = params['GOverR0']
            f['kappa'] = params['kappa']
            f['psi_p'] = params['psi']

    
    def save_LUKE(self, filename, npsi=80, ntheta=90):
        """
        Save this equilibrium in a LUKE compatible equilibrium file.
        """
        equil = self.get_LUKE(npsi=npsi, ntheta=ntheta)

        with h5py.File(filename, 'w') as f:
            f.create_group('equil')

            for key in equil.keys():
                f[f'equil/{key}'] = equil[key]


    def save_SOFT(self, filename, nr=80, nz=90, find_maxis=True):
        """
        Save this equilibrium in a SOFT compatible equilibrium file.
        """
        equil = self.get_SOFT(nr=nr, nz=nz, find_maxis=find_maxis)

        with h5py.File(filename, 'w') as f:
            for key in equil.keys():
                f[key] = equil[key]


