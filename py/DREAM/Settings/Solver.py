#
# Solver settings object
#################################

from .. DREAMException import DREAMException
from .. helpers import scal
from . ToleranceSettings import ToleranceSettings
from . Preconditioner import Preconditioner


LINEAR_IMPLICIT = 1
NONLINEAR       = 2
AVALANCHE       = 3

FIXED_FIELD = 1
MARGINAL    = 2
EXTERNAL_RP = 1
LOSS        = 2

BACKUP_SOLVER_NONE    = 0
LINEAR_SOLVER_LU      = 1
LINEAR_SOLVER_MUMPS   = 2
LINEAR_SOLVER_MKL     = 3
LINEAR_SOLVER_SUPERLU = 4
LINEAR_SOLVER_GMRES   = 5
LINEAR_SOLVER_MKL_SCHUR = 6


class Solver:
    

    def __init__(
        self, ttype=LINEAR_IMPLICIT, linsolv=LINEAR_SOLVER_LU,
        maxiter=100, verbose=False, checkresidual=True,
        savestatistics=True
    ):
        """
        Constructor.
        """
        self.avalancheMode = None
        self.reservoir = None
        self.setType(ttype)

        self.debug_printmatrixinfo = False
        self.debug_printjacobianinfo = False
        self.debug_savejacobian = False
        self.debug_savesolution = False
        self.debug_savematrix = False
        self.debug_savenumericaljacobian = False
        self.debug_saverhs = False
        self.debug_saveresidual = False
        self.debug_savesystem = False
        self.debug_timestep = 0
        self.debug_iteration = 1
        self.debug_rescaled = False

        self.backupsolver = None
        self.tolerance = ToleranceSettings()
        self.preconditioner = Preconditioner()
        self.setOption(linsolv=linsolv, maxiter=maxiter, verbose=verbose, checkresidual=checkresidual, saveconvergenceinfo=False, savestatistics=savestatistics)


    def setDebug(self, printmatrixinfo=False, printjacobianinfo=False, savejacobian=False,
                 savesolution=False, savematrix=False, savenumericaljacobian=False, saverhs=False,
                 saveresidual=False, savesystem=False, rescaled=False, timestep=0, iteration=1):
        """
        Enable output of debug information.

        :param int timestep:   Index of time step to generate debug info for. If ``0``, debug info is generated in every (iteration of every) time step.
        :param int savesystem: Save full equation system as a DREAMOutput file in the most recent iteration/time step.

        LINEAR SOLVER
        :param bool printmatrixinfo: If ``True``, calls ``PrintInfo()`` on the linear operator matrix.
        :param bool savematrix:      If ``True``, saves the linear operator matrix using a PETSc viewer.
        :param bool saverhs:         If ``True``, saves the right-hand side vector to a ``.mat`` file.

        NON-LINEAR SOLVER
        :param bool printjacobianinfo:     If ``True``, calls ``PrintInfo()`` on the jacobian matrix.
        :param bool savejacobian:          If ``True``, saves the jacobian matrix using a PETSc viewer.
        :param bool savesolution:          If ``True``, saves the solution vector to a ``.mat`` file.
        :param bool savenumericaljacobian: If ``True``, evaluates the jacobian matrix numerically and saves it using a PETSc viewer.
        :param bool saveresidual:          If ``True``, saves the residual vector to a ``.mat`` file.
        :param bool rescaled:              If ``True``, saves the rescaled versions of the jacobian/solution/residual.
        :param int iteration:              Index of iteration to save debug info for. If ``0``, saves in all iterations. If ``timestep`` is ``0``, this parameter is always ignored.
        """
        self.debug_printmatrixinfo = printmatrixinfo
        self.debug_printjacobianinfo = printjacobianinfo
        self.debug_savejacobian = savejacobian
        self.debug_savesolution = savesolution
        self.debug_savematrix = savematrix
        self.debug_savenumericaljacobian = savenumericaljacobian
        self.debug_saverhs = saverhs
        self.debug_saveresidual = saveresidual
        self.debug_savesystem = savesystem
        self.debug_rescaled = rescaled
        self.debug_timestep = timestep
        self.debug_iteration = iteration


    def setBackupSolver(self, backup):
        """
        Set the backup linear solver to use in case the main linear
        solver fails. Set to ``None`` to disable (default).
        """
        self.backupsolver = backup


    def setLinearSolver(self, linsolv):
        """
        Set the linear solver to use.
        """
        self.linsolv = linsolv


    def setMaxIterations(self, maxiter):
        """
        Set maximum number of allowed nonlinear iterations.
        """
        self.setOption(maxiter=maxiter)


    def setTolerance(self, reltol):
        """
        Set relative tolerance for nonlinear solve.
        """
        print("WARNING: The 'Solver.setTolerance()' method is deprecated. Please use 'Solver.tolerance.set(reltol=...)' instead.")
        self.tolerance.set(reltol=reltol)


    def setVerbose(self, verbose):
        """
        If 'True', generates excessive output during nonlinear solve.
        """
        self.setOption(verbose=verbose)


    def setCheckResidual(self, checkresidual):
        """
        If 'True', ensures that the residual is close to zero at the end of
        non-linear iteration in each time step.
        """
        self.setOption(checkresidual=checkresidual)


    def setSaveConvergenceInfo(self, saveconvergenceinfo):
        """
        If 'True', saves information about the non-linear convergence to the
        output file (|x| and |dx| norms in each time step and iteration).
        """
        self.setOption(saveconvergenceinfo=saveconvergenceinfo)


    def setSaveStatistics(self, savestatistics):
        """
        If 'True', saves information about the number of iterations per
        time step and whether or not the backup inverter was activated.
        """
        self.setOption(savestatistics=savestatistics)


    def setOption(
        self, linsolv=None, maxiter=None, verbose=None,
        checkresidual=None, saveconvergenceinfo=None,
        savestatistics=None
    ):
        """
        Sets a solver option.
        """
        if linsolv is not None:
            self.linsolv = linsolv
        if maxiter is not None:
            self.maxiter = maxiter
        if verbose is not None:
            self.verbose = verbose
        if checkresidual is not None:
            self.checkresidual = checkresidual
        if saveconvergenceinfo is not None:
            self.saveconvergenceinfo = saveconvergenceinfo
        if savestatistics is not None:
            self.savestatistics = savestatistics

        self.verifySettings()


    def setType(self, ttype):
        """Select the linearly implicit, nonlinear or avalanche solver."""
        if ttype not in (LINEAR_IMPLICIT, NONLINEAR, AVALANCHE):
            raise DREAMException(f"Solver: Unrecognized solver type {ttype}.")
        self.type = ttype


    def setAvalancheMode(self, mode, *, reservoir):
        """
        Solve for growth at FIXED_FIELD, or for the MARGINAL field at
        zero growth. LOSS discards outgoing particles. EXTERNAL_RP
        retains them as infinite-energy primaries on a growing branch.
        """
        self.setType(AVALANCHE)
        self.avalancheMode = mode
        self.reservoir = reservoir
        self._verifyAvalancheMode()


    def _verifyAvalancheMode(self):
        if self.avalancheMode not in (FIXED_FIELD, MARGINAL):
            raise DREAMException("Choose FIXED_FIELD or MARGINAL.")
        if self.reservoir not in (EXTERNAL_RP, LOSS):
            raise DREAMException("Choose EXTERNAL_RP or LOSS explicitly.")
        if self.avalancheMode == MARGINAL and self.reservoir != LOSS:
            raise DREAMException("A marginal avalanche mode requires LOSS.")


    def fromdict(self, data):
        """
        Load settings from the given dictionary.
        """
        self.type = int(scal(data['type']))
        self.linsolv = int(scal(data['linsolv']))
        
        if self.type == AVALANCHE and 'avalanche' in data:
            self.avalancheMode = int(scal(data['avalanche']['mode']))
            self.reservoir = int(scal(data['avalanche']['reservoir']))

        if 'maxiter' in data:
            self.maxiter = int(scal(data['maxiter']))

        if 'verbose' in data:
            self.verbose = bool(scal(data['verbose']))

        if 'checkresidual' in data:
            self.checkresidual = bool(scal(data['checkresidual']))

        if 'tolerance' in data:
            self.tolerance.fromdict(data['tolerance'])

        if 'preconditioner' in data:
            self.preconditioner.fromdict(data['preconditioner'])

        if 'backupsolver' in data:
            self.backupsolver = int(scal(data['backupsolver']))

        if 'saveconvergenceinfo' in data:
            self.saveconvergenceinfo = bool(scal(data['saveconvergenceinfo']))

        if 'savestatistics' in data:
            self.savestatistics = bool(scal(data['savestatistics']))

        if 'debug' in data:
            flags = ['printmatrixinfo', 'printjacobianinfo', 'savejacobian', 'savesolution', 'savematrix', 'savenumericaljacobian', 'saverhs', 'saveresidual', 'savesystem', 'rescaled']

            for f in flags:
                if f in data['debug']:
                    setattr(self, 'debug_{}'.format(f), bool(scal(data['debug'][f])))

            if 'timestep' in data['debug']:
                self.debug_timestep = int(scal(data['debug']['timestep']))
            if 'iteration' in data['debug']:
                self.debug_iteration = int(scal(data['debug']['iteration']))

        self.verifySettings()


    def todict(self, verify=True):
        """
        Returns a Python dictionary containing all settings of
        this Solver object.
        """
        if verify:
            self.verifySettings()

        data = {
            'type': self.type,
            'linsolv': self.linsolv,
            'maxiter': self.maxiter,
            'verbose': self.verbose,
            'checkresidual': self.checkresidual,
            'saveconvergenceinfo': self.saveconvergenceinfo
        }

        data['preconditioner'] = self.preconditioner.todict()

        data['tolerance'] = self.tolerance.todict()
        if self.type == AVALANCHE:
            data['avalanche'] = {'mode': self.avalancheMode, 'reservoir': self.reservoir}

        if self.type == LINEAR_IMPLICIT:
            data['debug'] = {
                'printmatrixinfo': self.debug_printmatrixinfo,
                'savematrix': self.debug_savematrix,
                'saverhs': self.debug_saverhs,
                'savesystem': self.debug_savesystem,
                'timestep': self.debug_timestep
            }
        elif self.type == NONLINEAR:
            data['debug'] = {
                'printjacobianinfo': self.debug_printjacobianinfo,
                'savejacobian': self.debug_savejacobian,
                'savesolution': self.debug_savesolution,
                'savenumericaljacobian': self.debug_savenumericaljacobian,
                'saveresidual': self.debug_saveresidual,
                'savesystem': self.debug_savesystem,
                'rescaled': self.debug_rescaled,
                'timestep': self.debug_timestep,
                'iteration': self.debug_iteration,
            }

            if self.backupsolver is not None:
                data['backupsolver'] = self.backupsolver

            data['savestatistics'] = self.savestatistics

        return data


    def verifySettings(self):
        """
        Verifies that the settings of this object are consistent.
        """
        if self.type == AVALANCHE:
            self._verifyAvalancheMode()
            if self.linsolv not in (LINEAR_SOLVER_LU, LINEAR_SOLVER_MKL, LINEAR_SOLVER_MKL_SCHUR):
                raise DREAMException("Avalanche modes require LU, MKL or MKL_SCHUR.")
            if not isinstance(self.maxiter, int) or self.maxiter < 2:
                raise DREAMException("At least two avalanche iterations are required.")
            self.tolerance.verifySettings()
            if not 0 < self.tolerance.reltol < 1:
                raise DREAMException("Choose a relative tolerance strictly between zero and one.")
        elif self.type == LINEAR_IMPLICIT:
            self.verifyLinearSolverSettings()

            if type(self.debug_printmatrixinfo) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_printmatrixinfo': {}. Expected boolean.".format(type(self.debug_printmatrixinfo)))
            elif type(self.debug_savematrix) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_savematrix': {}. Expected boolean.".format(type(self.debug_savematrix)))
            elif type(self.debug_saverhs) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_saverhs': {}. Expected boolean.".format(type(self.debug_saverhs)))
            elif type(self.debug_timestep) != int:
                raise DREAMException("Solver: Invalid type of parameter 'debug_timestep': {}. Expected integer.".format(type(self.debug_timestep)))

        elif self.type == NONLINEAR:
            if type(self.maxiter) != int:
                raise DREAMException(f"Solver: Invalid type of parameter 'maxiter': {type(self.maxiter)}. Expected integer.")
            elif type(self.verbose) != bool:
                raise DREAMException(f"Solver: Invalid type of parameter 'verbose': {type(self.verbose)}. Expected boolean.")
            elif type(self.checkresidual) != bool:
                raise DREAMException(f"Solver: Invalid type of parameter 'checkresidual': {type(self.checkresidual)}. Expected boolean.")
            elif type(self.saveconvergenceinfo) != bool:
                raise DREAMException(f"Solver: Invalid type of parameter 'saveconvergenceinfo': {type(self.saveconvergenceinfo)}. Expected boolean.")

            if type(self.debug_printjacobianinfo) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_printjacobianinfo': {}. Expected boolean.".format(type(self.debug_printjacobianinfo)))
            elif type(self.debug_savejacobian) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_savejacobian': {}. Expected boolean.".format(type(self.debug_savejacobian)))
            elif type(self.debug_savesolution) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_savesolution': {}. Expected boolean.".format(type(self.debug_savesolution)))
            elif type(self.debug_saverhs) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_saverhs': {}. Expected boolean.".format(type(self.debug_saverhs)))
            elif type(self.debug_saveresidual) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_saveresidual': {}. Expected boolean.".format(type(self.debug_saveresidual)))
            elif type(self.debug_rescaled) != bool:
                raise DREAMException("Solver: Invalid type of parameter 'debug_rescaled': {}. Expected boolean.".format(type(self.debug_rescaled)))
            elif type(self.debug_timestep) != int:
                raise DREAMException("Solver: Invalid type of parameter 'debug_timestep': {}. Expected integer.".format(type(self.debug_timestep)))
            elif type(self.debug_iteration) != int:
                raise DREAMException("Solver: Invalid type of parameter 'debug_iteration': {}. Expected boolean.".format(type(self.debug_iteration)))

            self.tolerance.verifySettings()
            self.verifyLinearSolverSettings()
        else:
            raise DREAMException("Solver: Unrecognized solver type: {}.".format(self.type))

        self.preconditioner.verifySettings()


    def verifyLinearSolverSettings(self):
        """
        Verifies the settings for the linear solver (which is used
        by both the 'LINEAR_IMPLICIT' and 'NONLINEAR' solvers).
        """
        solv = [
            LINEAR_SOLVER_LU, LINEAR_SOLVER_MUMPS, LINEAR_SOLVER_MKL,
            LINEAR_SOLVER_SUPERLU, LINEAR_SOLVER_GMRES, LINEAR_SOLVER_MKL_SCHUR
        ]
        if self.linsolv not in solv:
            raise DREAMException("Solver: Unrecognized linear solver type: {}.".format(self.linsolv))
        elif self.backupsolver is not None and (self.backupsolver not in solv and self.backupsolver != BACKUP_SOLVER_NONE):
            raise DREAMException("Solver: Unrecognized backup linear solver type: {}.".format(self.backupsolver))

        if self.type == LINEAR_IMPLICIT and self.linsolv == LINEAR_SOLVER_MKL_SCHUR:
            raise DREAMException("Solver: PARDISO Schur requires the nonlinear solver.")
