import scipy.constants
from .Solver import Solver


class SolverAvalanche(Solver):
    """Diagnostics for a normalized stationary avalanche calculation."""

    def __init__(self, solverdata, output):
        super().__init__(solverdata, output)
        data = solverdata['avalanche']
        self.converged = bool(data['converged'][0])
        self.isNormalized = bool(data['isNormalized'][0])
        self.iterations = int(data['iterations'][0])
        for key in ('residual', 'mirrorResidual', 'negativeFraction', 'reservoirResidual',
                    'shapeChange', 'scalarChange', 'normalizationDensity', 'growthRate',
                    'criticalField', 'growthRateDerivative', 'leftResidual'):
            if key in data:
                setattr(self, key, float(data[key][0]))


    def meanParallelVelocity(self):
        """
        Return the effective beam velocity [m/s] on this surface. Convert
        DREAM's current convention and include the external RP primaries
        at c only if the mode has an active reservoir.
        """
        if not self.converged:
            raise ValueError("No converged avalanche mode.")
        eq = self.output.eqsys
        current = eq.f_hot.currentDensity()[0, 0]
        flux = self.output.grid.FSA_BOverBmin[0] * current / scipy.constants.e
        if hasattr(eq, 'n_re'):
            flux += scipy.constants.c * eq.n_re[0, 0]
        return flux / self.normalizationDensity


    def __str__(self):
        if not self.converged:
            return f"Avalanche solve failed after {self.iterations} iterations"
        if hasattr(self, 'criticalField'):
            return f"Marginal avalanche mode at {self.criticalField:g} V/m"
        return f"Avalanche eigenmode with growth rate {self.growthRate:g} s^-1"
