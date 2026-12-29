# DREAM – notes for Claude

DREAM (Disruption Runaway Electron Analysis Model) is a physics code for
runaway electrons in tokamak disruptions. It solves a coupled, non-linear
system of fluid and kinetic equations with a finite-volume method and a
Newton solver (PETSc). 
Paper: doi:10.1016/j.cpc.2021.108098. Docs: https://ft.nephy.chalmers.se/dream

## Code layout
- `fvm/`: generic finite-volume machinery: grids, flux-surface and bounce
  averaging, matrices, solvers, generic equation terms, boundary conditions.
- `src/Equations/`: the physics terms (`Fluid/`, `Kinetic/`, `Scalar/`) and
  physics quantities: collision frequencies, Coulomb logarithm, critical
  field, runaway source rates (Dreicer, hot-tail, avalanche, Compton,
  tritium), transport, SPI, bootstrap current.
- `src/Atomics/`, `src/ADAS.cpp`, `src/NIST.cpp`, `src/AMJUEL.cpp`,
  `tools/get_adas.py`: atomic data and rate coefficients.
- `src/Constants.cpp`: physical constants.
- `src/Settings/`: C++ side of the settings, including defaults
  (`DefineOptions`).
- `py/DREAM/`: Python interface. `py/DREAM/Settings/` defines the input that
  users write and must stay consistent with `src/Settings/`.
- `tests/cxx/`: C++ unit tests. `tests/physics/`: physics tests that compare
  against known results.

## Conventions
- Every equation term sets its matrix/vector elements AND its Jacobian
  (`SetMatrixElements`, `SetVectorElements`, `SetJacobianBlock`). If a term's
  value changes, its Jacobian must change consistently, or Newton
  convergence breaks or gives wrong answers.
- Pay attention to normalisations (momentum in units of m_e c, energies in
  eV vs J, SI units elsewhere). Mixed units are a common source of errors.

## Build and test
```
mkdir -p build && cd build && cmake .. && make -j
./testDREAM.sh          # from the repo root; runs C++ and physics tests
```
Building downloads ADAS data from the internet (`tools/get_adas.py`). A
build that fails with an HTTP error there is a network problem, not a code
problem.

## Pull request reviews
When reviewing a pull request, always read and follow
`.claude/skills/dream-pr-review/SKILL.md`. Its "Needs human review" section is
mandatory in every review.
