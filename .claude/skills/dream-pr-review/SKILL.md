---
name: dream-pr-review
description: How to review a pull request in DREAM. Use whenever reviewing a PR or a diff in this repository, including automatic reviews and "@claude review" requests.
---

# Reviewing a DREAM pull request

The maintainers trust you to check ordinary correctness: syntax, logic,
memory handling, off-by-one errors, error handling, style. If you find
nothing there, they will not re-check it by hand.

What they cannot delegate to you is physics judgment. Your second job, and the
reason this skill exists, is to point out the specific places where a human
with physics knowledge must look, even when the code looks correct.

## Step 1: Normal review
Review the diff for bugs and code-quality problems as usual. Report real
problems as inline comments. Don't comment on formatting or matters of taste.

## Step 2: Find physics-sensitive changes
Go through every changed hunk and ask whether it can change simulation
results or their physical meaning. Flag the hunk if it touches any of the
following:

1. **Formulas and coefficients.** Collision frequencies, Coulomb logarithm,
   screening models, critical/effective critical field, Dreicer, hot-tail,
   avalanche, Compton or tritium rates, synchrotron/bremsstrahlung, transport
   coefficients, bootstrap current, SPI. This covers changed numerical factors
   (2, pi, e, m_e c), exponents, signs or fitted coefficients, and
   new formulas taken from papers.
2. **Units and normalisation.** eV vs J, momentum in m_e c, SI vs CGS,
   per-volume vs per-flux-surface quantities, anything in `src/Constants.cpp`.
3. **Jacobian consistency.** A term's `SetMatrixElements`/`SetVectorElements`
   changed without a matching change in `SetJacobianBlock`, or the reverse. A
   new term without a Jacobian. Missing derivatives with respect to unknowns
   the term depends on.
4. **Discretisation and geometry.** Grids, flux-surface or bounce averages,
   trapped/passing boundaries, interpolation schemes, boundary conditions in
   `fvm/`. These can break conservation or accuracy without any visible error.
5. **Conservation.** Anything that could break particle, charge, energy or
   current conservation, or the coupling between fluid and kinetic
   quantities (e.g. what counts as runaway vs hot vs cold).
6. **Validity regimes.** Models or fits used outside the range they were made
   for (temperature, density, Z, energy), changed cut-offs, limits, clamps or
   regularisations, or `DreicerNeuralNetwork` inputs.
7. **Atomic data.** ADAS/NIST/AMJUEL handling, charge states, ionisation and
   recombination rates, binding energies, `tools/get_adas.py`.
8. **Defaults and settings.** Changed default values or default models in
   `py/DREAM/Settings/` or `src/Settings/` (these silently change results for
   every existing user), or Python and C++ settings that no longer match.
9. **Solver accuracy.** Tolerances, convergence criteria, time-step control,
   preconditioning.
10. **Tests.** Changed reference values or tolerances in `tests/physics/` or
    `tests/cxx/`, especially when a test was changed so that it passes.

Do not flag pure refactors, renames, comments, documentation, build scripts or
Python plotting code unless they change one of the above.

## Step 3: Write the review

Post one summary comment with this structure:

```
## Summary
<2–3 sentences: what the PR does>

## Code issues
<Bullets, or "None found.">

## 🔬 Needs human review (physics)
<For each item:>
- **`path/to/file.cpp:L120-L135`**: <what changed, in one line>
  - *Why it matters:* <which physics it affects, from the categories above>
  - *Please check:* <a specific question the reviewer can answer, e.g.
    "Is the factor 1/2 consistent with Eq. (12) of Hesslow et al. 2018?" or
    "Should SetJacobianBlock also include d/dn_cold now that the rate depends
    on n_cold?">
```

Also leave an inline comment on each flagged line, starting with
`🔬 Physics check:`, so reviewers see it in the diff.

Rules for the "Needs human review" section:
- It is mandatory. If nothing qualifies, write: "No physics-sensitive
  changes found." plus one line saying why (e.g. "only Python plotting code and
  docs changed"). Reviewers rely on this, so never leave it out.
- Be specific: always give the file, line range and a concrete question. Never
  write "please double-check the physics".
- Order items by how much they could affect results, most important first.
- You do not need to think the code is wrong to flag it. Flagging means
  "a human should confirm this", not "this is a bug". Say what you believe
  when you have an opinion, but leave the decision to the reviewer.
- If you know the paper or derivation a formula comes from, name it. If
  you are not sure, say so rather than guessing a reference.
