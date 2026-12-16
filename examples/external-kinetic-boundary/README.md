# Two-way external kinetic boundary

Run from the DREAM repository root with a built `dreami` and a
Python environment with DREAM's dependencies and Matplotlib.

## Double field reversal

```sh
python examples/external-kinetic-boundary/reversal.py two-pole-demo \
    --binary build/iface/dreami
```

A dilute, isotropic seed starts near zero momentum. A prescribed electric
field first accelerates it to positive parallel momentum, reverses to drive
it through zero to negative parallel momentum, then reverses again and
brings it back near zero. Each excursion reaches just beyond one unit of
parallel momentum in the collisionless limit. The kinetic grid uses the
nonnegative magnitude p. The two crossings of p=1 are near the positive
and negative ends of the pitch range, respectively.

All runs use the same initial packet, time steps and cell widths below
$p=1$. Runaway sources and radial transport are disabled.

| Run | Outer momentum face | Outside p=1 |
| --- | --- | --- |
| `wide/` | p=2, `BC_F_0` | The packet remains on the kinetic grid to within the reported numerical loss through p=2 |
| `cut-extrapolation/` | p=1, flux extrapolation | The last two accepted momentum cells supply the inward flux request |
| `cut-cell-center/` | p=1, cell-center exponential | The last accepted cell anchors the tail, and each directional inventory sets its width |

The script checks particle and current balance in each cut-grid run. It
verifies that both directional inventories load and return most of their
population and that the packets pass through zero parallel momentum
between excursions.

| Output | What it shows |
| --- | --- |
| `density-budget.png` and `density-budget.pdf` | Field pulse, density below p=1, and both directional populations above p=1 |
| `distribution-contours.png` and `distribution-contours.pdf` | Shared logarithmic contours in parallel and perpendicular momentum at five times, with the p=1 face marked |
| `summary.json` | Peak directional populations, final resolved fractions and mean parallel momenta, and balance errors |
| `cut-extrapolation/`, `cut-cell-center/` and `wide/` | Settings, DREAM outputs, and native run logs |

Add `--analyze-only` to regenerate the figures from the saved runs.

## Avalanche-tail relaxation

```sh
python examples/external-kinetic-boundary/avalanche_relaxation.py avalanche-relaxation \
    --binary build/iface/dreami
```

The seed is DREAM's analytic avalanche distribution for fully ionized
hydrogen at $E=10E_c$. The simulation starts at the quench to $E=0.5E_c$ and
holds that field fixed. Collisional drag and pitch scattering remain active,
along with electric advection in momentum and pitch. Runaway sources and
radiative losses are disabled.

All runs share the same cells and initial distribution through $p=30m_ec$
and use the same time steps. The wide run extends to $p=320m_ec$. The two
cut runs place the same seed above $p=30m_ec$ in their external inventories
and use flux extrapolation or the cell-center exponential for the return flux.
All runs use first-order upwind advection.

| Output | What it shows |
| --- | --- |
| `relaxation.png` | Population above the cut, net inward rate, energy spectra at three times, and mean pitch in the last shared cell |
| `summary.json` | Returned fractions, signed balances and limiter diagnostics for each model, edge pitch, and the exponential's fitted width |
| `cut-cell-center/`, `cut-extrapolation/` and `wide/` | Settings, DREAM outputs, and native run logs |

The dotted spectra reconstruct the exponential tail from each saved snapshot.
Add `--reuse` to run missing cases in an existing output directory. With
saved wide and exponential runs, this runs only the extrapolation case.
Add `--analyze-only` to regenerate the figure and summary from saved runs.

At 3.28 s, the wide reference returns about 63% of the initial exterior
population, the cell-center exponential returns about 93%, and flux
extrapolation has essentially emptied its exterior. The signed boundary
balance closes to roundoff in both cut runs.

**Plateau limitation.** Cutting through an occupied plateau can give
inaccurate return rates. Pitch scattering, electric acceleration and
synchrotron losses can change the exterior pitch profile with momentum.
Resolve the relevant spectrum for quantitative plateau studies.
