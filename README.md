# phi24 — Fibonacci quasicrystal reflector

phi24 is a silicon-photonics design study of a Fibonacci quasicrystal
reflector: a Si/SiO₂ multilayer stack whose layer sequence follows the
Fibonacci word instead of a periodic repeat. The repository contains the
chip layout, the simulation code that generated it, and the simulated
spectra for the exact stacks drawn.

This is a passive optical reflector. It contains no active switching,
modulation or detection elements.

## What is in this repository

- `layout/phi24.gds` — GDSII layout generated with gdsfactory on generic
  PDK layers, in micrometre units. Die size 5000 × 5000 µm, with seven
  test devices: Fibonacci S6–S10 mesas with ring resonators, periodic
  control devices, alignment marks and labels.
- `src/phi24.py` — layout generator, transfer-matrix (TMM) spectra,
  SAX circuit model, and geometry verification (polygon count,
  zero-area check, bounding box, minimum feature).
- `results/` — simulated spectra (`spectra.csv`, `spectra.json`) and the
  full numeric report (`report.json`) for the drawn stacks.
- `tests/` — test suite; CI rebuilds the layout and spectra and runs the
  tests on every push. Tagged releases attach the GDSII layout, the
  spectra and a zip of the repository.

## Simulated performance

Quarter-wave Si/SiO₂ layers at 1550 nm, air / stack / silicon substrate,
normal incidence, transfer-matrix method with constant refractive indices
taken from measured data at 1550 nm: Si n = 3.47924 (Franta 2017) and
SiO₂ n = 1.44398 (Malitson 1965), via refractiveindex.info (CC0).

| Stack | Layers | Mean reflectance, 1000–2200 nm | Reflectance at 1550 nm |
|---|---|---|---|
| Fibonacci S10 | 89 | 0.968 | 0.306 |
| Periodic AB×44 (control) | 88 | 0.878 | 1.000 |
| Fibonacci S8 | 34 | 0.949 | 0.820 |
| Periodic AB×17 (control) | 34 | 0.876 | 1.000 |

The Fibonacci stack reflects over a much broader band than the periodic
control of comparable layer count (mean reflectance 0.968 versus 0.878
across 1000–2200 nm), at the cost of low reflectance at the 1550 nm
design wavelength itself (0.306, where the periodic control reaches
1.000). phi24 is therefore a broadband fractal reflector, suited to
applications that need wideband reflection — optical filters, sensor and
laser mirrors, solar reflectors — not a narrowband 1550 nm resonator.

The SAX circuit model of the S10 device gives in→in power 0.306 and
in→out power 0.694 at 1550 nm, consistent with the transfer-matrix
result.

## Geometry verification

102 polygons, 0 zero-area polygons, bounding box 5000 × 5000 µm,
minimum feature 0.5 µm. Tests: 3/3 pass.

## Limits

- Simulation only: constant-index transfer-matrix model, with no
  material dispersion or absorption, and no FDTD verification.
- The layout uses generic PDK layers, not a foundry process deck, and
  has not been fabricated or measured. It is a design study, not a
  fabrication-ready chip.
- Performance is benchmarked against periodic stacks of comparable layer
  count, not against commercial distributed Bragg reflectors.

## Licence

phi24 Source-Available Licence 1.0 — see `LICENSE`. Individuals may use,
study and modify this work for their own use; redistribution, packaging
or sale requires prior written permission from the copyright holder.

Copyright © 2026 Americo Simoes (OLYSSIPO).

## Optimized 20-layer design (2026-12-30)

Fibonacci-seeded search (differential evolution + local refinement, measured
Si/SiO2 dispersion, TMM) converged away from the pure Fibonacci word to a
chirped alternating stack. Pure Fibonacci does **not** beat periodic on all
metrics; the optimized descendant does, except peak R at 1550 nm where
periodic is already 1.000000 (a tie at any practical precision).

| Metric | Optimized 20L | Periodic 34L | Fibonacci 34L |
|---|---|---|---|
| Layers | 20 | 34 | 34 |
| Total thickness | 3,903 nm | 6,444 nm | 5,813 nm |
| R at 1550 nm | 0.999978 | 1.000000 | 0.823 |
| R>=0.999 bandwidth | 958 nm (1155-2113) | 878 nm | 646 nm |
| Mean R 1200-2000 nm | 0.999908 | 0.991562 | 0.955945 |
| Mean R at 45 deg | 0.999222 | 0.969353 | 0.949357 |
| Tolerance yield (1% sigma, min R>=0.95) | 100% | 0% | 0% |

Full numbers and layer thicknesses: `results/optimized.json`.
Limits: simulation only, no absorption (k) modelled — claims are restricted
to >=1200 nm where Si is transparent; no fabrication, roughness, or
commercial-product comparison has been measured. A 24-layer refined variant
reaches R>=0.999 over 1306 nm at greater thickness (5,146 nm).

## Dispersion, absorption and FDTD cross-check (2026-12-30)

Following external review advice, spectra were recomputed with full
measured dispersion and absorption: Si Franta-25C 2017 tabulated n,k and
SiO2 Malitson 1965 (refractiveindex.info, CC0), complex-index TMM.
Full numbers: `results/dispersive.json`, code `src/dispersive_tmm.py`.

| Stack | Mean R 1000-2200, dispersive+k | Mean R, constant-n | R at 1550 |
|---|---|---|---|
| Fibonacci S10 | 0.969 | 0.968 | 0.306 |
| Periodic ABx44 | 0.868 | 0.878 | 1.000 |
| Optimized 20L | 0.998 | 0.998 | 0.999977 |
| Periodic 34L | 0.869 | 0.876 | 1.000 |

Absorption is negligible in-band: mean A 1000-2200 nm is 0.0013
(Fibonacci S10, concentrated below 1100 nm where Si k rises) and
0.000014 for the optimized 20L; at 1550 nm A is below 1e-6 for every
stack. Dispersion shifts the periodic controls down by about 0.01 in
mean R; the Fibonacci and optimized results barely move. Headline
claims stand.

FDTD cross-check (`src/fdtd1d.py`, `results/fdtd.json`): own 1D Yee
solver (meep not available in this environment), CW steady-state flux,
subpixel-averaged permittivity, dx = 2 nm, validated on a bare Si
interface (R 0.302 vs Fresnel 0.306). FDTD vs dispersive TMM at
1200/1550/2000 nm agrees within 0.005 in R for the optimized and
periodic stacks (e.g. optimized 1550: 0.993 vs 0.999977; periodic 1200:
0.494 vs 0.482) and within 0.023 at the narrow Fibonacci 1550 nm dip
(0.329 vs 0.306), where the high-Q resonance is still ringing at the
end of the run; R values up to 1.004 show the ~0.4% normalization/PML
error floor. This is a 1D normal-incidence cross-check, not a 3D
device simulation.

Fabrication has not been done and cannot be done from this
environment: no foundry access, no SOI/a-Si deposition, no measured
spectra. Simulation alone does not validate any coprocessor claim.

## Time-in-the-structure redesign (2026-12-30, v1.3.0)

Group delay was put inside the merit function, not compensated afterwards.
Alternating Si/SiO2 layer thicknesses were optimised (differential
evolution + L-BFGS-B/Powell) for reflectance **and** reflection
group-delay flatness, tau_r(lambda) = -d(arg r)/d(omega), over
1200-2000 nm with dispersive measured n,k (Si Franta 2017, SiO2
Malitson 1965, refractiveindex.info CC0). Code: `src/time_design.py`;
full numbers and layer thicknesses: `results/time_design.json`.

| Stack | Layers | Thickness | Mean R 1200-2000 | Min R | R>=0.999 width | tau_r RMS dev | tau_r p95-p5 | Pulse fidelity (400 nm FWHM) |
|---|---|---|---|---|---|---|---|---|
| v1.2 optimized | 20 | 3,903 nm | 0.999903 | 0.999124 | 953 nm | 19.49 fs | 64.5 fs | 0.829 |
| v1.2 refined | 24 | 5,146 nm | 0.999904 | 0.999781 | 1,108 nm | 29.35 fs | 93.1 fs | 0.955 |
| **time24** | 24 | 4,787 nm | 0.999843 | 0.999319 | 1,005 nm | **3.18 fs** | **8.8 fs** | **0.990** |
| **time28** | 28 | 5,590 nm | 0.999885 | 0.999185 | 1,002 nm | **3.11 fs** | **7.7 fs** | **0.990** |
| **time34** | 34 | 7,085 nm | 0.999984 | 0.998865 | 399 nm | **0.91 fs** | **2.8 fs** | **0.999** |

The entire timed-mirror design improves: group-delay variation falls
6-9x at 24/28 layers (32x at 34), reflected 400 nm-FWHM pulse fidelity
rises from 0.829/0.955 to 0.990+, mean R at 45 degrees and 1%-sigma
thickness tolerance yield (100%, min R >= 0.99) are maintained, and
time24 is thinner than the v1.2 refined 24-layer stack. Honest costs:
time24/time28 mean R is about 0.00006-0.00002 below v1.2 and their
contiguous R>=0.999 width is about 100 nm narrower than refined24;
time34 buys sub-femtosecond delay flatness with 34 layers, 7,085 nm
thickness and a narrow dip to R = 0.9989 inside the band. The chirped
v1.2 stacks reflect broadly but their penetration depth, hence delay,
walks with wavelength; designing time into the structure flattens it.
Simulation only; not fabricated, no commercial-DBR comparison.
