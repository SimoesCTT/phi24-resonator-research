# phi24 — Fibonacci quasicrystal reflector test chip (fresh rebuild)

**Design study only. Simulated facts only. Not fabrication-ready, no foundry
run has been made, and no Millennium-problem claims are made.**

Cleared and rebuilt fresh on 2026-12-30. The previous layout was degenerate
(all GDSII coordinates zero from a units bug); nothing from it is carried over
except the Fibonacci-stack idea, which is known quasicrystal optics.

## What is here
- `layout/phi24.gds` — gdsfactory layout, generic PDK layers, micrometre
  units, 5000×5000 µm die, 7 test devices (Fibonacci S6–S10 mesas with ring
  resonators, periodic controls), alignment marks, labels.
- `src/phi24.py` — layout generator, transfer-matrix spectra, SAX circuit
  model, geometry/DRC verification (non-degenerate, bbox, min feature).
- `results/` — spectra CSV/JSON and full report from the exact drawn stacks.
- CI rebuilds layout + spectra and runs tests on every push; tagged releases
  attach GDS, spectra and a zip.

## Simulated results (constant measured n at 1550 nm)
Indices: Si n=3.47924 (Franta 2017), SiO2 n=1.44398 (Malitson 1965), via
Iris 3.1 / refractiveindex.info (CC0). Quarter-wave layers at 1550 nm,
air / stack / Si substrate, normal incidence.

| stack | layers | mean R 1000–2200 nm | R at 1550 nm |
|---|---|---|---|
| Fibonacci S10 | 89 | 0.968 | 0.306 |
| Periodic AB×44 | 88 | 0.878 | 1.000 |
| Fibonacci S8 | 34 | 0.949 | 0.820 |
| Periodic AB×17 | 34 | 0.876 | 1.000 |

The Fibonacci stack is a broadband fractal reflector, not a 1550 nm
resonator; the periodic control wins at the design wavelength. That is the
honest result.

## Geometry verification
102 polygons, 0 zero-area, bbox 5000×5000 µm, min feature 0.5 µm.
Tests: 3/3 pass.

## Limits
Constant-n TMM (no dispersion/absorption), generic PDK (not a foundry
deck), no FDTD, no fabrication, no measurement. Next honest step would be
dispersive Iris spectra + FDTD of one device, then a foundry PDK port.
