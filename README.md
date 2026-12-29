# axiflow

Steady, laminar, incompressible flow solver in C++17, written from scratch with no dependencies, and checked
against an exact solution, a classic numerical benchmark and laboratory measurements.

By **Eduardo Mariola**, Chemical Engineering, UNESP (Brazil).

![Centreline velocity against PIV data](docs/fda_nozzle_re500.png)

## Method

- Finite volumes on a staggered grid, planar or axisymmetric
- SIMPLEC pressure-velocity coupling; central differencing by deferred correction
- Pressure correction by conjugate gradients with a multigrid (cell aggregation, W-cycle) preconditioner
- Line Gauss-Seidel for momentum; each grid starts from the solution on the coarser one

## Validation

| Case | Reference | Result |
|---|---|---|
| Pipe flow | Hagen-Poiseuille, exact | pressure-gradient error 0.11% at 32 cells; observed order 1.99 |
| Lid-driven cavity, 128 x 128 | Ghia et al. (1982) | max difference 0.0049 / 0.0020 / 0.0030 of lid speed at Re 100 / 400 / 1000 |
| FDA nozzle, throat Re = 500 | PIV, up to five data sets from three laboratories | see below |

**FDA nozzle.** A 12 mm pipe with a 4 mm throat, measured in both directions: cone then sudden expansion, and
sudden contraction then conical diffuser, which is close to a Venturi. Finest grid: 2880 x 96.

- The computed centreline velocity is inside the range of the measured data sets at 10 of 15 stations (sudden expansion)
  and 8 of 12 (conical diffuser). Where it is outside, the full tables show by how much:
  [docs/fda_nozzle_re500.md](docs/fda_nozzle_re500.md).
- At the end of the conical-diffuser throat (z = 40 mm) the computed profile differs from the mean of the data sets by
  13.5% of the mean throat velocity. Integrating the measured profiles shows two data sets carrying 15-16% more
  than the nominal flow. Dividing each data set by its own measured flow brings the difference to 0.8%.
  This correction does not help at every station, so both numbers are reported.

## Limits

- Laminar and steady only. The FDA cases at Re >= 2000 need a transitional or turbulence model.
- Sloped walls are staircased on the grid.
- At the sudden contraction (z = 0, conical case) the solution is not grid independent: the centreline goes
  0.337, 0.372, 0.396 m/s over the three grids, and the profile differs from the mean of the data sets by 22%.
- Single phase: no droplets, so this is not yet a scrubber model.

## Build and run

Windows, with the Visual Studio 2022 Build Tools: `.\build.bat`. Elsewhere: `cmake -S . -B build && cmake --build build`.

```
ctest --test-dir build -j 3
mkdir results
build/fda_nozzle sudden 96 results/sudden      # three grids; about 1.5 min on the development PC
build/fda_nozzle conical 96 results/conical
python scripts/compare_fda.py                  # needs numpy and matplotlib
```

## License

Not licensed for reuse yet. All rights reserved while ownership is being settled with the university.
Data in `data/` keep their own terms, see [data/README.md](data/README.md).
