# SeismicResponseFEM-2D

C++17 finite-element code for 2D plane-strain seismic site-response analysis. The implementation includes four-node Q4 elements, selective reduced integration, consistent mass, skyline LDLT factorization, layer-wise Rayleigh damping, compliant/viscous base boundaries, Newmark average-acceleration time integration, acceleration histories and 5% damped pseudo-acceleration response spectra.

## Scope

This snapshot is the **completed 2D site-response verification phase**, not a soil-structure interaction (SSI) solver. The published 2D test configuration has tied lateral degrees of freedom at matching depth, and therefore checks the 2D implementation against a 1D soil-column response. The Run-4 material profile comes from a previous 1D equivalent-linear iteration; the 2D code does not perform a separate equivalent-linear iteration.

## Build

Requirements: C++17 compiler, `make`, and `ar`. The supplied Makefile uses `clang++`; switch `CXX` to `g++` if appropriate. No third-party libraries required.

```sh
make -j4 all
make drv
make stage N=12
```

`make test` runs the available unit and benchmark executables but, by default, excludes the four Stage-13 system/benchmark run executables pending the explicit review flag. Build outputs are created under `output/build/`.

## Input and verification files

* `input/parameters.csv`: soil and numerical parameters used in the verification case.
* `input/client/HEC000_RSN1787_acceleration.csv`: a time-history input record in CSV format.
* `input/reference_1d/`: four CSV datasets used for 1D/2D spectrum and strain checks.

**Known limitation of this archive:** the 1D reference *acceleration histories* `input/client/baseline_history.csv` and `input/client/eql_iter04_history.csv` are not included in the source materials provided. Consequently, the s_01/s_02 tests and full Stage-13 comparison driver cannot be completed from this archive alone. Stage 1–12 tests build and pass in the checked environment.

## Model and methodology notes

The baseline uses 2D plane strain with a Q4 mesh. This is a tied-column verification, not a general unconstrained 2D or 3D SSI benchmark. Mesh, lateral boundary and pile/structure coupling functionality require further development for SSI.

## Data provenance and permissions

Some sample parameters, the earthquake record and reference outputs were supplied from an external engineering verification study. Inclusion in a downloadable archive is **not** confirmation of permission to republish these data. The original data provider's terms and project confidentiality obligations should be checked before publicly releasing them.
