# Conventions for the examples in this repository

These conventions are shared by all examples (`GFResidualExample`,
`GFDetPlaneExample`, `GFCylindricalExample`) so that the code reads the same
way everywhere. See each example's README for what it demonstrates.

## Units

GenFit2 default units are used everywhere: lengths in **cm**, momenta in
**GeV/c**. The one exception is the magnetic field: GenFit's `AbsBField`
interface works in **kGauss** (10 kGauss = 1 Tesla) — field values are always
passed in kGauss and the unit is stated at every use.

## Build system

- CMake ≥ 3.10, C++17, modern `target_*` commands and `ROOT::` imported
  targets (no `include(${ROOT_USE_FILE})` / `include_directories`).
- GenFit2 is found through the shared `cmake/FindGenFit.cmake` module via the
  `GENFIT` / `GENFIT_INCDIR` environment variables (set inside the
  `docker.io/pbielefeldt/genfit:*` images), providing `genfit::genfit2`.
- Every example builds standalone (`cmake <example dir>`) and as part of the
  top-level project; `ctest` at the top level runs each example as a test.
- Compile with `-Wall -Wextra` and keep the build warning-free.

## Random numbers

Use ROOT's `TRandom3` with a **fixed seed** (never 0, which seeds randomly) so
runs are reproducible. Keep separate engines for truth generation and
measurement smearing, so changing the smearing does not change the generated
events. `TRandom3` (not `std::mt19937`) is the standard here: this is a
GenFit/ROOT example suite, and the C++ standard distributions give different
numbers per standard library implementation, which would undermine the quoted
measurements.

## GenFit usage

- Wrap every GenFit extrapolation/fit in `try { ... } catch
  (genfit::Exception&)`; a failed track is counted or skipped, never fatal.
- Keep the full `genfit::MeasuredStateOnPlane` after a fit — slicing to
  `StateOnPlane` drops the covariance needed for pulls.
- Plane coordinates are the 5D state entries 3 (u) and 4 (v), with variances
  `getCov()(3,3)` / `(4,4)` — this is the GenFit-native form of projecting
  the 6D position covariance onto plane axes.
- Initialise `FieldManager` and `MaterialEffects` (vacuum `TGeoManager` world
  + `CloseGeometry()` + `setNoEffects(true)` when material is ignored) before
  any propagation.
- Build `genfit::Track` objects on the heap / in containers; `genfit::Track`
  has no move constructor, so avoid copying it.

## Statistics and tests

- Validate fits with **pulls** (residual / σ_fit, centered at 0, width 1) and
  **p-values**, not only residual widths.
- Expected caveat at B = 0: GenFit reports NDF = 2N − 5, but without a field
  q/p is unconstrained, so χ² really has 2N − 4 degrees of freedom and the
  p-value distribution is *not* flat (its mean sits below 0.5). State this
  wherever p-values are shown.
- Histograms: set the range wider than the acceptance cut and print
  under/overflow counts — `GetRMS()` ignores out-of-range entries.

## Documentation

- Every simplification (no beam profile, no material, uncorrelated momenta,
  ...) is stated in a code comment at the point where it is made.
- Measured numbers quoted in READMEs/docs come from an actual run in the
  stated container image; say which one.
