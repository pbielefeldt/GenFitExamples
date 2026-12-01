# GFCylindricalExample

## Overview

**GFCylindricalExample** will demonstrate track fitting with [GenFit2](https://github.com/GenFit/GenFit) on tracks that emerge from a simple **cylindrical geometry**.

The first step (implemented here) defines that geometry: a cylinder aligned with the **Z axis**, centered at the origin, with a fixed radius and half-length. All lengths are in **centimeters**.

## The Cylindrical Geometry

The geometry is defined in `cylindrical_geometry.h` by two `constexpr` values:

| Constant               | Value | Meaning                                   |
|------------------------|-------|-------------------------------------------|
| `kCylinderRadius`     | 4 cm  | Radius of the cylinder                    |
| `kCylinderHalfLength` | 8 cm  | Half-length along Z (full length = 16 cm) |

The cylinder is aligned with the Z axis and centered at the origin:

```
x^2 + y^2 <= kCylinderRadius^2
-kCylinderHalfLength <= z <= +kCylinderHalfLength
```

Because both values are `constexpr`, they are compile-time constants: changing the geometry means changing exactly two lines, and the compiler can optimize everything that depends on them.

The header also provides two small helper functions that draw random emergence points (where tracks start), using a caller-provided `std::mt19937` random engine:

- `randomPointOnCylinderSurface(rng)` — uniform point on the curved surface (fixed radius, random angle `phi` and random `z`).
- `randomPointInCylinderVolume(rng)` — uniform point inside the volume (radius sampled as `R * sqrt(u)` so the density is uniform over the cross section).

## Track Generation

The geometry is used to generate straight-line tracks in `tracks.h`:

- **Origin (emergence point):** uniform inside the cylinder volume via `randomPointInCylinderVolume(rng)`.
- **Direction:** uniform in 4π (isotropic) via `randomDirection4Pi(rng)`, implemented by sampling `cos(θ)` uniformly in `[-1, 1]` and `φ` uniformly in `[0, 2π)`.
- `randomTrackInCylinder(rng)` combines both into an `McTrack` (origin + unit direction).
- **Multiplicity:** each of the `kNumEvents = 25` events gets a random number of tracks via `randomNumTracksPerEvent(rng)` — 50% 1 track, 30% 2, 15% 3, 5% 4.

**Accepted simplifications** (documented in `tracks.h`, deliberately ignored for this simplified test):

- The target is thought of as illuminated by a beam, but the **beam profile is ignored** — every point in the target volume is equally likely to be an emergence point.
- **No weakening/attenuation of the beam** while passing through the target.
- **No material effects of the target** — tracks are ideal straight lines (no scattering or energy loss).

## Using GenFit2

Each generated track is converted into a GenFit2 track in `genfit_tracks.h`:

- `makeGenFitTrack(t)` builds a `genfit::Track` with a `genfit::RKTrackRep` (charged-pion hypothesis, 1 GeV/c — without field and material this choice has no effect on the propagation) from the origin and direction of our `McTrack`, plus a rough diagonal covariance seed (`setCovSeed`) that the fitter will need later.
- The forward exit point from the **finite** cylinder is computed analytically in `exitFromCylinder` (tracks.h): the smallest positive path length among the crossing with the lateral surface and the crossings with the two flat ends. This is necessary because GenFit's `extrapolateToCylinder` only sees an *infinite* cylinder and returns the nearest crossing, which can lie behind the track.
- The analytic exit point is cross-checked with GenFit: the state is seeded with `setPosMom` (which creates a `DetPlane` at the origin with the momentum as normal), then extrapolated with `extrapolateToPlane` to a reference `DetPlane` at the exit point, inside a `try/catch (genfit::Exception&)` so a failed extrapolation skips the track instead of terminating the program. The program verifies that GenFit lands on the analytic exit point, and that the exit lies on the lateral surface (r = R, |z| ≤ L) or on an end cap (|z| = L, r ≤ R).
- A zero `genfit::ConstField` keeps tracks straight. GenFit's material interface is initialised with a trivial vacuum `TGeoManager` world and `MaterialEffects::setNoEffects(true)` is set, matching the ignored material effects of the target.
- Our own truth-level classes are named `McTrack` / `McPoint3D` to distinguish them from `genfit::Track` / `TVector3`.

## Hits Along the Tracks

`hits.h` places hits along each track: starting at the emergence point, the spacing to the next hit is drawn uniformly from `[kHitSpacingMin, kHitSpacingMax] = [0.5, 1.5]` cm, until `kTrackLength` (100 cm) is reached. For this simple example there is no detector geometry — the hits are just spaced points on the straight track (a realistic setup would take hit positions from track crossings with detector layers). Each `McHit` stores the position and the path length from the origin.

## Track Fitting

`fit_tracks.h` fits each track to its hits while the Monte-Carlo truth stays untouched:

- `makeSmearedMeasurement(hit, hitId, rng)` turns a hit into a `genfit::SpacepointMeasurement` (3D), smearing each coordinate with Gaussian noise of width `kHitResolution = 0.1 cm`; the covariance is diagonal with `kHitResolution²`.
- `fitTrackToHits(track, hits, rng)` adds all hits to the `genfit::Track` as `TrackPoint`s (`insertPoint`) and fits with `genfit::KalmanFitterRefTrack` (`processTrack`) using the Runge-Kutta track rep. GenFit exceptions are caught and a non-converged fit is reported, not fatal.
- After the fit, the fitted state is extrapolated back to a plane at the true origin and compared with the truth: the program prints χ²/ndf, the position difference at the origin, and the direction difference, plus a summary of how many fits converged. With ~100 hits of 0.1 cm resolution one expects χ²/ndf ≈ 1, |dPos| of a few 0.01 cm, and direction differences of a few 0.01°.

## Read-Out Planes (one per track)

Each fitted track gets its own `genfit::DetPlane`, perpendicular to the fitted track at its point of closest approach (POCA) to the Z (beam) axis — the usual perigee convention. Only reconstructed information is used: `rep->extrapolateToLine(state, origin, zAxis)` moves the fitted state to the POCA and places it on a plane perpendicular to the track there, and `state.getPlane()` is the read-out plane.

A reconstructed track carries an uncertainty, so its central line may not cross the finite cylinder at all (e.g. a nearly tangent track whose fitted POCA lies slightly outside). This is handled gracefully: the fitted line is tested with `exitFromCylinder`, a negative path length is reported as "does NOT cross the cylinder" (counted in the summary), and failed extrapolations are caught as `genfit::Exception` — neither aborts the program.

## Residual and Pull Test

`residuals.h` defines the residual at the per-track read-out plane: the fitted position at the plane minus the truth line's intersection with the same plane, projected onto the plane's U and V axes (two 1D residuals per track). Reasoning, documented in the header: the hit smearing is symmetric Gaussian noise and the fit is unbiased, so both residual distributions should be centered at 0 and not skewed. Residuals alone do not validate the covariance, so the **pull** (residual / fitted position uncertainty projected onto the same axis, from the full `MeasuredStateOnPlane` covariance) is histogrammed too — it should be centered at 0 with width 1 — and the fit p-value (`FitStatus::getPVal()`, flat in [0,1], mean ≈ 0.5) is printed.

With `kNumEvents = 200` (a run setting in main, chosen for statistics) the program writes `residuals.png/.pdf` and `pulls.png/.pdf` (gitignored) and prints mean/RMS. Verified: 325 tracks, all fits converge, residual means ≈ 0, RMS ≈ 0.02–0.05 cm; pull RMS ≈ 0.95–0.96; p-value mean ≈ 0.48; 12 fitted tracks do not cross the cylinder (handled gracefully).

## Fit Seed, Magnetic Field, and Random Engines

- The fit is seeded **from the measurements only**, never from the MC truth (a truth-seeded test cannot show seeding/convergence problems): `makeSmearedMeasurements` smears the hits (`kHitResolution = 0.1 cm` Gaussian per coordinate), and `makeGenFitTrackFromHits` seeds a straight line through the first and last smeared hit with a loose diagonal covariance seed.
- `kBFieldZ` (run setting in main, **default 0 T**) sets a uniform field along Z via `genfit::ConstField`. Set it non-zero to test the effect on residuals/pulls; note the MC truth is straight lines, so with B ≠ 0 the truth is no longer exact and the exit cross-check is skipped. With B = 0 the hits carry no q/p information and the fitted momentum must not be read as physics. Measured: B = 0 → pull RMS 1.006/1.003, pVal mean 0.498; B = 1.5 T → 325/325 converge, pull RMS 1.005/1.003, pVal mean 0.512, residual U RMS grows 0.021 → 0.032 cm as expected.
- Two separate `std::mt19937` engines: one for truth generation, one for hit smearing, so changing the smearing does not change the generated tracks.

## Visualization

`plot_tracks.h` draws the 25 tracks with ROOT and writes `tracks_cylinder.png` / `tracks_cylinder.pdf`, plus a zoomed view `tracks_cylinder_zoom.png` / `tracks_cylinder_zoom.pdf` (axis range ±12 cm) of the target region:

- Every track is a straight segment from its emergence point, cut off after `kTrackLength = 100 cm`, with its hits drawn as small dots in the track's color.
- The cylinder is drawn as a gray wireframe (two rims + longitudinal lines).
- ROOT's native 3D rendering is unreliable in batch mode (e.g. inside a container), so a simple orthographic 3D → 2D projection (`projectTo2D`, view angles `kViewTheta`/`kViewPhi`) is done manually and everything is drawn as 2D `TGraph` lines in a `TMultiGraph`.

## Findings at a Glance

Measured with 200 events (325 tracks) in the `docker.io/pbielefeldt/genfit:02-03-00-2` image, B = 0:

- 360/360 fits converge; 12/360 fitted tracks do not cross the cylinder (handled gracefully, not an error).
- Residuals at the read-out planes: means ≈ 0, RMS ≈ 0.02 cm — centered and unskewed as expected.
- Pulls: RMS 1.04 / 0.99 — width ≈ 1, so the fitted covariances are consistent.
- p-value mean 0.482 (≈ 0.5, flat).
- Shared-vertex events: 200 vertex fits, vertex pull RMS (x/y/z) = 0.96 / 1.02 / 1.03 over 98 multi-track events — consistent with width 1 (simple straight-line vertex fit; GFRave is not shipped in the current image, see docs/multi-track-events.md).
- With B = 1.5 T: still 325/325 converge, pull RMS 1.005/1.003, p-value mean 0.512; residual U RMS grows to 0.032 cm because the straight-line MC truth is no longer exact in a field.

## Documentation

The `docs/` directory documents the individual decisions and outcomes:

- `docs/track-seed.md` — why the fit is seeded from the first/last smeared hit, not from the MC truth.
- `docs/readout-plane.md` — per-track read-out plane at the fitted POCA; the no-crossing case; read-out plane for future shared-vertex multi-track events.
- `docs/magnetic-field.md` — `kBFieldZ` (default 0), caveats, and the B = 0 vs B = 1.5 T comparison.
- `docs/multi-track-events.md` — current independent-track events; planned shared-vertex events with GFRave (incl. the uncorrelated-momenta caveat).
- `docs/residuals-and-pulls.md` — residual/pull/p-value definitions, expectations, and measured results.

## Building

### Prerequisites

- **CMake** (version 3.10+)
- **C++17 compiler** (GCC or Clang)
- **ROOT 6** and **GenFit2**

The easiest way to get a matching ROOT + GenFit2 environment is the container image:

```sh
podman run --rm -v "$(pwd):/work" -w /work/GFCylindricalExample \
    localhost/pbielefeldt/genfit:02-03-00 bash
```

Inside the image, `GENFIT` and `GENFIT_INCDIR` are already set (to `/opt/genfit/lib` and `/opt/genfit/include`). On a manual installation, export them yourself, e.g.:

```sh
export GENFIT=/path/to/genfit/lib/
export GENFIT_INCDIR=${GENFIT}/../include/
export LD_LIBRARY_PATH=${GENFIT}:${LD_LIBRARY_PATH}
```

### Build steps

```sh
cd GFCylindricalExample
mkdir build && cd build
cmake ..
cmake --build .
```

## Running the Example

```sh
LD_LIBRARY_PATH=$GENFIT:$LD_LIBRARY_PATH ./GFCylindricalExample
```

The program prints the geometry constants and, for each of the 200 events, the number of tracks and, per track, the origin, direction, number of hits, the forward exit point from the cylinder (lateral surface or end cap) with its path length in cm, the read-out plane, and the fit result (χ²/ndf, position and direction difference to the truth at the origin), plus a summary of total tracks, converged fits, and residual statistics. It verifies that every origin lies inside the cylinder, every direction is a unit vector, every hit lies on its track, every exit point lies on the cylinder surface, and that GenFit's extrapolation agrees with the analytic exit point. Finally it writes the visualizations `tracks_cylinder.png` / `tracks_cylinder.pdf`, the zoomed `tracks_cylinder_zoom.png` / `tracks_cylinder_zoom.pdf`, and the residual histograms `residuals.png` / `residuals.pdf` (all gitignored).
