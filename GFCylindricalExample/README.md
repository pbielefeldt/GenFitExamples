# GFCylindricalExample

## Overview

**GFCylindricalExample** demonstrates track fitting with [GenFit2](https://github.com/GenFit/GenFit) on tracks that emerge from a simple **cylindrical target geometry**.

The cylinder is aligned with the **Z axis**, centered at the origin. All lengths are in **centimeters**, momenta in GeV/c (GenFit2 default units); the magnetic field is in **kGauss** (GenFit's `AbsBField` unit, 10 kGauss = 1 T).

## The Cylindrical Geometry

Defined in `cylindrical_geometry.h` by two `constexpr` values:

| Constant               | Value | Meaning                                   |
|------------------------|-------|-------------------------------------------|
| `kCylinderRadius`     | 4 cm  | Radius of the cylinder                    |
| `kCylinderHalfLength` | 8 cm  | Half-length along Z (full length = 16 cm) |

```
x^2 + y^2 <= kCylinderRadius^2
-kCylinderHalfLength <= z <= +kCylinderHalfLength
```

Because both values are `constexpr`, changing the geometry means changing exactly two lines. The header also provides random point samplers used for the emergence vertices: `randomPointOnCylinderSurface(rng)` (uniform on the curved surface) and `randomPointInCylinderVolume(rng)` (uniform in the volume, radius sampled as `R * sqrt(u)`).

## Events and Track Generation

`tracks.h` generates the Monte-Carlo truth. Each of the `kNumEvents` events has **one shared vertex** (uniform in the cylinder volume) and a random number of tracks — 50% 1, 30% 2, 15% 3, 5% 4 (`randomNumTracksPerEvent`) — emerging from that vertex, each with:

- direction uniform in 4π (`randomDirection4Pi`: `cos(θ)` uniform in [-1,1], `φ` uniform in [0,2π)),
- momentum magnitude uniform in [0.5, 2.0] GeV/c,
- charge ±1 (50/50).

An `McTrack` stores the parameters at the vertex (origin, direction, `momMag`, `charge`). The **true trajectory** is not stored: it is obtained by propagating the truth with GenFit's own Runge-Kutta propagator (`makeTruthGenFitTrack`, genfit_tracks.h) — a straight line for B = 0, a helix for B ≠ 0.

**Accepted simplifications** (documented in `tracks.h`, deliberately ignored for this simplified test):

- The target is thought of as illuminated by a beam, but the **beam profile is ignored** — every point in the target volume is equally likely to be the vertex.
- **No weakening/attenuation of the beam** through the target.
- **No material effects of the target** — vacuum everywhere (no scattering or energy loss).
- Uncorrelated random momenta/charges for the tracks of one event are **inherently unphysical** — a simplification of the test setup, not a physics model.

## Hits Along the Tracks

`hits.h` places hits along the true trajectory: starting one random spacing after the vertex, advance the truth GenFit state with `extrapolateBy` by a spacing uniform in `[kHitSpacingMin, kHitSpacingMax] = [0.5, 1.5]` cm until `kTrackLength` (100 cm). Because the hits are placed with the **same propagator and field as the fitter** (the GenFit way, cf. `MeasurementCreator` in GenFit's tests), they lie on the true helix when B ≠ 0. There is no detector geometry — the "detector" fills the target too (documented simplification); a realistic setup would take hit positions from track crossings with detector layers.

## Track Fitting

`fit_tracks.h` / `genfit_tracks.h` fit each track to its hits while the truth stays untouched:

- `makeSmearedMeasurements` turns each hit into a `genfit::SpacepointMeasurement`, smearing every coordinate with Gaussian noise of width `kHitResolution = 0.1 cm` (diagonal covariance `kHitResolution²`).
- The `genfit::Track` (with `genfit::RKTrackRep`) is seeded **from the measurements only**, never from the MC truth: for B = 0 a straight line through the first/last smeared hit; for B ≠ 0 a **three-point helix seed** (first/middle/last hit) whose circle radius gives pT and whose rotation sense gives the charge hypothesis (`helixSeedFromThreeHits`). A loose diagonal `setCovSeed` is big enough not to bias the fit.
- `insertMeasurementsAsPoints` hands the measurements to the track immediately (it takes ownership — no leaks if a later step is skipped), then `fitTrack` runs `genfit::KalmanFitterRefTrack::processTrack`; GenFit exceptions are caught and non-converged fits are counted, not fatal.

The forward exit of each truth track from the finite cylinder is computed analytically for B = 0 (`exitFromCylinder`, tracks.h — GenFit's `extrapolateToCylinder` only sees an infinite cylinder and can return a crossing behind the track) and by stepping the truth GenFit state for B ≠ 0; it is a sanity check that every truth track leaves the target, and the lateral/end-cap split is counted in the summary.

## Read-Out Planes (one per track) and Residuals/Pulls

Each fitted track gets its own `genfit::DetPlane` — through its POCA to the Z (beam) axis, **perpendicular to the fitted track** (`DetPlane(poca, fittedDir)`). Only reconstructed information is used. Note: `extrapolateToLine` puts the state on a plane *containing* the Z axis, so the read-out plane is built explicitly; both the fitted and the truth states are then moved onto it with `extrapolateToPlane`.

`residuals.h` evaluates the residual at that plane in GenFit's 5D plane coordinates (state entries 3/4 = u/v): residual = fitted − truth in u and v; pull = residual / √cov(3,3) or √cov(4,4) from the full `MeasuredStateOnPlane` (never sliced to `StateOnPlane`). This works for straight tracks and helices alike. Expectations: residuals centered at 0 and unskewed; pulls centered at 0 with width 1; p-values (`FitStatus::getPVal()`) flat in [0,1]. A reconstructed track may miss the finite cylinder entirely (with B = 0 checked analytically on the fitted line through the POCA, with B ≠ 0 by stepping the fitted state) — counted as "not crossing", not an error.

## Vertex Fit (per event)

`vertex.h` fits one vertex per event as a weighted least-squares common point of the fitted tracks — each track contributes the 2D constraint of a plane perpendicular to it, with the in-plane covariance `J C Jᵀ` computed via ROOT's `TMatrixDSym::Similarity`. The fit is **iterative** (`fitVertexIterative`): starting from the POCA-to-Z read-out planes, each fitted track is re-anchored at the current vertex estimate with `extrapolateToPoint` and the fit is repeated 3 times — this keeps the vertex unbiased in a magnetic field, where the helix deviates from a straight line away from the vertex. GFRave (the standard tool) is not shipped in the current image, so this is a documented stand-in. For a single track the vertex degenerates to the POCA; vertex pulls are only evaluated for events with ≥ 2 **fitted** tracks. See `docs/multi-track-events.md`.

## Magnetic Field

`kBFieldZKGauss` (run setting in the main file, **default 0**) is wired into `genfit::ConstField(0, 0, kBFieldZKGauss)` in GenFit's kGauss unit. With B = 0 the hits carry no q/p information and the fitted momentum must not be read as physics; with B ≠ 0 the truth becomes a helix, the seed a three-point helix fit, and q/p becomes measurable from the curvature. See `docs/magnetic-field.md`.

## Visualization

`plot_tracks.h` draws the tracks with ROOT and writes `tracks_cylinder.png/.pdf` plus a zoomed view `tracks_cylinder_zoom.png/.pdf` (axis range ±12 cm, set on **both** axes — for a `TMultiGraph`, X via `GetXaxis()->SetLimits`, Y via `SetMinimum`/`SetMaximum`):

- up to 25 tracks (of all generated ones — with thousands the picture is unreadable and slow), each as a single `TGraph` polyline through its sampled true trajectory (straight for B = 0, curved for B ≠ 0), cut off after `kTrackLength = 100 cm`, hits as dots in the track's color;
- the cylinder as a gray wireframe (two rims + longitudinal lines);
- a manual orthographic 3D → 2D projection (ROOT's native 3D is unreliable in batch mode / containers), drawn as 2D `TGraph`s in a `TMultiGraph` that owns them.

## Findings at a Glance

Measured with `kNumEvents = 2000` (3449 tracks) in the `docker.io/pbielefeldt/genfit:02-03-00-2` image, B = 0:

- 3449/3449 fits converge; 2/3449 fitted tracks do not cross the cylinder (same definition as in a field: trajectory passes through the finite cylinder in either direction; handled gracefully); 624/3449 truth tracks exit through an end cap.
- p-value mean 0.492 at B = 0 is **not** a sign of a flat distribution: without a field q/p is unconstrained, so χ² has 2N−4 real dof while GenFit reports NDF = 2N−5 (see CONTRIBUTING.md). At 15 kGauss the p-value mean is 0.505, as expected.
- Residual U/V: means −1.4e-5 ± 3.4e-4 / +5.1e-5 ± 3.5e-4 cm, RMS ≈ 0.020 cm — centered at 0 within errors (the earlier 200-event pull-V mean of 0.12 ± 0.05 was a statistical fluctuation; at 2000 events it is 0.003 ± 0.017).
- Pull U/V: means 0.001 ± 0.017 / 0.003 ± 0.017, RMS 0.99 / 1.01 — width ≈ 1, so the fitted covariances are consistent.
- p-value mean 0.492 (≈ 0.5, flat).
- Vertex: 2000 iterative vertex fits (each fitted track re-anchored at the current vertex estimate, 3 iterations); vertex pull RMS (x/y/z) = 1.00 / 1.03 / 0.99 over 982 multi-track events (see docs).

With B = 15 kGauss (1.5 T) the truth is a helix and the three-point helix seed is used: 3449/3449 fits converge, pull RMS 1.00 / 1.01, p-value mean 0.505, residual means ≈ 0 — the fit is fully consistent in the field, and the iterative vertex fit keeps the vertex pulls at 1.00 / 1.03 / 0.99 as well (see `docs/magnetic-field.md`).

## Documentation

The `docs/` directory documents the individual decisions and outcomes:

- `docs/track-seed.md` — measurement-only seeding; straight-line vs three-point helix seed.
- `docs/readout-plane.md` — per-track read-out plane at the fitted POCA; extrapolateToLine vs extrapolateToPlane; the no-crossing case.
- `docs/magnetic-field.md` — kGauss units, helix truth/hits/seed, B = 0 vs B = 1.5 T comparison.
- `docs/multi-track-events.md` — shared-vertex events and the (stand-in) vertex fit.
- `docs/residuals-and-pulls.md` — residual/pull/p-value definitions, expectations, measured results.

## Building

### Prerequisites

- **CMake** (3.10+), **C++17 compiler**, **ROOT 6** and **GenFit2**

Easiest via the container image:

```sh
podman run --rm -v "$(pwd):/work" -w /work/GFCylindricalExample \
    docker.io/pbielefeldt/genfit:02-03-00-2 bash
```

Inside the image, `GENFIT` and `GENFIT_INCDIR` are already set. On a manual installation, export them yourself and add `GENFIT` to `LD_LIBRARY_PATH`.

### Build steps

```sh
cd GFCylindricalExample
mkdir build && cd build
cmake ..
cmake --build .
```

## Running the Example

```sh
LD_LIBRARY_PATH=$GENFIT:$LD_LIBRARY_PATH ./GFCylindricalExample [--events N] [--bfield KGAUSS]
```

`--events N` sets the number of events (default 2000), `--bfield` the uniform Z field in kGauss (default 0). The CTest suite runs small samples with and without a field.

The program prints one summary line per event (tracks, converged fits, vertex residual/pulls) and a final summary with residual/pull/p-value statistics. It verifies that every vertex lies inside the cylinder, every hit lies on the truth trajectory, every truth track exits the cylinder, and (for B = 0) that GenFit's extrapolation agrees with the analytic seed-line exit point. Finally it writes `tracks_cylinder.png/.pdf`, `tracks_cylinder_zoom.png/.pdf`, `residuals.png/.pdf`, `pulls.png/.pdf` and `vertex_pulls.png/.pdf` (all gitignored).
