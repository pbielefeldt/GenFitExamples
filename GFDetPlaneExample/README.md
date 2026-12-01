# GFDetPlaneExample

## Overview

**GFDetPlaneExample** demonstrates the lab **X/Y/Z** ↔ plane **U/V/W** coordinate conventions of [`genfit::DetPlane`](https://github.com/GenFit/GenFit/blob/master/core/include/DetPlane.h), and compares the two common read-out plane choices with a real GenFit fit.

A `DetPlane` is parameterized by an origin `O` and two plane-spanning unit vectors `U` and `V` (normal `W = U × V`). This is the natural local coordinate system for tracking detectors *without* fixed readout planes — e.g. time projection chambers (TPCs) — where one typically uses either a **fixed reference plane** (e.g. the x–z plane) or a **per-track plane at the point of closest approach (POCA)** to the beam axis.

Key semantics (verified against the actual GenFit2 library, no re-implementation):

- `LabToPlane(p) = ((p−O)·U, (p−O)·V)` — plane coords of a **lab** point; `toLab(u,v) = O + u·U + v·V`.
- `StateOnPlane::getPos()` returns **lab** X/Y/Z; the plane coordinates of the 5D RK state `(q/p, u', v', u, v)` are `state[3]`, `state[4]`, with variances `cov(3,3)`, `cov(4,4)`.
- The common pitfall: since `getPos()` returns lab coordinates, feeding its components into `toLab()` as if they were plane coordinates mixes up the frames and yields wrong lab points.

The program contains:

1. **Semantics snippet** — the checks above on a tilted plane.
2. **End-to-end fit** — `N_RUNS` random straight MC tracks with smeared spacepoint hits are fitted with GenFit (`RKTrackRep` + `KalmanFitterRefTrack`, seeded from the first/last *smeared* hit — measurements only, never the truth), and the residual/pull against the truth is evaluated at the read-out plane in **both plane modes**:
   - fixed plane: `DetPlane((0,0,0), (1,0,0), (0,0,1))` (the x–z plane),
   - per-track: `extrapolateToLine(state, z axis)` to the POCA, then `DetPlane(POCA, fittedDir)` — note `extrapolateToLine` itself leaves the state on a plane *containing* the z axis, so the POCA plane is built explicitly with the fitted direction as normal.
   
   Residual/pull use the 5D plane state (`state[3]/[4]`, `cov(3,3)/cov(4,4)`); the truth intersection comes from `straightLineToPlane`. Checks: residuals centered at 0, pull means ≈ 0, pull RMS ≈ 1, no failed fits.
   
   **Incidence-angle cut:** tracks with |truthDir · planeNormal| < 0.3 (`kMinCosIncidence`) are skipped. Only the fixed-plane mode is affected (the POCA plane is perpendicular to the track by construction). The cut is a real physics effect, not a fudge: a track nearly parallel to a fixed read-out plane must be extrapolated over a very long lever arm to reach that plane, so its residual there is dominated by the lever arm rather than by the fit — while its *pull* stays at width 1, because the fitted covariance correctly includes the same lever arm. Any detector that evaluates residuals on fixed planes far from the track sees these tails; the under/overflow counts are printed so they cannot hide.

The pure `DetPlane` algebra round-trips (`toLab`/`LabToPlane` identities, the reaction-point extraction, the fixed-plane u=x/v=z equivalence, `straightLineToPlane` vs. the manual formula) are **candidate GenFit unit tests** — they re-test GenFit's own implementation and live in `detplane_unit_tests.cpp`, built as `GFDetPlaneUnitTests` but not part of this example's checks.

Measured in the `docker.io/pbielefeldt/genfit:02-03-00-2` image (2000 tracks per mode, `SMEAR = 0.05 cm`, 15 hits/track): 0 failed fits; fixed plane (after the |dir·n| ≥ 0.3 cut, 1511/2000 tracks kept, 0 under/overflow): residual RMS 0.040/0.040 cm, pull RMS 1.002/1.003; POCA plane (cut is a no-op there): residual RMS 0.028 cm, pull RMS 1.01/1.02. The plane-mode comparison stands: the fixed plane sits far from the track, so the residual RMS there (0.040 cm) is larger than at the per-track POCA (0.028 cm) even after the incidence cut — and without the cut the fixed-plane residuals had ~2.5 % tail beyond ±0.5 cm from near-parallel tracks, which is why the cut is needed for the mean/RMS checks to be meaningful.

## Building

### Prerequisites

- **ROOT 6**, **GenFit2**, **CMake ≥ 3.10**, a **C++17 compiler**

Easiest via the container image:

```sh
podman run --rm -v "$(pwd):/work" -w /work/GFDetPlaneExample \
    docker.io/pbielefeldt/genfit:02-03-00-2 bash
```

or set the environment variables yourself (already set inside the images):

```sh
export GENFIT=/path/to/genfit/lib/
export GENFIT_INCDIR=${GENFIT}/../include/
export LD_LIBRARY_PATH=${GENFIT}:${LD_LIBRARY_PATH}
```

### Build

Standalone:

```sh
cd GFDetPlaneExample
mkdir build && cd build
cmake ..
cmake --build .
```

or from the repository top level (`cmake .. && cmake --build . && ctest` builds and tests all examples).

## Running

```sh
LD_LIBRARY_PATH=$GENFIT:$LD_LIBRARY_PATH ./GFDetPlaneExample        # the example (CTest runs this)
LD_LIBRARY_PATH=$GENFIT:$LD_LIBRARY_PATH ./GFDetPlaneUnitTests      # the candidate unit tests
```

Exit code `0` means all checks passed (`ALL TESTS PASSED`); non-zero lists the failed checks.

## References

- C. Höppner, S. Neubert, B. Ketzer, S. Paul, J. Rauch et al., *"A Novel Generic Framework for Track Fitting in Complex Detector Systems"*, Nucl. Instrum. Meth. A **620** (2010) 518–525 — https://doi.org/10.1016/j.nima.2010.03.136
- GenFit2: https://github.com/GenFit/GenFit
