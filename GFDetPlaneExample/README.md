# GFDetPlaneExample

## Overview

**GFDetPlaneExample** is a test/verification program for the extraction of lab **X/Y/Z** coordinates from the **U/V/W** coordinate system of [`genfit::DetPlane`](https://github.com/GenFit/GenFit/blob/master/core/include/DetPlane.h).

A `DetPlane` is parameterized by an origin `O` and two plane-spanning unit vectors `U` and `V` (normal `W = U × V`). This is the natural local coordinate system for tracking detectors *without* fixed readout planes — e.g. time projection chambers (TPCs) — where one typically uses either a **fixed reference plane** (e.g. the x–z plane) or a **per-track plane at the point of closest approach (POCA)** to the beam axis. Converting between the plane frame (U/V/W) and the lab frame (X/Y/Z) is a standard operation when evaluating track fits on such planes (residuals, pulls, vertex/reaction-point estimates), and easy to get subtly wrong — see below.

The program verifies, against the actual GenFit2 library (no re-implementation):

1. **T1 — round trips**: `toLab(LabToPlane(p))` is the projection of a lab point `p` onto the plane; `LabToPlane(toLab(x)) = x` for plane coordinates `x`.
2. **T2 — state semantics**: `StateOnPlane::getPos()` returns **lab** X/Y/Z (`state7[0..2] = O + u·U + v·V` in `RKTrackRep::getState7`), while the plane coordinates of the 5D RK state are `state[3]`, `state[4]`.
3. **T3 — lab-point extraction**: for a lab point `p` on the plane, `toLab((p − O)·U, (p − O)·V) = p` exactly, in both reference-plane modes. For contrast, the incorrect variant `toLab(p.Z(), p.Y())` — which feeds lab-frame components into `toLab()` as if they were plane coordinates, a mix-up that is easy to make precisely because `getPos()` returns lab coordinates — deviates by tens of cm.
4. **T4 — fixed-plane equivalence**: on the fixed x–z plane, `u = x`, `v = z` (so `state[3]/[4]` coincide with lab x/z there).
5. **T5 — MC truth**: `straightLineToPlane(start, dir)` agrees with the standard manual straight-line/plane intersection formula, and the `(truePos − O)·U/V` extraction equals the library plane coordinates.
6. **T6 — end-to-end**: 1000 random straight "MC" tracks are simulated in lab X/Y/Z; a smeared seed state is extrapolated by GenFit in U/V/W onto the reference plane (fixed x–z plane, or per-track POCA plane via `extrapolateToLine` to the beam axis), forming a `StateOnPlane`. The evaluation chain is then checked per track: `getPos()` vs. `state[3]/[4]` vs. `(getPos()−O)·U/V`, lab-point round trip, MC intersection vs. `straightLineToPlane`, the residual as a lab X/Y/Z vector projected on U/V, and pulls from the 6D covariance position block. Statistically, residuals are centered at 0 and pulls are consistent with N(0,1).

## Building

### Prerequisites

- **ROOT 6**
- **GenFit2** installed, with environment variables set, e.g. via the install's `env.sh`:

  ```sh
  . /path/to/genfit/env.sh     # sets GENFIT, GENFIT_INCDIR, LD_LIBRARY_PATH
  ```

### Build

```sh
cd GFDetPlaneExample
mkdir build && cd build
cmake ..
cmake --build .
```

## Running

```sh
./GFDetPlaneExample
```

The program runs all tests and prints one line per test plus a summary. Exit code `0` means all checks passed (`ALL TESTS PASSED`); a non-zero exit code lists the failed checks.

## References

- C. Höppner, S. Neubert, B. Ketzer, S. Paul, J. Rauch et al., *"A Novel Generic Framework for Track Fitting in Complex Detector Systems"*, Nucl. Instrum. Meth. A **620** (2010) 518–525 — https://doi.org/10.1016/j.nima.2010.03.136
- L. Fabbietti et al., *"The PANDA GEM-based TPC Prototype"*, Nucl. Instrum. Meth. A **628** (2011) 204–208 — https://doi.org/10.1016/j.nima.2010.06.317 (arXiv: https://arxiv.org/abs/1004.4079)
- M. Berger et al., *"A large ungated TPC with GEM amplification"*, Nucl. Instrum. Meth. A **869** (2017) 180–204 — https://doi.org/10.1016/j.nima.2017.05.027
- B. Ketzer, *"A Time Projection Chamber for High-Rate Experiments: Towards an Upgrade of the ALICE TPC"*, Nucl. Instrum. Meth. A **732** (2013) 237–240 — https://doi.org/10.1016/j.nima.2013.08.027
- F. V. Böhmer, *PhD thesis, Technical University of Munich (2015)*, "Development of a GEM-based TPC for the Measurement of In-Medium Signatures in Kaon Momenta in a Combined Setup at FOPI" — https://mediatum.ub.tum.de/1254368
- GenFit2: https://github.com/GenFit/GenFit
