# Minimal Track Resolution Example

## Overview

This is a **minimal** example demonstrating track simulation and reconstruction with a single track and fixed number of hits, leveraging GenFit's built-in capabilities as much as possible.

## Key Features

- **Single track** with fixed number of hits (20)
- **Cylindrical geometry**: tracks originate from origin in random directions
- **GenFit's built-in POCA calculation**: Uses `extrapolateToPoint()` for Point of Closest Approach
- **Automatic covariance propagation**: GenFit handles the Jacobian and covariance propagation
- **Minimal manual math**: Only the final DCA uncertainty calculation is done manually

## How It Works

### Track Generation
1. Generate random direction vector (uniform on unit sphere)
2. Generate N hits along the track at random radii
3. Smear each hit with Gaussian errors

### Track Reconstruction
1. Create `RKTrackRep` with muon mass
2. Add `SpacepointMeasurement` for each hit
3. Set seed state (position + direction)
4. Run `KalmanFitterRefTrack`

### POCA Calculation
This is where we leverage GenFit's built-in math:

```cpp
// Get fitted state
auto state = track.getFittedState(0);

// Extrapolate to POCA at origin
// GenFit automatically:
// - Finds the point of closest approach to (0,0,0)
// - Propagates the state to that point
// - Calculates the Jacobian
// - Propagates the covariance matrix
TVector3 origin(0, 0, 0);
rep->extrapolateToPoint(state, origin, false, true);

// Get position and covariance at POCA
TVector3 pocaPos = rep->getPos(state);
TMatrixDSym cov6D = rep->get6DCov(state);
```

The `calcJacobianNoise = true` parameter ensures covariance propagation is performed.

### DCA Calculation
The only manual calculation is the Distance of Closest Approach and its uncertainty:

```cpp
// DCA is simply the magnitude of the POCA position
double dcaR = pocaPos.Mag();

// Uncertainty on DCA using error propagation
// sigma_R^2 = r^T * Cov * r / R^2
double sigmaR = sqrt(
    (pocaPos.X() * pocaPos.X() * posCov(0, 0) +
     pocaPos.Y() * pocaPos.Y() * posCov(1, 1) +
     pocaPos.Z() * pocaPos.Z() * posCov(2, 2) +
     2.0 * pocaPos.X() * pocaPos.Y() * posCov(0, 1) +
     2.0 * pocaPos.X() * pocaPos.Z() * posCov(0, 2) +
     2.0 * pocaPos.Y() * pocaPos.Z() * posCov(1, 2)) / (dcaR * dcaR)
);
```

## What GenFit Provides

✅ **Track extrapolation to POCA**: `extrapolateToPoint()`
✅ **Covariance propagation**: Automatic with `calcJacobianNoise = true`
✅ **Position at POCA**: `getPos(state)`
✅ **Covariance at POCA**: `get6DCov(state)`
✅ **Track fitting**: `KalmanFitterRefTrack`
✅ **State management**: `StateOnPlane`

## What We Calculate Manually

⚠️ **DCA uncertainty**: Error propagation from position covariance (unavoidable)

## Building

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make MinimalTrackResolution
```

## Running

```bash
./MinimalTrackResolution
```

## Output

- Console: Summary with DCA resolution and pull distribution parameters
- `minimal_dca.png/pdf`: DCA and pull distributions
- `minimal_track_resolution.root`: ROOT file with all histograms

## Expected Results

With default configuration (20 hits, 0.5 cm smearing):
- DCA resolution ≈ 0.5 / √20 ≈ 0.11 cm
- Pull distribution: mean ≈ 0, sigma ≈ 1
- Chi2/NDF ≈ 1

## Configuration

Edit the constants at the top of `minimal_track_resolution.cpp`:
- `N_HITS`: Number of hits per track
- `N_EVENTS`: Number of events
- `SMEAR`: Measurement error (cm)
- `PARTICLE_MASS`: Particle mass (GeV/c²)

## Comparison to Full Example

This minimal version:
- ✅ Uses GenFit's `extrapolateToPoint()` instead of manual POCA calculation
- ✅ Lets GenFit handle covariance propagation (Jacobian)
- ✅ Single track only (no vertex fitting needed)
- ✅ Fixed number of hits (no Poisson variation)
- ❌ No multi-track vertex reconstruction
- ❌ No configurable parameters in separate header

The full `track_resolution_example.cpp` includes:
- Multi-track events (1-15 tracks)
- Variable number of hits per track
- Manual POCA calculation (for educational purposes)
- Vertex fitting from multiple tracks
- More comprehensive histogramming
