# Track Resolution Example - Coarse Plan

## Overview

This example will simulate tracks in a cylindrical geometry, generate hits with configurable errors, reconstruct tracks using GenFit, and compare single-track POCA (Point of Closest Approach) versus multi-track vertex reconstruction against Monte-Carlo truth.

## Physics and Mathematics Background

### Cylindrical Geometry
- Tracks originate from center (0,0,0) in random directions
- Detector is conceptualized as cylindrical layers around the beam axis
- Hits are generated along track trajectories at random radii

### Point of Closest Approach (POCA)
For a track parameterized as **r(t) = r₀ + t·d** where d is the direction vector:
- POCA to origin: minimize ||r(t)||²
- Solution: t_min = -(r₀·d) / (d·d) = -(r₀·d) for unit direction
- POCA position: r_POCA = r₀ + t_min·d
- Distance of closest approach (DCA): ||r_POCA||

For multiple tracks, the vertex is the point that minimizes the sum of squared distances to all tracks.

### Multi-Track Vertex Reconstruction
Given N tracks with POCA positions r_i and covariances C_i:
- Vertex position v minimizes: Σ (v - r_i)ᵀ C_i⁻¹ (v - r_i)
- Solution: v = (Σ C_i⁻¹)⁻¹ (Σ C_i⁻¹ r_i)
- Vertex covariance: V = (Σ C_i⁻¹)⁻¹

## Configuration Parameters

```
// Track generation
N_TRACKS_MIN = 1      // Minimum number of tracks per event
N_TRACKS_MAX = 15     // Maximum number of tracks per event
N_EVENTS = 500        // Number of events to simulate

// Hit generation
N_HITS_MEAN = 20      // Average number of hits per track
HIT_SPACING_MIN = 5   // Minimum distance between hits (cm)
HIT_SPACING_MAX = 15  // Maximum distance between hits (cm)
R_MIN = 10            // Minimum radius for hits (cm)
R_MAX = 100           // Maximum radius for hits (cm)

// Measurement errors (configurable per coordinate)
SMEAR_X = 0.5         // Gaussian sigma for x measurements (cm)
SMEAR_Y = 0.5         // Gaussian sigma for y measurements (cm)
SMEAR_Z = 0.5         // Gaussian sigma for z measurements (cm)

// Particle type
PARTICLE_MASS = 0.105658  // Muon mass (GeV/c²) - configurable
PARTICLE_P = 10.0     // Momentum (GeV/c) - configurable
```

## Program Structure

### 1. Configuration and Constants
- Define all configurable parameters
- Set up ROOT random number generator
- Initialize GenFit services (FieldManager, MaterialEffects)

### 2. Event Generation
```
struct MCTruthEvent {
    int n_tracks;
    std::vector<TVector3> track_directions;  // Unit vectors
    std::vector<TVector3> track_origins;     // All at (0,0,0) for now
    std::vector<std::vector<TVector3>> true_hit_positions;
    std::vector<std::vector<TVector3>> measured_hit_positions;
};
```

### 3. Hit Generation
For each track:
- Generate random direction vector (uniform on unit sphere)
- Generate N hits along the track at random distances
- Smear each hit position with Gaussian errors
- Store both true and measured positions

### 4. GenFit Track Reconstruction
For each track:
- Create RKTrackRep with appropriate particle mass
- Create Track object
- Add SpacepointMeasurements for each hit
- Set initial seed state (position and direction)
- Run KalmanFitterRefTrack
- Extract fitted track parameters and covariance

### 5. Single-Track POCA Calculation
For each reconstructed track:
- Get the fitted state at any point
- Calculate POCA to origin using the track trajectory
- Extract position and covariance at POCA
- Store DCA and its uncertainty

### 6. Multi-Track Vertex Reconstruction
For events with multiple tracks:
- Collect all track POCA positions and covariances
- Compute weighted average vertex position
- Compute vertex covariance matrix
- Store vertex position and uncertainty

### 7. MC Truth Comparison
For each event:
- Single track: compare reconstructed POCA to true origin (0,0,0)
- Multiple tracks: compare reconstructed vertex to true origin (0,0,0)
- Calculate resolution (sigma of difference distribution)
- Calculate pull distributions (difference / uncertainty)

### 8. Histogramming and Output
Create histograms for:
- Single-track DCA resolution (x, y, z, r)
- Single-track DCA pull distributions
- Multi-track vertex resolution (x, y, z, r)
- Multi-track vertex pull distributions
- Vertex uncertainty vs number of tracks
- Chi2/NDF distributions
- Fit convergence statistics

Output:
- ROOT file with all histograms
- PNG/PDF plots of key distributions
- Text summary of resolution results

## Implementation Phases

### Phase 1: Core Infrastructure
- Create directory structure
- Set up CMakeLists.txt
- Create main.cpp with basic structure
- Initialize GenFit and ROOT

### Phase 2: Track and Hit Generation
- Implement random direction generation
- Implement hit generation along tracks
- Implement Gaussian smearing
- Verify MC truth is correct

### Phase 3: Single-Track Reconstruction
- Implement GenFit track fitting for single tracks
- Implement POCA calculation
- Create basic histograms
- Test with single-track events

### Phase 4: Multi-Track Vertex Reconstruction
- Implement vertex fitting from multiple tracks
- Create multi-track histograms
- Test with varying number of tracks

### Phase 5: Analysis and Validation
- Implement MC truth comparison
- Calculate resolutions and pulls
- Create comprehensive output
- Validate physics correctness

### Phase 6: Documentation
- Write README.md with usage instructions
- Document mathematical methods
- Add comments to code

## Testing Strategy

### Unit Tests (conceptual, may be in main or separate)
1. Verify track generation produces valid directions
2. Verify hits are generated along tracks
3. Verify smearing produces expected distributions
4. Verify POCA calculation is mathematically correct
5. Verify vertex reconstruction reduces uncertainty with more tracks

### Validation Checks
1. Single track with infinite precision hits should give DCA = 0
2. Pull distributions should be Gaussian with mean 0, sigma 1
3. Resolution should improve with more hits per track
4. Vertex resolution should improve with more tracks
5. Resolution should scale with hit measurement errors

## Expected Results

### Single Track
- DCA resolution ≈ smearing / sqrt(N_hits) for straight tracks
- Pull distributions: Gaussian, mean ≈ 0, sigma ≈ 1

### Multiple Tracks
- Vertex resolution ≈ smearing / sqrt(N_tracks * N_hits)
- Pull distributions: Gaussian, mean ≈ 0, sigma ≈ 1
- Vertex uncertainty should decrease as 1/sqrt(N_tracks)

## File Structure

```
TrackResolutionExample/
├── CMakeLists.txt
├── README.md
├── PLAN.md          (this file)
├── include/
│   └── TrackResolutionConfig.h
├── src/
│   ├── main.cpp
│   ├── EventGenerator.cpp
│   ├── HitGenerator.cpp
│   ├── TrackFitter.cpp
│   ├── POCACalculator.cpp
│   ├── VertexFitter.cpp
│   └── AnalysisManager.cpp
└── output/          (generated)
    ├── histograms.root
    ├── resolution_plots.pdf
    └── summary.txt
```

## Dependencies

- GenFit2 (RKTrackRep, KalmanFitterRefTrack, etc.)
- ROOT (TH1D, TH2D, TCanvas, TRandom3, TVector3, TMatrixDSym, etc.)
- Standard C++ libraries

## Notes on Physical Correctness

1. **Track Model**: Use RKTrackRep (Runge-Kutta) for accurate propagation
2. **Magnetic Field**: Start with zero field (straight tracks), then add configurable field
3. **Material Effects**: Initially disable, then add as option
4. **Multiple Scattering**: Initially disable, then add as option
5. **Energy Loss**: Initially disable, then add as option
6. **Covariance Propagation**: Ensure GenFit properly propagates covariances
7. **POCA Calculation**: Must use the fitted track trajectory, not just the seed
8. **Vertex Fitting**: Use proper weighted least squares, not simple average

## GenFit Best Practices

1. Always check fit status and convergence
2. Use proper seed state with realistic covariance
3. Handle exceptions from GenFit
4. Use appropriate track representation (RKTrackRep for most cases)
5. Set proper particle mass for the track representation
6. Use ConstField for initial development, TGeo for realistic geometry later
7. Disable material effects initially for simplicity
