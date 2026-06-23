# TrackResolutionExample

## Overview

**TrackResolutionExample** demonstrates how to use [GenFit2](https://github.com/GenFit/GenFit) for simulating and reconstructing tracks in a cylindrical geometry, and comparing single-track Point of Closest Approach (POCA) resolution versus multi-track vertex reconstruction resolution against Monte-Carlo truth.

This example is designed to be:
- **Mathematically correct**: Proper covariance propagation and error calculation
- **Physically accurate**: Realistic track simulation and reconstruction
- **Following GenFit best practices**: Proper use of GenFit2 APIs and patterns

## Physics Concepts Demonstrated

### Point of Closest Approach (POCA)
For a straight-line track parameterized as **r(t) = r₀ + t·d** where **d** is a unit direction vector:
- The POCA to the origin is found by minimizing ||r(t)||²
- Solution: t_min = -(r₀ · d)
- POCA position: r_POCA = r₀ + t_min · d = r₀ - (r₀ · d) · d
- Distance of closest approach (DCA): ||r_POCA||

### Multi-Track Vertex Reconstruction
Given N tracks with POCA positions **rᵢ** and covariances **Cᵢ**:
- The vertex **v** minimizes: Σ (v - rᵢ)ᵀ Cᵢ⁻¹ (v - rᵢ)
- Solution: v = (Σ Cᵢ⁻¹)⁻¹ (Σ Cᵢ⁻¹ rᵢ)
- Vertex covariance: V = (Σ Cᵢ⁻¹)⁻¹

This is a weighted least squares estimator that properly accounts for the uncertainties of each track's POCA.

## Features

- Configurable number of tracks per event (1-15)
- Configurable number of hits per track (~20)
- Configurable hit spacing and measurement errors
- Configurable particle type (mass, momentum)
- Zero magnetic field (straight tracks) by default
- Single-track POCA calculation with proper covariance propagation
- Multi-track vertex reconstruction using weighted least squares
- Comparison of reconstructed quantities to Monte-Carlo truth
- Comprehensive histogramming and visualization
- Pull distribution analysis for validation

## Configuration Parameters

All configuration parameters are defined in `include/TrackResolutionConfig.h`:

```cpp
// Track generation
N_TRACKS_MIN = 1       // Minimum number of tracks per event
N_TRACKS_MAX = 15      // Maximum number of tracks per event
N_EVENTS = 500         // Number of events to simulate

// Hit generation
N_HITS_MEAN = 20       // Average number of hits per track
HIT_SPACING_MIN = 5.0  // Minimum distance between hits (cm)
HIT_SPACING_MAX = 15.0 // Maximum distance between hits (cm)
R_MIN = 10.0           // Minimum radius for hits (cm)
R_MAX = 100.0          // Maximum radius for hits (cm)

// Measurement errors
SMEAR_X = 0.5          // Gaussian sigma for x measurements (cm)
SMEAR_Y = 0.5          // Gaussian sigma for y measurements (cm)
SMEAR_Z = 0.5          // Gaussian sigma for z measurements (cm)

// Particle type
PARTICLE_MASS = 0.105658  // Muon mass (GeV/c²)
PARTICLE_P = 10.0          // Momentum (GeV/c)

// Magnetic field
B_FIELD_X = 0.0
B_FIELD_Y = 0.0
B_FIELD_Z = 0.0

// Material effects
USE_MATERIAL_EFFECTS = false
```

## Building TrackResolutionExample

### Prerequisites

- **ROOT 6** (https://root.cern): Required for histogramming and visualization
- **GenFit2** (https://github.com/GenFit/GenFit): Must be cloned and compiled from source
- **CMake** (version 2.8+)
- **C++ compiler** (GCC or Clang recommended)

### Environment Setup

Set the following environment variables so the build system can find ROOT and GenFit2:

```bash
export ROOTSYS=/path/to/your/root/installation
export GENFIT=/path/to/your/genfit2/lib
export GENFIT_INCDIR=${GENFIT}/../include/
export LD_LIBRARY_PATH=$ROOTSYS/lib:$GENFIT:$LD_LIBRARY_PATH
export PATH=$ROOTSYS/bin:$PATH
```

Adapt the paths to your installation.

### Building

1. Change to the `TrackResolutionExample` directory:
    ```bash
    cd TrackResolutionExample
    ```
2. Create and enter a build directory:
    ```bash
    mkdir build && cd build
    ```
3. Configure the project:
    ```bash
    cmake ..
    ```
4. Build:
    ```bash
    cmake --build .
    ```

An executable named `TrackResolutionExample` will be created in the build directory.

## Running the Example

After building, run the example with:

```bash
./TrackResolutionExample
```

The program will:
1. Simulate the configured number of events
2. For each event, generate 1-15 tracks with ~20 hits each
3. Reconstruct tracks using GenFit's Kalman filter
4. Calculate POCA for single-track events or vertex for multi-track events
5. Compare to Monte-Carlo truth (origin at 0,0,0)
6. Create histograms and plots
7. Save results to ROOT file and PNG/PDF plots

### Expected Output

The program outputs:
- Console summary with resolution values
- `track_resolution_results.root` - ROOT file with all histograms
- `single_track_dca.png/pdf` - Single-track DCA distributions
- `single_track_pull_uncertainty.png/pdf` - Single-track pull and uncertainty
- `vertex_dca.png/pdf` - Multi-track vertex DCA distributions
- `vertex_pull_uncertainty.png/pdf` - Vertex pull and uncertainty
- `vertex_uncertainty_vs_ntracks.png/pdf` - Vertex uncertainty vs number of tracks
- `fit_quality.png/pdf` - Fit quality distributions
- `single_vs_multi_resolution.png/pdf` - Comparison of single vs multi-track resolution

## Output Interpretation

### Single-Track Results

The single-track DCA (Distance of Closest Approach) distributions show how well a single track's POCA to the origin can be reconstructed:

- **DCA R**: The radial distance from the origin to the track's POCA
- **DCA X/Y/Z**: The components of the DCA vector
- **Pull**: (DCA - 0) / uncertainty, should be Gaussian with mean 0 and sigma 1
- **Uncertainty**: The estimated uncertainty on the DCA

For straight tracks with Gaussian measurement errors, the DCA resolution should be approximately:
```
sigma_DCA ≈ smearing / sqrt(N_hits)
```

### Multi-Track Results

The multi-track vertex distributions show how well the common vertex (origin) can be reconstructed from multiple tracks:

- **Vertex R**: The radial distance from the origin to the reconstructed vertex
- **Vertex X/Y/Z**: The components of the vertex position
- **Pull**: (vertex - 0) / uncertainty, should be Gaussian with mean 0 and sigma 1
- **Uncertainty**: The estimated uncertainty on the vertex position

For N tracks with M hits each, the vertex resolution should be approximately:
```
sigma_vertex ≈ smearing / sqrt(N_tracks * N_hits)
```

### Vertex Uncertainty vs Number of Tracks

The 2D histogram `hVertexUncertaintyVsNTracks` shows how the vertex uncertainty decreases as the number of tracks increases. This should follow a 1/sqrt(N) relationship.

### Fit Quality

- **Chi2/NDF**: Should be centered around 1 for good fits
- **P-Value**: Should be uniformly distributed between 0 and 1 for good fits

## Mathematical Details

### POCA Calculation

For a track with position **r** and unit direction **d**, the POCA to the origin is:

```
r_poca = r - (r · d) · d
```

This is the projection of **r** onto the plane perpendicular to **d** passing through the origin.

### POCA Covariance Propagation

The covariance of the POCA position is calculated using error propagation:

```
C_poca = J · C_r · J^T
```

where **J** is the Jacobian matrix:

```
J_ij = δ_ij - d_i · d_j
```

This accounts for the fact that the POCA is a non-linear function of the track position.

### Vertex Calculation

For multiple tracks, the vertex is calculated as a weighted average:

```
V = (Σ C_i^-1)^-1
v = V · (Σ C_i^-1 · r_i)
```

where **rᵢ** is the POCA position of track i and **Cᵢ** is its covariance.

This is the minimum variance unbiased estimator for the common vertex.

## Validation

The example includes several validation checks:

1. **Pull distributions**: Both single-track and vertex pull distributions should be Gaussian with mean ≈ 0 and sigma ≈ 1. This validates that the uncertainty estimation is correct.

2. **Resolution scaling**: The vertex resolution should improve (decrease) as 1/sqrt(N_tracks). This can be seen in the `vertex_uncertainty_vs_ntracks` plot.

3. **Fit quality**: The Chi2/NDF distribution should be centered around 1, and the p-value distribution should be uniform.

4. **Comparison**: The single-track DCA resolution should be worse than the multi-track vertex resolution for the same number of hits, demonstrating the benefit of using multiple tracks.

## Customization

To customize the example:

1. **Change configuration**: Edit `include/TrackResolutionConfig.h` to change parameters
2. **Add magnetic field**: Set non-zero values for `B_FIELD_X/Y/Z`
3. **Enable material effects**: Set `USE_MATERIAL_EFFECTS = true`
4. **Change particle type**: Modify `PARTICLE_MASS` and `PARTICLE_P`
5. **Change hit generation**: Modify the `generateHits` function in the source code

## Troubleshooting

### Build Issues

- **Cannot find GenFit2**: Ensure `GENFIT` and `GENFIT_INCDIR` environment variables are set correctly
- **Cannot find ROOT**: Ensure ROOT is installed and `ROOTSYS` is set
- **Missing headers**: Ensure all GenFit2 dependencies are installed

### Runtime Issues

- **Segmentation fault**: This may occur if GenFit2 is not properly initialized. Check that `FieldManager` and `MaterialEffects` are initialized before use.
- **Fit failures**: Some fits may fail to converge. This is normal, especially for tracks with poor initial seeds. The example counts and reports failed fits.

## References

- [GenFit2 Documentation](https://github.com/GenFit/GenFit)
- [ROOT Documentation](https://root.cern/manual/)
- [Kalman Filter for Track Fitting](https://arxiv.org/abs/hep-ex/0205034)
- [Vertex Fitting Techniques](https://arxiv.org/abs/physics/0306050)

## File Structure

```
TrackResolutionExample/
├── CMakeLists.txt          # Build configuration
├── README.md               # This file
├── PLAN.md                 # Development plan
├── include/
│   └── TrackResolutionConfig.h  # Configuration parameters
└── src/
    └── track_resolution_example.cpp  # Main source code
```
