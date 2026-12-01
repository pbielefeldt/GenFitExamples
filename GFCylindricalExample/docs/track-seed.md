# Track Seed Definition

**Decision:** the GenFit track is seeded from the *measurements only*, never from the Monte-Carlo truth.

- `makeSmearedMeasurements` (fit_tracks.h) turns the hits into smeared `genfit::SpacepointMeasurement`s (Gaussian, `kHitResolution = 0.1 cm` per coordinate).
- `makeGenFitTrackFromHits` (genfit_tracks.h) seeds a straight line through the **first and last smeared hit**, with a loose diagonal covariance seed (1 cm position, (0.5 GeV/c)² momentum) that must be big enough not to bias the fit.

**Reasoning:** a test seeded from the exact truth cannot reveal seeding or convergence problems — "all fits converge" would mean little. Seeding from the first/last hit is the standard quick estimate and uses only reconstructed information.

**Measured (200 events, 325 tracks, B = 0):** 325/325 fits converge; pull RMS 1.006 / 1.003 (U/V); p-value mean 0.498.

**Caveat (documented in genfit_tracks.h):** with no magnetic field the hits carry no information on q/p, so the fitted momentum is only constrained by the seed prior and must not be read as physics.
