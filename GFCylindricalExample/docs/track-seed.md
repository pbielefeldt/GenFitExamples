# Track Seed Definition

**Decision:** the GenFit track is seeded from the *measurements only*, never from the Monte-Carlo truth — a test seeded from the exact truth cannot reveal seeding or convergence problems.

- `makeSmearedMeasurements` (fit_tracks.h) turns the hits into smeared `genfit::SpacepointMeasurement`s (Gaussian, `kHitResolution = 0.1 cm` per coordinate, diagonal covariance).
- `makeSeedFromHits` (genfit_tracks.h) builds the seed:
  - **B = 0:** a straight line through the **first and last smeared hit**.
  - **B ≠ 0:** a **three-point helix seed** (`helixSeedFromThreeHits`) through the first/middle/last smeared hit. The xy projection of a helix in a z-aligned field is a circle; its radius gives `pT [GeV/c] = 3e-4 * B [kGauss] * R [cm]`, the rotation sense of the three points gives the **charge hypothesis** (for B along +z a positive charge circulates clockwise seen from +z), and the xy **arc length** `R·Δφ` between first and last hit (not the chord, which underestimates at low pT) together with Δz gives the polar angle. The seed momentum is the helix tangent at the first hit. Note the first→last chord is *not* the tangent at the first hit, so the straight-line seed would be a poor start in a field.
  - If the three points are (nearly) collinear, or the implied curvature is extreme (R < 1 cm, pT outside [1e-3, 10] GeV/c, sinθ < 0.02), the seed falls back to the straight line. **Accepted limitation:** we assume the curvature is not so large that the three-point seed becomes useless.
- A loose diagonal covariance seed (1 cm position, (1 GeV/c)² momentum) is set with `setCovSeed` — big enough not to bias the fit.

**Measured (2000 events, 3487 tracks, B = 0, fixed seeds):** 3487/3487 fits converge; pull RMS 0.98 / 1.00 (U/V); p-value mean 0.479.

**Caveat (documented in genfit_tracks.h):** with no magnetic field the hits carry no information on q/p, so the fitted momentum is only constrained by the seed prior and must not be read as physics. With B ≠ 0, q/p becomes measurable from the curvature.
