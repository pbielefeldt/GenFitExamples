# Magnetic Field

**Decision:** the field is a run setting `kBFieldZKGauss` in `GFCylindricalExample.cpp`, wired into `genfit::ConstField(0, 0, kBFieldZKGauss)`. **Unit: kGauss** — GenFit's `AbsBField` interface works in kGauss (10 kGauss = 1 Tesla); the value is *not* Tesla. **Default: 0** — tracks stay straight lines.

**What B ≠ 0 changes (all implemented, all using the same GenFit propagator for truth and fit):**

- The **Monte-Carlo truth is a helix**: a stack `RKTrackRep` is seeded with the true charge and momentum at the vertex (`seedTruthState`, genfit_tracks.h); hits are placed on it by stepping with `extrapolateBy` (hits.h), and the plotted trajectory by `sampleTruthTrajectory`.
- The **seed is a three-point helix fit** (first/middle/last smeared hit) with a charge hypothesis from the rotation sense — see docs/track-seed.md.
- The **residual/pull** are unchanged in definition (read-out plane, 5D u/v) and now compare helix to helix.
- The truth exit from the finite cylinder and the fitted-trajectory crossing check: analytic for B = 0, stepping the GenFit state for B ≠ 0.
- The field is a **command-line option** (`--bfield`, in kGauss), not a compile-time constant, so both branches are exercised without recompiling (the CTest suite runs both).
- With B = 0 the hits carry no q/p information (fitted momentum is only the seed prior, not physics); with B ≠ 0, q/p becomes measurable from the curvature.

**Measured (2000 events, 3487 tracks, fixed TRandom3 seeds, `genfit:02-03-00-2` image):**

| quantity | B = 0 | B = 15 kGauss (1.5 T) |
|---|---|---|
| fits converged | 3487/3487 | 3487/3487 |
| residual U mean ± err / RMS | −6.8e-5 ± 3.3e-4 / 0.020 cm | −2.3e-4 ± 4.1e-4 / 0.024 cm |
| residual V mean ± err / RMS | −5.6e-4 ± 3.4e-4 / 0.020 cm | −5.3e-4 ± 4.7e-4 / 0.028 cm |
| pull U mean / RMS | −0.003 / 0.979 | −0.008 / 0.986 |
| pull V mean / RMS | −0.028 / 0.996 | −0.027 / 1.020 |
| p-value mean (expect ≈ 0.5 only with a field; at B = 0 see caveat) | 0.479 | 0.494 |
| vertex pull RMS (x/y/z) | 0.98 / 0.99 / 0.98 | 1.03 / 1.00 / 0.99 |
| fitted tracks not crossing cylinder | 1 | 1 |
| truth exits through end caps | 615 | 590 |

At B = 30 kGauss (3 T) the residual RMS is 0.0244 / 0.0278 cm — **identical to 15 kGauss** (0.0244 / 0.0278), while B = 0 gives 0.020 / 0.020 cm. Pull RMS stays 0.99 / 1.02 and the p-value mean at 0.495 there as well.

**Interpretation:** with a proper helix truth and helix seed, the track pulls stay at width ≈ 1 and centered at 0 in the field too — the fitted covariances remain consistent, and q/p is actually measured. The residual RMS grows slightly when the field is switched on (0.020 → 0.024–0.028 cm), but the growth is a **step, not proportional to the curvature**: 15 kGauss and 30 kGauss give the same RMS. The cause is not the bending itself but the extra free parameter: with B ≠ 0, q/p is fitted from the hit curvature with finite precision, and that uncertainty propagates into the position extrapolated to the read-out plane. At B = 0, q/p carries no hit information and the straight-line geometry does not depend on it, so the extrapolated error is smaller. The pulls stay at width 1 throughout because the fitted covariance includes exactly this q/p contribution — residual RMS and pull RMS tell different stories here, and both are correct. The vertex fit is **iterative** (see docs/multi-track-events.md): each fitted track is re-anchored at the current vertex estimate with `extrapolateToPoint` and the fit repeated 3 times, so the helix's deviation from a straight line at the vertex no longer biases it — vertex pulls stay at ≈ 1 in the field as well. "Fitted tracks not crossing the cylinder" uses the same definition at B = 0 and B ≠ 0 (trajectory passes through the finite cylinder in either direction: analytic both-roots check vs state stepping).
