# Read-Out Plane Definition

**Decision:** one `genfit::DetPlane` per **track**, through the track's point of closest approach (POCA) to the Z (beam) axis and **perpendicular to the fitted track** — the usual perigee convention.

Implementation: after the fit, `rep->extrapolateToLine(state, (0,0,0), (0,0,1))` moves the fitted state to the POCA (note: the plane GenFit puts the state on there *contains* the Z axis, it is not perpendicular to the track — so the read-out plane is built explicitly as `DetPlane(poca, fittedDir)` with the fitted direction as normal). Only reconstructed information is used (no truth). The full `genfit::MeasuredStateOnPlane` is kept — slicing to `StateOnPlane` would drop the covariance needed for pulls.

**Residual/pull at the read-out plane** (residuals.h): residual = fitted position at the plane minus the truth line's intersection with the same plane, projected onto the plane's U/V axes. Pull = residual / fitted position uncertainty projected onto the same axis. Expectations: residual centered at 0 and unskewed (symmetric Gaussian smearing, unbiased fit); pull centered at 0 with width 1.

**No-crossing case:** a reconstructed track carries an uncertainty, so its central line may miss the finite cylinder. The fitted line is tested with `exitFromCylinder` (which handles origins outside the cylinder); a negative path length is reported as "does NOT cross the cylinder" and counted, not an error. In the test run 12/325 fitted tracks do not cross.

**Multi-track events (shared vertex, implemented):** per-track read-out planes are kept for track residuals/pulls; the vertex is fitted per event (see docs/multi-track-events.md). The same per-track planes provide the 2D constraints for the vertex fit. An event-level read-out plane would only be needed for vertex residuals — e.g. the plane perpendicular to the beam axis at the fitted vertex z.
