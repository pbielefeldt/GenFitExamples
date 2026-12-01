# Multi-Track Events (shared vertex)

**Implemented:** each of the `kNumEvents = 200` events has one shared vertex point (uniform in the cylinder volume) and 1–4 tracks (`randomNumTracksPerEvent`: 50/30/15/5%) emerging from it, each with a random 4π direction and a random momentum magnitude in [0.5, 2.0] GeV/c. Caveat (documented in tracks.h): assuming uncorrelated random momenta for the products of one collision is inherently unphysical — a simplification for this test setup, not a physics model.

**Vertex fit:** the intended fitter is GFRave, but the `docker.io/pbielefeldt/genfit:02-03-00-2` image does not ship it (no rave library). As a stand-in, `vertex.h` implements `fitVertexSimple`: a least-squares common point of the fitted straight lines, where each track contributes the 2D constraint from its read-out plane (perpendicular to the fitted track at its POCA to the Z axis) with the in-plane position covariance. The vertex covariance is the inverse normal matrix. For a single track the vertex degenerates to the track's POCA (pulls are only evaluated for events with ≥ 2 tracks, since the along-track direction is unconstrained for one track). Swap in GFRave once the image provides it.

**Unified definition** (see docs/readout-plane.md): everything is anchored to the Z (beam) axis — per-track read-out planes at the POCA to Z for track residuals/pulls (works for 1..N tracks), plus the per-event vertex for the vertex residual/pull.

**Measured** (200 events, 360 tracks, B = 0): 360/360 track fits converge; 200 vertex fits; vertex pull RMS (x/y/z) = 0.96 / 1.02 / 1.03 over 98 multi-track events — consistent with width 1.
