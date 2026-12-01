#ifndef GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H

// Bridge between our Monte-Carlo tracks (McTrack: origin + unit direction)
// and the GenFit2 track definitions (genfit::Track with a genfit::RKTrackRep).
//
// GenFit2 default units are lengths in cm and momenta in GeV/c; our geometry
// is already in cm, so no unit conversion is needed.

#include <RKTrackRep.h>
#include <TMatrixDSym.h>
#include <TVector3.h>
#include <Track.h>

#include "tracks.h"

// Build a genfit::Track from one of our generated tracks.
// pdgCode sets the particle hypothesis and momMagGeV the momentum magnitude
// in GeV/c; the momentum direction is the track direction. Note that with no
// magnetic field and no material effects (both disabled in main), the choice
// of particle type and momentum magnitude has no effect on the propagation —
// it only sets the hypothesis for later fitting steps.
// The returned genfit::Track takes ownership of the track rep; returning it
// by value is fine here thanks to C++17 copy elision.
inline genfit::Track makeGenFitTrack(const McTrack& t, int pdgCode = 211,
                                     double momMagGeV = 1.0) {
  // +1: propagate along the momentum direction.
  genfit::AbsTrackRep* rep = new genfit::RKTrackRep(pdgCode, +1);

  const TVector3 posSeed(t.origin.x, t.origin.y, t.origin.z);
  const TVector3 momSeed(t.direction.x * momMagGeV, t.direction.y * momMagGeV,
                         t.direction.z * momMagGeV);

  genfit::Track track(rep, posSeed, momSeed);

  // Rough diagonal covariance seed. Extrapolation does not need it, but the
  // fitter (the next step) does: position ~ 1 cm, momentum ~ 0.1 GeV/c.
  TMatrixDSym covSeed(6);
  covSeed(0, 0) = 1.0;   covSeed(1, 1) = 1.0;   covSeed(2, 2) = 1.0;
  covSeed(3, 3) = 0.01;  covSeed(4, 4) = 0.01;  covSeed(5, 5) = 0.01;
  track.setCovSeed(covSeed);

  return track;
}

#endif // GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
