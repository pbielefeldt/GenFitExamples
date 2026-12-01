#ifndef GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H

// Bridge between our Monte-Carlo hits/tracks and the GenFit2 track definitions
// (genfit::Track with a genfit::RKTrackRep).
//
// GenFit2 default units are lengths in cm and momenta in GeV/c; our geometry
// is already in cm, so no unit conversion is needed.

#include <vector>

#include <RKTrackRep.h>
#include <SpacepointMeasurement.h>
#include <TMatrixDSym.h>
#include <TVector3.h>
#include <TVectorD.h>
#include <Track.h>

// Build a genfit::Track seeded from the measurements only — NOT from the
// Monte-Carlo truth (a test seeded from the truth cannot show seeding or
// convergence problems). The seed is a straight line through the first and
// last smeared hit, with a loose diagonal covariance seed that must be big
// enough not to bias the fit.
//
// pdgCode sets the particle hypothesis and momMagGeV the seed momentum
// magnitude in GeV/c. Note: with no magnetic field the hits carry no
// information on q/p, so the fitted momentum is then only constrained by this
// seed prior and must not be read as physics (with a non-zero field, q/p
// becomes measurable). The returned genfit::Track takes ownership of the
// track rep; returning it by value is fine here thanks to C++17 copy elision.
inline genfit::Track makeGenFitTrackFromHits(
    const std::vector<genfit::SpacepointMeasurement*>& measurements,
    int pdgCode = 211, double momMagGeV = 1.0) {
  // +1: propagate along the momentum direction.
  genfit::AbsTrackRep* rep = new genfit::RKTrackRep(pdgCode, +1);

  // Straight-line seed through the first and last smeared hit.
  const TVectorD firstCoords = measurements.front()->getRawHitCoords();
  const TVectorD lastCoords = measurements.back()->getRawHitCoords();
  const TVector3 posSeed(firstCoords[0], firstCoords[1], firstCoords[2]);
  const TVector3 momSeed =
      (TVector3(lastCoords[0], lastCoords[1], lastCoords[2]) - posSeed).Unit() *
      momMagGeV;

  genfit::Track track(rep, posSeed, momSeed);

  // Loose covariance seed (the fitter needs one; extrapolation does not).
  TMatrixDSym covSeed(6);
  covSeed(0, 0) = 1.0;   covSeed(1, 1) = 1.0;   covSeed(2, 2) = 1.0;   // 1 cm
  covSeed(3, 3) = 0.25;  covSeed(4, 4) = 0.25;  covSeed(5, 5) = 0.25;  // (0.5 GeV/c)^2
  track.setCovSeed(covSeed);

  return track;
}

#endif // GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
