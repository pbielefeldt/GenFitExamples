#ifndef GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H

// Fitting: the Monte-Carlo truth tracks stay untouched; the hits are turned
// into GenFit measurements and a genfit::Track (with the Runge-Kutta track
// rep, seeded from the hits — see genfit_tracks.h) is fitted to them with a
// Kalman fitter.

#include <random>
#include <vector>

#include <Exception.h>
#include <KalmanFitterRefTrack.h>
#include <SpacepointMeasurement.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <Track.h>
#include <TrackPoint.h>

#include "hits.h"

// Gaussian resolution (sigma) applied to each coordinate of a hit when it is
// turned into a measurement, in cm.
constexpr double kHitResolution = 0.1;

// Turn all hits of a track into GenFit 3D spacepoint measurements: each hit
// position is smeared with Gaussian noise of width kHitResolution per
// coordinate and the covariance is diagonal with kHitResolution^2.
inline std::vector<genfit::SpacepointMeasurement*> makeSmearedMeasurements(
    const std::vector<McHit>& hits, std::mt19937& rng) {
  std::normal_distribution<double> noise(0.0, kHitResolution);

  std::vector<genfit::SpacepointMeasurement*> measurements;
  measurements.reserve(hits.size());
  for (std::size_t i = 0; i < hits.size(); ++i) {
    TVectorD coords(3);
    coords[0] = hits[i].position.X() + noise(rng);
    coords[1] = hits[i].position.Y() + noise(rng);
    coords[2] = hits[i].position.Z() + noise(rng);

    TMatrixDSym cov(3);
    cov(0, 0) = kHitResolution * kHitResolution;
    cov(1, 1) = kHitResolution * kHitResolution;
    cov(2, 2) = kHitResolution * kHitResolution;

    measurements.push_back(
        new genfit::SpacepointMeasurement(coords, cov, 0, static_cast<int>(i), nullptr));
  }
  return measurements;
}

// Add the measurements to the GenFit track as TrackPoints. The track takes
// ownership of the measurements once they are inserted — call this right
// after creating them so they cannot leak if a later step is skipped.
inline void insertMeasurementsAsPoints(
    genfit::Track& track,
    const std::vector<genfit::SpacepointMeasurement*>& measurements) {
  for (genfit::SpacepointMeasurement* m : measurements) {
    track.insertPoint(new genfit::TrackPoint(m, &track)); // track takes ownership
  }
}

// Fit the GenFit track (Runge-Kutta rep) to its measurements with a Kalman
// fitter with reference track. Returns true if the fit converged. A failed
// fit must not kill the program, so GenFit exceptions are caught here.
inline bool fitTrack(genfit::Track& track) {
  genfit::KalmanFitterRefTrack fitter;
  try {
    fitter.processTrack(&track);
  } catch (genfit::Exception&) {
    return false;
  }
  return track.getFitStatus()->isFitConverged();
}

#endif // GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H
