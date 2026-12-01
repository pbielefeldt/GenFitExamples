#ifndef GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H

// Fitting: the Monte-Carlo truth tracks stay untouched; each track's hits are
// turned into GenFit measurements and a genfit::Track (with the Runge-Kutta
// track rep from genfit_tracks.h) is fitted to them with a Kalman fitter.

#include <random>
#include <vector>

#include <Exception.h>
#include <KalmanFitterRefTrack.h>
#include <SpacepointMeasurement.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <Track.h>
#include <TrackPoint.h>

#include "genfit_tracks.h"
#include "hits.h"

// Gaussian resolution (sigma) applied to each coordinate of a hit when it is
// turned into a measurement, in cm.
constexpr double kHitResolution = 0.1;

// Turn one hit into a GenFit 3D spacepoint measurement: the hit position is
// smeared with Gaussian noise of width kHitResolution per coordinate and the
// covariance is diagonal with kHitResolution^2.
inline genfit::SpacepointMeasurement* makeSmearedMeasurement(const McHit& hit,
                                                             int hitId,
                                                             std::mt19937& rng) {
  std::normal_distribution<double> noise(0.0, kHitResolution);

  TVectorD coords(3);
  coords[0] = hit.position.x + noise(rng);
  coords[1] = hit.position.y + noise(rng);
  coords[2] = hit.position.z + noise(rng);

  TMatrixDSym cov(3);
  cov(0, 0) = kHitResolution * kHitResolution;
  cov(1, 1) = kHitResolution * kHitResolution;
  cov(2, 2) = kHitResolution * kHitResolution;

  return new genfit::SpacepointMeasurement(coords, cov, 0, hitId, nullptr);
}

// Add all hits of a track to the GenFit track as (smeared) spacepoint
// measurements and fit with the Runge-Kutta track rep using a Kalman fitter
// with reference track. Returns true if the fit converged.
inline bool fitTrackToHits(genfit::Track& track,
                           const std::vector<McHit>& hits,
                           std::mt19937& rng) {
  for (std::size_t i = 0; i < hits.size(); ++i) {
    track.insertPoint(
        new genfit::TrackPoint(makeSmearedMeasurement(hits[i], static_cast<int>(i), rng),
                               &track));
  }

  genfit::KalmanFitterRefTrack fitter;
  try {
    fitter.processTrack(&track);
  } catch (genfit::Exception& e) {
    return false; // a failed fit must not kill the program
  }
  return track.getFitStatus()->isFitConverged();
}

#endif // GFCYLINDRICAL_EXAMPLE_FIT_TRACKS_H
