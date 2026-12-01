#ifndef GFCYLINDRICAL_EXAMPLE_HITS_H
#define GFCYLINDRICAL_EXAMPLE_HITS_H

// Hits along the Monte-Carlo tracks. For this simple example there is no
// detector geometry: hits are just points along the true track trajectory
// with a random spacing uniform in [kHitSpacingMin, kHitSpacingMax] cm,
// starting one spacing after the emergence point. (In a realistic setup
// the hit positions would instead come from the intersection of the track
// with detector layers.)
//
// The hit positions are obtained by propagating the truth with a stack
// RKTrackRep — the same propagator (and the same magnetic field) that the
// fitter uses — so with B != 0 the hits lie on the true helix, not on a
// straight line. This mirrors what GenFit's own MeasurementCreator does in
// its tests. The spacing is part of the truth generation, so the caller
// passes the truth RNG, not the smearing RNG.

#include <random>
#include <vector>

#include <Exception.h>
#include <RKTrackRep.h>
#include <StateOnPlane.h>

#include "genfit_tracks.h"
#include "tracks.h"

// Spacing between consecutive hits, in cm.
constexpr double kHitSpacingMin = 0.5;
constexpr double kHitSpacingMax = 1.5;

// A hit: a position on the true trajectory and the path length from the
// track origin along that trajectory.
struct McHit {
  TVector3 position;
  double pathLength; // arc length from the track origin, in cm
};

// Place hits along the true trajectory of the track: advance the truth
// state by a random spacing uniform in [kHitSpacingMin, kHitSpacingMax] cm
// until maxPathLength is reached. The last hit lies at most maxPathLength
// from the origin.
inline std::vector<McHit> makeHitsAlongTrack(const McTrack& t,
                                             double maxPathLength,
                                             std::mt19937& rng) {
  genfit::RKTrackRep rep(pdgFromCharge(t.charge), +1); // stack rep, global field
  genfit::StateOnPlane state(&rep);
  seedTruthState(&rep, state, t);

  std::uniform_real_distribution<double> spacingDist(kHitSpacingMin,
                                                     kHitSpacingMax);

  std::vector<McHit> hits;
  double d = 0.0;
  try {
    while (true) {
      const double spacing = spacingDist(rng);
      if (d + spacing > maxPathLength) {
        break;
      }
      rep.extrapolateBy(state, spacing); // step along the true trajectory
      d += spacing;
      hits.push_back(McHit{rep.getPos(state), d});
    }
  } catch (genfit::Exception&) {
    // keep the hits collected so far
  }
  return hits;
}

#endif // GFCYLINDRICAL_EXAMPLE_HITS_H
