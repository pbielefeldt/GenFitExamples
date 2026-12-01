#ifndef GFCYLINDRICAL_EXAMPLE_HITS_H
#define GFCYLINDRICAL_EXAMPLE_HITS_H

// Hits along the Monte-Carlo tracks. For this simple example there is no
// detector geometry: hits are just points along the straight track with a
// random spacing uniform in [kHitSpacingMin, kHitSpacingMax] cm, starting at
// the emergence point. (In a realistic setup the hit positions would instead
// come from the intersection of the track with detector layers.)

#include <random>
#include <vector>

#include "tracks.h"

// Spacing between consecutive hits, in cm.
constexpr double kHitSpacingMin = 0.5;
constexpr double kHitSpacingMax = 1.5;

// A hit: a position on the track and the path length from the track origin.
struct McHit {
  McPoint3D position;
  double pathLength; // distance from the track origin, in cm
};

// Place hits along a straight track: the first hit is one random spacing
// after the origin, then advance by a spacing uniform in
// [kHitSpacingMin, kHitSpacingMax] cm until maxPathLength is reached. The
// last hit lies at most maxPathLength from the origin.
inline std::vector<McHit> makeHitsAlongTrack(const McTrack& t,
                                             double maxPathLength,
                                             std::mt19937& rng) {
  std::uniform_real_distribution<double> spacingDist(kHitSpacingMin,
                                                     kHitSpacingMax);

  std::vector<McHit> hits;
  double d = 0.0;
  while (true) {
    d += spacingDist(rng);
    if (d > maxPathLength) {
      break;
    }
    hits.push_back(McHit{McPoint3D{t.origin.x + d * t.direction.x,
                                   t.origin.y + d * t.direction.y,
                                   t.origin.z + d * t.direction.z},
                         d});
  }
  return hits;
}

#endif // GFCYLINDRICAL_EXAMPLE_HITS_H
