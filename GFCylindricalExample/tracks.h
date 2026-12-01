#ifndef GFCYLINDRICAL_EXAMPLE_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_TRACKS_H

// Monte-Carlo ("truth") straight-line tracks emerging from the cylindrical
// target. The Mc prefix distinguishes them from GenFit's own classes
// (genfit::Track, TVector3) used elsewhere in this example.
//
// Simplifications accepted for this simplified test (deliberately ignored):
//  - Beam geometry: the target is thought of as illuminated by a beam, but
//    the beam profile is ignored. Every point of the target volume is
//    equally likely to be the emergence point of a track.
//  - Beam weakening: the beam is not attenuated while passing through the
//    target, so the emergence points stay uniform along the beam axis too.
//  - Material effects of the target: tracks are ideal straight lines, i.e.
//    no scattering, energy loss, or secondary interactions in the target.

#include <cmath>
#include <random>

#include "cylindrical_geometry.h"

// McPoint3D (x, y, z in cm) comes from cylindrical_geometry.h.

// Length of the generated/drawn track segments in cm. This is a property of
// the simulated tracks (and hits), not of the plot; plot_tracks.h only uses it.
constexpr double kTrackLength = 100.0;

// Number of events to generate. 200 (rather than 25) so that the residual
// histograms have enough statistics to check the expectation that the
// residual is centered at 0 and not skewed.
constexpr int kNumEvents = 200;

// Random number of tracks per event: 50% 1 track, 30% 2, 15% 3, 5% 4.
inline int randomNumTracksPerEvent(std::mt19937& rng) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const double r = u(rng);
  if (r < 0.50) return 1;
  if (r < 0.80) return 2;
  if (r < 0.95) return 3;
  return 4;
}

// A straight Monte-Carlo track: an emergence point (origin) and a direction.
// The direction is always a unit vector (length 1).
struct McTrack {
  McPoint3D origin;
  McPoint3D direction;
};

// Draw a random direction uniform in 4*pi (isotropic, all directions
// equally likely). This is done by sampling cos(theta) uniformly in
// [-1, 1] and the azimuthal angle phi uniformly in [0, 2*pi), which gives a
// uniform distribution over the full solid angle.
inline McPoint3D randomDirection4Pi(std::mt19937& rng) {
  std::uniform_real_distribution<double> cosThetaDist(-1.0, 1.0);
  std::uniform_real_distribution<double> phiDist(0.0, 2.0 * kPi);

  const double cosTheta = cosThetaDist(rng);
  const double sinTheta = std::sqrt(1.0 - cosTheta * cosTheta);
  const double phi = phiDist(rng);

  return McPoint3D{sinTheta * std::cos(phi), sinTheta * std::sin(phi), cosTheta};
}

// Draw a random track emerging from the cylinder: the origin is uniform in
// the cylinder volume and the direction is uniform in 4*pi.
inline McTrack randomTrackInCylinder(std::mt19937& rng) {
  return McTrack{randomPointInCylinderVolume(rng), randomDirection4Pi(rng)};
}

// The surface of the finite cylinder that a straight track leaves through.
struct CylinderExit {
  McPoint3D point;    // exit point in lab coordinates (cm)
  double pathLength;  // distance from the origin to the exit point (cm, >= 0)
  bool throughEndCap; // true: flat end at |z| = kCylinderHalfLength,
                      // false: lateral surface at radius kCylinderRadius
};

// Forward exit point of a straight track from the finite cylinder.
//
// GenFit's extrapolateToCylinder only sees an *infinite* cylinder and
// returns its nearest crossing, which can lie behind the track. Since our
// tracks are straight lines (no field, no material), the forward exit is
// computed analytically here: the smallest positive path length among the
// crossing with the lateral surface and the crossings with the two flat ends.
// If no forward crossing exists (e.g. the origin is exactly on the surface
// and the track points outward, or a reconstructed track with some
// uncertainty misses the cylinder completely), pathLength stays negative.
// For Monte-Carlo tracks this is an error; for fitted tracks it simply means
// "does not cross the cylinder" and must be handled gracefully by the caller.
inline CylinderExit exitFromCylinder(const McTrack& t) {
  CylinderExit exit{{0.0, 0.0, 0.0}, -1.0, false};

  // Crossing with the lateral surface: solve |r0 + s*dr|^2 = R^2 for s > 0.
  const double a = t.direction.x * t.direction.x + t.direction.y * t.direction.y;
  const double b =
      2.0 * (t.origin.x * t.direction.x + t.origin.y * t.direction.y);
  const double c =
      t.origin.x * t.origin.x + t.origin.y * t.origin.y - kCylinderRadius * kCylinderRadius;
  if (a > 1e-12) { // track not parallel to the Z axis: two real roots, one ahead
    const double s = (-b + std::sqrt(b * b - 4.0 * a * c)) / (2.0 * a);
    if (s > 0.0) {
      exit.pathLength = s;
    }
  }

  // Crossing with a flat end at z = +-kCylinderHalfLength.
  double sEnd = -1.0;
  if (t.direction.z > 1e-12) {
    sEnd = (kCylinderHalfLength - t.origin.z) / t.direction.z;
  } else if (t.direction.z < -1e-12) {
    sEnd = (-kCylinderHalfLength - t.origin.z) / t.direction.z;
  }
  if (sEnd > 0.0 && (exit.pathLength < 0.0 || sEnd < exit.pathLength)) {
    exit.pathLength = sEnd;
    exit.throughEndCap = true;
  }

  exit.point = McPoint3D{t.origin.x + exit.pathLength * t.direction.x,
                         t.origin.y + exit.pathLength * t.direction.y,
                         t.origin.z + exit.pathLength * t.direction.z};
  return exit;
}

#endif // GFCYLINDRICAL_EXAMPLE_TRACKS_H
