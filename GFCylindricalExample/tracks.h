#ifndef GFCYLINDRICAL_EXAMPLE_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_TRACKS_H

// Monte-Carlo ("truth") tracks emerging from the cylindrical target. The Mc
// prefix distinguishes them from GenFit's own classes (genfit::Track,
// TVector3) used elsewhere in this example.
//
// An McTrack holds the track parameters at the emergence point (origin,
// direction, momentum magnitude, charge). The true trajectory is obtained
// by propagating these with GenFit's own propagator (makeTruthGenFitTrack in
// genfit_tracks.h): a straight line for B = 0, a helix for B != 0.
//
// Simplifications accepted for this simplified test (deliberately ignored):
//  - Beam geometry: the target is thought of as illuminated by a beam, but
//    the beam profile is ignored. Every point of the target volume is
//    equally likely to be the emergence point of a track.
//  - Beam weakening: the beam is not attenuated while passing through the
//    target, so the emergence points stay uniform along the beam axis too.
//  - Material effects of the target: no scattering, energy loss, or
//    secondary interactions in the target (vacuum everywhere).

#include <cmath>
#include <random>

#include "cylindrical_geometry.h"

// McPoint3D (x, y, z in cm) comes from cylindrical_geometry.h.

// Length of the generated/drawn track segments in cm. This is a property of
// the simulated tracks (and hits), not of the plot; plot_tracks.h only uses it.
constexpr double kTrackLength = 100.0;

// Random number of tracks per event: 50% 1 track, 30% 2, 15% 3, 5% 4.
inline int randomNumTracksPerEvent(std::mt19937& rng) {
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const double r = u(rng);
  if (r < 0.50) return 1;
  if (r < 0.80) return 2;
  if (r < 0.95) return 3;
  return 4;
}

// A Monte-Carlo track at its emergence point: an origin, a direction (unit
// vector), a momentum magnitude in GeV/c and a charge (+-1). With B = 0 the
// charge has no effect; with B != 0 it sets the rotation sense of the helix.
struct McTrack {
  McPoint3D origin;
  McPoint3D direction;
  double momMag = 1.0; // GeV/c
  int charge = +1;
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

// Momentum magnitude range for generated tracks, in GeV/c.
constexpr double kMomMin = 0.5;
constexpr double kMomMax = 2.0;

// Draw a random vertex point, uniform in the cylinder volume.
inline McPoint3D randomVertexInCylinder(std::mt19937& rng) {
  return randomPointInCylinderVolume(rng);
}

// Draw a random track emerging from a given vertex: direction uniform in
// 4*pi, momentum magnitude uniform in [kMomMin, kMomMax] GeV/c and a random
// charge (+-1, 50/50).
// Caveat: assuming uncorrelated random momenta and charges for the products
// of one collision is inherently unphysical — this is a simplification for
// the test setup, not a physics model.
inline McTrack randomTrackFromVertex(const McPoint3D& vertex,
                                     std::mt19937& rng) {
  std::uniform_real_distribution<double> momDist(kMomMin, kMomMax);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  const int charge = (u(rng) < 0.5) ? +1 : -1;
  return McTrack{vertex, randomDirection4Pi(rng), momDist(rng), charge};
}

// The surface of the finite cylinder that a straight track leaves through.
struct CylinderExit {
  McPoint3D point;    // exit point in lab coordinates (cm)
  double pathLength;  // distance from the origin to the exit point (cm, >= 0)
  bool throughEndCap; // true: flat end at |z| = kCylinderHalfLength,
                      // false: lateral surface at radius kCylinderRadius
};

// Forward exit point of a straight track from the finite cylinder.
// Only valid for B = 0 (straight lines); with a magnetic field the exit is
// found by stepping the truth/fitted GenFit state instead (see the main file).
// Note: for an origin *outside* the cylinder the first forward crossing is
// the entry point, not an exit — this function is used for Monte-Carlo truth
// tracks whose origin is always inside, so the result is a true exit there.
//
// GenFit's extrapolateToCylinder only sees an *infinite* cylinder and
// returns its nearest crossing, which can lie behind the track. Since our
// tracks are straight lines (no field, no material), the forward exit is
// computed analytically here: the smallest positive path length among all
// crossings with the lateral surface and the two flat ends whose crossing
// point lies on the *finite* cylinder (lateral: |z| <= L; end cap: r <= R).
// The origin may also lie outside the cylinder (e.g. the POCA of a fitted
// track with some uncertainty), so both roots of the lateral-surface
// equation are considered.
// If no forward crossing exists (the line misses the cylinder completely),
// pathLength stays negative. For Monte-Carlo tracks this is an error; for
// fitted tracks it simply means "does not cross the cylinder" and must be
// handled gracefully by the caller.
inline CylinderExit exitFromCylinder(const McTrack& t) {
  CylinderExit exit{{0.0, 0.0, 0.0}, -1.0, false};

  // Candidate crossings with the lateral surface: solve
  // |r0 + s*dr|^2 = R^2 for s > 0 (both roots if the origin is outside).
  const double a = t.direction.x * t.direction.x + t.direction.y * t.direction.y;
  const double b =
      2.0 * (t.origin.x * t.direction.x + t.origin.y * t.direction.y);
  const double c =
      t.origin.x * t.origin.x + t.origin.y * t.origin.y - kCylinderRadius * kCylinderRadius;
  if (a > 1e-12) { // track not parallel to the Z axis
    const double disc = b * b - 4.0 * a * c;
    if (disc >= 0.0) {
      const double sq = std::sqrt(disc);
      for (const double s : {(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)}) {
        if (s <= 1e-12) continue; // forward crossings only
        const double z = t.origin.z + s * t.direction.z;
        if (std::abs(z) <= kCylinderHalfLength + 1e-9 && // within finite length
            (exit.pathLength < 0.0 || s < exit.pathLength)) {
          exit.pathLength = s;
          exit.throughEndCap = false;
        }
      }
    }
  }

  // Candidate crossings with the flat ends at z = +-kCylinderHalfLength.
  for (const double capZ : {-kCylinderHalfLength, kCylinderHalfLength}) {
    if (std::abs(t.direction.z) < 1e-12) continue;
    const double s = (capZ - t.origin.z) / t.direction.z;
    if (s <= 1e-12) continue; // forward only
    const double x = t.origin.x + s * t.direction.x;
    const double y = t.origin.y + s * t.direction.y;
    if (x * x + y * y <= kCylinderRadius * kCylinderRadius + 1e-9 && // within the disk
        (exit.pathLength < 0.0 || s < exit.pathLength)) {
      exit.pathLength = s;
      exit.throughEndCap = true;
    }
  }

  if (exit.pathLength >= 0.0) {
    exit.point = McPoint3D{t.origin.x + exit.pathLength * t.direction.x,
                           t.origin.y + exit.pathLength * t.direction.y,
                           t.origin.z + exit.pathLength * t.direction.z};
  }
  return exit;
}

// Does a straight line pass through the finite cylinder at all (in either
// direction)? Same semantics as the helix check used for B != 0
// (helixCrossesCylinder in the main file), so that "fitted track crosses the
// cylinder" means the same thing with and without a field: consider both
// roots of the lateral-surface equation and both end caps, any sign of the
// path length, and keep the crossings that lie on the *finite* cylinder.
inline bool lineCrossesFiniteCylinder(const McTrack& t) {
  const double a = t.direction.x * t.direction.x + t.direction.y * t.direction.y;
  const double b =
      2.0 * (t.origin.x * t.direction.x + t.origin.y * t.direction.y);
  const double c =
      t.origin.x * t.origin.x + t.origin.y * t.origin.y - kCylinderRadius * kCylinderRadius;
  if (a > 1e-12) { // line not parallel to the Z axis
    const double disc = b * b - 4.0 * a * c;
    if (disc >= 0.0) {
      const double sq = std::sqrt(disc);
      for (const double s : {(-b - sq) / (2.0 * a), (-b + sq) / (2.0 * a)}) {
        const double z = t.origin.z + s * t.direction.z;
        if (std::abs(z) <= kCylinderHalfLength + 1e-9) return true;
      }
    }
  }
  for (const double capZ : {-kCylinderHalfLength, kCylinderHalfLength}) {
    if (std::abs(t.direction.z) < 1e-12) continue;
    const double s = (capZ - t.origin.z) / t.direction.z;
    const double x = t.origin.x + s * t.direction.x;
    const double y = t.origin.y + s * t.direction.y;
    if (x * x + y * y <= kCylinderRadius * kCylinderRadius + 1e-9) return true;
  }
  return false;
}

#endif // GFCYLINDRICAL_EXAMPLE_TRACKS_H
