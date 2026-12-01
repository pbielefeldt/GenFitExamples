#ifndef GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
#define GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H

// Bridge between our Monte-Carlo tracks and the GenFit2 track definitions
// (genfit::Track with a genfit::RKTrackRep).
//
// GenFit2 default units are lengths in cm and momenta in GeV/c; our geometry
// is already in cm, so no unit conversion is needed. The one exception is
// the magnetic field: GenFit's AbsBField interface works in kGauss
// (10 kGauss = 1 Tesla), so field values are passed around in kGauss
// throughout this example.

#include <cmath>
#include <vector>

#include <Exception.h>
#include <RKTrackRep.h>
#include <SpacepointMeasurement.h>
#include <StateOnPlane.h>
#include <TVector3.h>
#include <TVectorD.h>

#include "tracks.h"

// pdg code for a charge hypothesis (charged pion: +-211).
inline int pdgFromCharge(int charge) { return charge > 0 ? 211 : -211; }

// Seed a state at the MC track origin with the true momentum, on the given
// rep (a stack RKTrackRep is enough — no genfit::Track needed for truth
// propagation; the rep uses the global field, so with B != 0 this gives the
// true helix). No covariance is set: truth propagation does not need one.
// Using the same propagator for truth and fit is the GenFit way to place hits
// on the true trajectory (cf. MeasurementCreator in GenFit's tests).
inline void seedTruthState(const genfit::AbsTrackRep* rep,
                           genfit::StateOnPlane& state, const McTrack& t) {
  rep->setPosMom(state, t.origin, t.direction * t.momMag);
}

// Sample the true trajectory from the origin up to maxPathLength in fixed
// steps of `step` cm, by stepping a stack truth rep with extrapolateBy. The
// first point is the origin itself.
inline std::vector<TVector3> sampleTruthTrajectory(const McTrack& t,
                                                   double maxPathLength,
                                                   double step = 1.0) {
  genfit::RKTrackRep rep(pdgFromCharge(t.charge), +1); // stack rep, uses the global field
  genfit::StateOnPlane state(&rep);
  seedTruthState(&rep, state, t);

  std::vector<TVector3> trajectory;
  trajectory.push_back(t.origin);
  double d = 0.0;
  try {
    while (d + step <= maxPathLength + 1e-9) {
      rep.extrapolateBy(state, step);
      d += step;
      trajectory.push_back(rep.getPos(state));
    }
  } catch (genfit::Exception&) {
    // keep the points sampled so far
  }
  return trajectory;
}

// Helix seed from three (smeared) hits, for B along z. Returns false if the
// three points do not constrain a useful helix (then the caller falls back
// to a straight-line seed).
//
// In the xy plane the helix projects to a circle through the three
// projected hit points; its radius R gives the transverse momentum
//   pT [GeV/c] = 0.3 * B [T] * R [m] = 3e-4 * B [kGauss] * R [cm].
// The rotation sense of the three points fixes the charge hypothesis: for
// B along +z a positive charge circulates clockwise seen from +z, so
// counter-clockwise motion means negative charge. The longitudinal slope
// is estimated from the first->last hit. The seed momentum is the tangent
// of the helix at the first hit.
//
// Limitation (accepted): we assume the curvature is not so large that this
// three-point seed becomes useless — for very low pT the circle through
// three nearby points is ill-conditioned, and we fall back to a straight
// seed instead.
inline bool helixSeedFromThreeHits(
    const std::vector<genfit::SpacepointMeasurement*>& measurements,
    double bFieldKGauss, int& pdg, TVector3& posSeed, TVector3& momSeed) {
  if (measurements.size() < 3 || bFieldKGauss == 0.0) return false;

  const TVectorD c1 = measurements.front()->getRawHitCoords();
  const TVectorD c2 = measurements[measurements.size() / 2]->getRawHitCoords();
  const TVectorD c3 = measurements.back()->getRawHitCoords();
  const double x1 = c1[0], y1 = c1[1], z1 = c1[2];
  const double x2 = c2[0], y2 = c2[1];
  const double x3 = c3[0], y3 = c3[1], z3 = c3[2];

  // Circumcircle of the three points projected to the xy plane.
  const double d = 2.0 * (x1 * (y2 - y3) + x2 * (y3 - y1) + x3 * (y1 - y2));
  if (std::abs(d) < 1e-12) return false; // collinear in xy -> no circle
  const double a1 = x1 * x1 + y1 * y1;
  const double a2 = x2 * x2 + y2 * y2;
  const double a3 = x3 * x3 + y3 * y3;
  const double cx = (a1 * (y2 - y3) + a2 * (y3 - y1) + a3 * (y1 - y2)) / d;
  const double cy = (a1 * (x3 - x2) + a2 * (x1 - x3) + a3 * (x2 - x1)) / d;
  const double R = std::hypot(x1 - cx, y1 - cy);
  if (R < 1.0) return false; // curvature too large for a useful seed

  // Rotation sense in xy (z component of (p2-p1) x (p3-p1)).
  const double cross = (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1);
  if (std::abs(cross) < 1e-12) return false;
  const double bSign = bFieldKGauss > 0.0 ? 1.0 : -1.0;
  const double qSign = -((cross > 0.0) ? 1.0 : -1.0) * bSign;
  const int charge = qSign > 0.0 ? +1 : -1;

  const double pT = 3e-4 * std::abs(bFieldKGauss) * R; // GeV/c
  if (pT < 1e-3 || pT > 10.0) return false;

  // Polar angle from the first->last hit: tan(theta) = (xy arc length) / |dz|.
  // The xy arc (R * dphi) is used, not the chord — at low pT the chord is
  // clearly shorter than the arc and would underestimate theta and p. The
  // turning angle dphi is unwrapped through the middle point (sum of the two
  // wrapped segment angles), so it is correct beyond half a turn, unlike a
  // single atan2 of the endpoints (which would alias at |dphi| > pi).
  const double dz = z3 - z1;
  const auto wrapPi = [](double a) {
    while (a > kPi) a -= 2.0 * kPi;
    while (a <= -kPi) a += 2.0 * kPi;
    return a;
  };
  const double phi1 = std::atan2(y1 - cy, x1 - cx);
  const double phi2 = std::atan2(y2 - cy, x2 - cx);
  const double phi3 = std::atan2(y3 - cy, x3 - cx);
  const double dphi = wrapPi(phi2 - phi1) + wrapPi(phi3 - phi2);
  const double dxy = R * std::abs(dphi);
  double sinTheta, cosTheta;
  if (std::abs(dz) < 1e-12) { // motion perpendicular to z
    sinTheta = 1.0;
    cosTheta = 0.0;
  } else {
    const double tanTheta = dxy / std::abs(dz);
    sinTheta = tanTheta / std::sqrt(1.0 + tanTheta * tanTheta);
    cosTheta = ((dz >= 0.0) ? 1.0 : -1.0) / std::sqrt(1.0 + tanTheta * tanTheta);
  }
  if (sinTheta < 0.02) return false; // nearly parallel to z: xy circle unconstrained
  const double p = pT / sinTheta;

  // Unit tangent in xy at the first point, oriented along the motion.
  double tx = -(y1 - cy) / R;
  double ty = (x1 - cx) / R;
  if (tx * (x2 - x1) + ty * (y2 - y1) < 0.0) {
    tx = -tx;
    ty = -ty;
  }
  const TVector3 dir(tx * sinTheta, ty * sinTheta, cosTheta);

  pdg = pdgFromCharge(charge);
  posSeed = TVector3(x1, y1, z1);
  momSeed = dir * p;
  return true;
}

// Seed for the fit, from the measurements only — NOT from the Monte-Carlo
// truth (a test seeded from the truth cannot show seeding or convergence
// problems). Fills pdg/posSeed/momSeed and returns true.
//
// For B = 0 the seed is a straight line through the first and last smeared
// hit. For B != 0 it is a helix through the first/middle/last smeared hit
// with a charge hypothesis derived from the rotation sense
// (helixSeedFromThreeHits); the chord first->last is NOT the tangent at the
// first hit, so the straight-line seed would be a poor starting point in a
// field.
//
// Note: with no magnetic field the hits carry no information on q/p, so the
// fitted momentum is then only constrained by the seed prior and must not
// be read as physics (with a non-zero field, q/p becomes measurable from
// the curvature).
inline bool makeSeedFromHits(
    const std::vector<genfit::SpacepointMeasurement*>& measurements,
    double bFieldKGauss, int& pdg, TVector3& posSeed, TVector3& momSeed) {
  if (helixSeedFromThreeHits(measurements, bFieldKGauss, pdg, posSeed, momSeed)) {
    return true;
  }
  // Straight-line seed through the first and last smeared hit, 1 GeV/c,
  // positive-pion hypothesis.
  pdg = 211;
  const TVectorD firstCoords = measurements.front()->getRawHitCoords();
  const TVectorD lastCoords = measurements.back()->getRawHitCoords();
  posSeed = TVector3(firstCoords[0], firstCoords[1], firstCoords[2]);
  momSeed =
      (TVector3(lastCoords[0], lastCoords[1], lastCoords[2]) - posSeed).Unit() * 1.0;
  return false;
}

#endif // GFCYLINDRICAL_EXAMPLE_GENFIT_TRACKS_H
