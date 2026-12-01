#ifndef GFCYLINDRICAL_EXAMPLE_VERTEX_H
#define GFCYLINDRICAL_EXAMPLE_VERTEX_H

// Vertex fit for one event (a set of fitted tracks from a common vertex).
//
// NOTE: GFRave (GenFit's wrapper around the rave library) is the intended
// vertex fitter, but the docker.io/pbielefeldt/genfit:02-03-00-2 image does
// NOT ship GFRave (no rave library). As a stand-in we use a simple analytic
// straight-line vertex fit: with B = 0 the fitted tracks are straight lines,
// so the vertex is the least-squares common point of the lines, weighted by
// each track's position covariance at its read-out plane. Swap in GFRave once
// the image provides it.
//
// Unified definition (see docs/readout-plane.md): everything is anchored to
// the Z (beam) axis. Each track contributes its POCA-to-Z point and its
// read-out plane (perpendicular to the fitted track); the vertex is fitted
// from those. For a single track the vertex degenerates to the track's POCA.

#include <vector>

#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TVectorD.h>
#include <TVector3.h>

// Result of a vertex fit: position and 3x3 covariance.
struct VertexFitResult {
  TVector3 position;
  TMatrixDSym cov;
  bool valid;
};

// Least-squares common point of straight lines, using each track's read-out
// plane. Per track i with POCA point p_i, plane axes u_i/v_i (unit vectors in
// the plane, perpendicular to the track) and 3x3 position covariance C_i, the
// 2D measurement is that the vertex's projection onto the plane equals p_i:
//   y_i = (u_i.v, v_i.v),  J_i = [u_i^T; v_i^T]  (2x3),  cov2_i = J_i C_i J_i^T
// The along-track direction carries no vertex information and is excluded by
// construction (avoiding the ill-conditioned inversion of the full 3x3 C_i,
// whose along-track variance is huge). Normal equations:
//   A = sum J_i^T cov2_i^-1 J_i,  b = sum J_i^T cov2_i^-1 y_i(p_i),  v = A^-1 b
// The vertex covariance is A^-1. For a single track A is singular, so the
// vertex degenerates to that track's POCA with its covariance.
inline VertexFitResult fitVertexSimple(const std::vector<TVector3>& points,
                                       const std::vector<TVector3>& planeU,
                                       const std::vector<TVector3>& planeV,
                                       const std::vector<TMatrixDSym>& covs) {
  VertexFitResult result{TVector3(0., 0., 0.), TMatrixDSym(3), false};
  const std::size_t n = points.size();
  if (n == 0) return result;

  if (n == 1) { // degenerate vertex: the track's POCA itself
    result.position = points[0];
    result.cov = covs[0];
    result.valid = true;
    return result;
  }

  TMatrixD A(3, 3); // normal matrix
  TVectorD b(3);   // right-hand side
  for (std::size_t i = 0; i < n; ++i) {
    const TVector3& p = points[i];
    const TVector3& u = planeU[i];
    const TVector3& v = planeV[i];

    // 2x2 in-plane covariance: cov2 = J C J^T with J = [u^T; v^T]
    TMatrixD cov2(2, 2);
    cov2(0, 0) = u.X() * (covs[i](0, 0) * u.X() + covs[i](0, 1) * u.Y() + covs[i](0, 2) * u.Z()) +
                 u.Y() * (covs[i](1, 0) * u.X() + covs[i](1, 1) * u.Y() + covs[i](1, 2) * u.Z()) +
                 u.Z() * (covs[i](2, 0) * u.X() + covs[i](2, 1) * u.Y() + covs[i](2, 2) * u.Z());
    cov2(0, 1) = u.X() * (covs[i](0, 0) * v.X() + covs[i](0, 1) * v.Y() + covs[i](0, 2) * v.Z()) +
                 u.Y() * (covs[i](1, 0) * v.X() + covs[i](1, 1) * v.Y() + covs[i](1, 2) * v.Z()) +
                 u.Z() * (covs[i](2, 0) * v.X() + covs[i](2, 1) * v.Y() + covs[i](2, 2) * v.Z());
    cov2(1, 0) = cov2(0, 1);
    cov2(1, 1) = v.X() * (covs[i](0, 0) * v.X() + covs[i](0, 1) * v.Y() + covs[i](0, 2) * v.Z()) +
                 v.Y() * (covs[i](1, 0) * v.X() + covs[i](1, 1) * v.Y() + covs[i](1, 2) * v.Z()) +
                 v.Z() * (covs[i](2, 0) * v.X() + covs[i](2, 1) * v.Y() + covs[i](2, 2) * v.Z());
    double det2 = 0.0;
    TMatrixD cov2inv = cov2;
    cov2inv.Invert(&det2);
    if (det2 == 0.0) return result;

    // J^T cov2^-1 J (3x3) and J^T cov2^-1 y(p) (3)
    const double y0 = u.Dot(p);
    const double y1 = v.Dot(p);
    TMatrixD J(2, 3); // rows u^T, v^T
    for (int c = 0; c < 3; ++c) {
      J(0, c) = u[c];
      J(1, c) = v[c];
    }
    // A += J^T cov2inv J
    for (int r = 0; r < 3; ++r)
      for (int c = 0; c < 3; ++c)
        A(r, c) += J(0, r) * (cov2inv(0, 0) * J(0, c) + cov2inv(0, 1) * J(1, c)) +
                   J(1, r) * (cov2inv(1, 0) * J(0, c) + cov2inv(1, 1) * J(1, c));
    // b += J^T cov2inv y
    const double w0 = cov2inv(0, 0) * y0 + cov2inv(0, 1) * y1;
    const double w1 = cov2inv(1, 0) * y0 + cov2inv(1, 1) * y1;
    for (int r = 0; r < 3; ++r) b[r] += J(0, r) * w0 + J(1, r) * w1;
  }

  TMatrixD cov = A;
  double det = 0.0;
  cov.Invert(&det);
  if (det == 0.0) return result; // singular -> invalid
  TVectorD v = cov * b;
  for (int r = 0; r < 3; ++r) result.position[r] = v[r];
  for (int r = 0; r < 3; ++r)
    for (int c = 0; c < 3; ++c) result.cov(r, c) = cov(r, c);
  result.valid = true;
  return result;
}

#endif // GFCYLINDRICAL_EXAMPLE_VERTEX_H
